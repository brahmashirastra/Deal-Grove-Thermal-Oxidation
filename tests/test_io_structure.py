"""O8 structure file (specs/O8_export_and_docs.md; Vol I ch01 Integration contract). Payload rows run without h5py;
the HDF5 rows need the optional `export` extra (installed in CI by `.[dev]`)."""
import json
from pathlib import Path

import numpy as np
import pytest

from oxidation_kinetics import RefusalError, load_recipe, run_recipe
from oxidation_kinetics.io import (
    NET_DOPING_RTOL,
    STRUCTURE_SCHEMA_VERSION,
    UNITS,
    check_units,
    check_version,
    structure_payload,
    x_original_surface_um,
)

ROOT = Path(__file__).resolve().parent.parent
EXPORT = ROOT / "examples" / "example_dry_1000C_export.yaml"
WET = ROOT / "examples" / "example_wet_1000C.yaml"


@pytest.fixture(scope="module")
def payload():
    return structure_payload(run_recipe(EXPORT))


def test_units_attrs_match_sidecar(payload):
    arrays, side = payload
    assert side["units"] == UNITS
    assert all(u in side["units"].values() for _, u in arrays.values())
    assert arrays["/mesh/x"][1] == side["units"]["x"]
    assert arrays["/fields/boron"][1] == arrays["/fields/net_doping"][1] == side["units"]["concentration"]


def test_mesh_and_fields_valid(payload):
    arrays, side = payload
    x = arrays["/mesh/x"][0]
    assert np.all(np.isfinite(x)) and np.all(np.diff(x) > 0) and x[0] == 0.0
    c = arrays["/fields/boron"][0]
    assert np.all(np.isfinite(c)) and np.all(c >= 0)
    assert {"name": "net_doping", "kind": "net", "activation": "assumed_full"} in side["fields"]


def test_net_doping_is_signed_sum(payload):
    arrays, _ = payload
    net, b = arrays["/fields/net_doping"][0], arrays["/fields/boron"][0]
    assert np.allclose(net, -b, rtol=NET_DOPING_RTOL, atol=0)          # boron is an acceptor: N_D - N_A


def test_dose_matches_integral(payload):
    # ch01 invariant 4, tolerance class T6 (D-16): uniform 1e15 cm^-3 over 2 um = 2e11 cm^-2
    _, side = payload
    d = side["checks"]["dose_cm2"]
    assert d["boron"] == pytest.approx(2.0e11, rel=1e-10) and d["relative_error"] <= 1e-10


def test_x_original_surface_0p5um():
    # ch01, figures/src/ch02_ch03_checks.py: a 0.5 um oxide eats 0.220 um of Si (T2)
    assert abs(x_original_surface_um(0.5) - (-0.220)) <= 0.0005


def test_example_recipe_consumption_in_file():
    # F5_recipe.py: the example recipe's 0.7406 um oxide consumes 326 nm (T2 on 0.7406 and 326)
    r = load_recipe(WET)
    r["recipe_version"] = "1.1"
    r["conditions"]["substrate"] = {"species": "boron", "concentration_cm3": 1e15}
    arrays, side = structure_payload(run_recipe(r))
    assert abs(float(arrays["/layers/oxide_thickness"][0]) - 0.7406) <= 0.00005
    assert abs(float(arrays["/layers/x_original_surface"][0]) * 1e3 - (-326)) <= 0.5
    assert side["recipe"]["name"] == "example_wet_1000C" and len(side["recipe"]["sha256"]) == 64


def test_structure_needs_substrate():
    with pytest.raises(RefusalError, match="substrate"):
        structure_payload(run_recipe(WET))


def test_version_and_units_rules():
    check_version("1.0", "1.0")
    for v in ("2.0", "1.1", "0.9"):
        with pytest.raises(RefusalError, match=rf"{v}.*1\.0"):
            check_version(v, "1.0")
    with pytest.raises(RefusalError, match="units entry 'x'"):
        check_units(dict(UNITS, x="cm"))


def test_substrate_needs_recipe_1p1():
    r = load_recipe(EXPORT)
    r["recipe_version"] = "1.0"
    with pytest.raises(ValueError, match="1.1"):
        run_recipe(r)
    r["recipe_version"] = "1.2"
    with pytest.raises(RefusalError, match="1.2"):
        run_recipe(r)


# ------------------------------------------------ HDF5 rows (need h5py)
@pytest.fixture
def written(tmp_path):
    pytest.importorskip("h5py", reason="h5py not installed: optional extra [export], O8")
    from oxidation_kinetics.io import write_structure
    return write_structure(run_recipe(EXPORT), tmp_path / "structure.h5")


def test_sidecar_hash(written):
    import hashlib

    import h5py
    h5, side = written
    with h5py.File(h5) as f:
        assert f.attrs["sidecar_sha256"] == hashlib.sha256(side.read_bytes()).hexdigest()
        assert f.attrs["schema_version"] == STRUCTURE_SCHEMA_VERSION and int(f.attrs["dimension"]) == 1
        assert f["/fields/net_doping"].attrs["activation"] == "assumed_full"


def test_structure_round_trip(written):
    from oxidation_kinetics.io import read_structure
    h5, _ = written
    got = read_structure(h5)
    arrays, _ = structure_payload(run_recipe(EXPORT))
    for p, (val, unit) in arrays.items():
        assert np.array_equal(got["arrays"][p][0], val) and got["arrays"][p][1] == unit


def test_reader_refuses_versions_and_units(written):
    import h5py

    from oxidation_kinetics.io import read_structure
    h5, side = written
    with pytest.raises(RefusalError, match="units entry"):
        read_structure(h5, expected_units=dict(UNITS, concentration="m^-3"))
    with pytest.raises(RefusalError, match="2.0"):
        with h5py.File(h5, "a") as f:
            f.attrs["schema_version"] = "2.0"
        read_structure(h5)
    with h5py.File(h5, "a") as f:
        f.attrs["schema_version"] = STRUCTURE_SCHEMA_VERSION
    d = json.loads(side.read_text())
    d["warnings"].append("edited")
    side.write_text(json.dumps(d))
    with pytest.raises(RefusalError, match="hash"):
        read_structure(h5)
