"""Suite integration files (O8; Vol I ch01 Integration contract): `structure.h5` + `structure.json` sidecar and
`thermal_history.json`. Coupling to the other suite repos is these files only (C-22); nothing here imports them.

The oxidation repo models no dopant redistribution, so its structure is the wafer after oxidation: a uniform
substrate doping (the recipe's `conditions.substrate`, required for a structure file) on a depth mesh into the
silicon, the final oxide thickness and the original-surface position. Segregation, OED and implants are the implant
repo's (decision D-16). HDF5 needs the optional dependency h5py (`pip install -e ".[export]"`); everything else,
including the sidecar and the version checks, is plain Python.
"""
from __future__ import annotations

import datetime as _dt
import hashlib
import json
from pathlib import Path

import numpy as np

from . import __version__
from .adapters import um_to_cm
from .errors import RefusalError
from .kinetics import SI_CONSUMED_FRACTION
from .oed import GROWTH_RATE_EXPONENT, KI_OVER_CI_STAR

STRUCTURE_SCHEMA_VERSION = "1.0"          # ch01 tab:suite:h5 (spec)
THERMAL_HISTORY_SCHEMA_VERSION = "1.0"
PRODUCER = {"repo": "deal-grove-thermal-oxidation", "package": "oxidation_kinetics", "version": __version__}
UNITS = {"x": "um", "concentration": "cm^-3", "thickness": "um", "supersaturation": "1"}
DONORS = ("phosphorus", "arsenic", "antimony")
ACCEPTORS = ("boron",)
EXPORT_MESH = {"depth_um": 2.0, "n_nodes": 201}   # design choice (D-16): uniform field, any mesh is exact
NET_DOPING_RTOL = 1e-12                            # ch01 invariant 3 (spec)
DOSE_RTOL = 1e-10                                  # ch01 invariant 4: tolerance class T6 (D-16)
OED_METHOD = "am82_eq5a_dry_step_average"


# ---------------------------------------------------------------- versions
def check_version(file_version: str, reader_version: str, what: str = "file") -> None:
    """ch01 versioning: same MAJOR, MINOR not above the reader's; otherwise refuse naming both versions."""
    fm, fn = (int(v) for v in str(file_version).split("."))
    rm, rn = (int(v) for v in str(reader_version).split("."))
    if fm != rm or fn > rn:
        raise RefusalError(f"{what} schema {file_version} is not readable by this reader (schema {reader_version}): "
                           f"MAJOR must match and MINOR must not exceed {rn}")


def check_units(file_units: dict, expected: dict = UNITS) -> None:
    for k, v in expected.items():
        if file_units.get(k) != v:
            raise RefusalError(f"units entry {k!r} is {file_units.get(k)!r}, expected {v!r}; not converted silently")


# ---------------------------------------------------------------- structure
def x_original_surface_um(oxide_um: float) -> float:
    """Position of the original wafer surface relative to the current interface: -(0.44 x oxide) (ch01 eq; D-16)."""
    return -SI_CONSUMED_FRACTION * float(oxide_um)


def _sha(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def structure_payload(result: dict, mesh: dict | None = None) -> tuple[dict, dict]:
    """Arrays and sidecar for `structure.h5` from a `run_recipe` result. Returns (arrays, sidecar) where arrays maps
    an HDF5 path to (value, units). Refuses a recipe without `conditions.substrate`."""
    prov = result["provenance"]
    sub = prov["conditions"].get("substrate")
    if not sub:
        raise RefusalError("a structure file needs conditions.substrate {species, concentration_cm3} in the recipe "
                           "(recipe_version 1.1): the oxidation repo models no dopant profile of its own")
    m = dict(EXPORT_MESH, **(mesh or {}))
    x = np.linspace(0.0, float(m["depth_um"]), int(m["n_nodes"]))
    species, conc = sub["species"], float(sub["concentration_cm3"])
    c = np.full_like(x, conc)
    sign = 1.0 if species in DONORS else -1.0
    net = sign * c
    oxide = float(result["final_um"])
    arrays = {
        "/mesh/x": (x, UNITS["x"]),
        f"/fields/{species}": (c, UNITS["concentration"]),
        "/fields/net_doping": (net, UNITS["concentration"]),
        "/layers/oxide_thickness": (np.float64(oxide), UNITS["thickness"]),
        "/layers/x_original_surface": (np.float64(x_original_surface_um(oxide)), UNITS["thickness"]),
    }
    dose = float(np.trapezoid(c, um_to_cm(x)))
    exact = conc * um_to_cm(float(m["depth_um"]))
    sets = {k: {"name": v["name"], "source": v.get("source", ""), "status": v.get("label", "named set")}
            for k, v in prov["parameter_sets"].items()}
    sidecar = {
        "schema_version": STRUCTURE_SCHEMA_VERSION,
        "kind": "structure",
        "dimension": 1,
        "producer": dict(PRODUCER, git_commit=prov.get("git_hash", "unknown")),
        "created_utc": _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "recipe": {"name": prov["recipe_name"], "sha256": prov["recipe_hash"].removeprefix("sha256:"),
                   "recipe_version": prov["recipe_version"]},
        "constants": {"mode": prov["constants_mode"], "kelvin_offset": prov["C_to_K"], "kB_eV_per_K": prov["k_B_eV_K"]},
        "parameter_sets": sets,
        "units": dict(UNITS),
        "fields": [{"name": species, "kind": "chemical"},
                   {"name": "net_doping", "kind": "net", "activation": "assumed_full"}],
        "warnings": list(result.get("warnings", [])) + [
            "uniform substrate doping: the oxidation repo models no segregation, OED or implant redistribution"],
        "checks": {"dose_cm2": {species: dose, "relative_error": abs(dose / exact - 1.0)}},
    }
    return arrays, sidecar


def _h5py():
    try:
        import h5py
    except ImportError as e:      # pragma: no cover - depends on the environment
        raise ImportError('structure.h5 needs h5py: pip install -e ".[export]"') from e
    return h5py


def write_structure(result: dict, path, mesh: dict | None = None) -> tuple[Path, Path]:
    """Write `structure.h5` and its sidecar (same stem, .json). Returns both paths."""
    arrays, sidecar = structure_payload(result, mesh)
    path = Path(path)
    side = path.with_suffix(".json")
    text = json.dumps(sidecar, indent=2, sort_keys=True) + "\n"
    side.write_text(text, encoding="utf-8")
    h5py = _h5py()
    with h5py.File(path, "w") as f:
        f.attrs.update({"schema_version": STRUCTURE_SCHEMA_VERSION, "producer": json.dumps(sidecar["producer"]),
                        "sidecar_sha256": _sha(text), "dimension": 1})
        for p, (val, unit) in arrays.items():
            ds = f.create_dataset(p, data=val)
            ds.attrs["units"] = unit
        f["/fields/net_doping"].attrs["activation"] = "assumed_full"
    return path, side


def read_structure(path, reader_version: str = STRUCTURE_SCHEMA_VERSION, expected_units: dict = UNITS) -> dict:
    """Read a structure file, applying the ch01 refusals (version, units, sidecar hash)."""
    path = Path(path)
    text = path.with_suffix(".json").read_text(encoding="utf-8")
    sidecar = json.loads(text)
    h5py = _h5py()
    with h5py.File(path, "r") as f:
        check_version(f.attrs["schema_version"], reader_version, "structure.h5")
        check_version(sidecar["schema_version"], reader_version, "structure.json")
        check_units(sidecar["units"], expected_units)
        if f.attrs["sidecar_sha256"] != _sha(text):
            raise RefusalError("sidecar hash does not match structure.h5 (stale or edited sidecar)")
        data = {}

        def visit(name, obj):
            if isinstance(obj, h5py.Dataset):
                data["/" + name] = (obj[()], obj.attrs["units"])
        f.visititems(visit)
    return {"arrays": data, "sidecar": sidecar}


# ---------------------------------------------------------------- thermal history
def _oed_block(result: dict):
    """AM82 eq 5a time average of eq 15 over the last dry step held at a tabulated temperature, or (None, reason).
    AM82 measured K_I/C_I* in dry O2, so wet steps give no value (D-16)."""
    arr = result["arrays"]
    t, x = np.asarray(arr["t_min"]), np.asarray(arr["x_um"])
    t0, chosen, seen = 0.0, None, []
    for s in result["segments"]:
        t1 = t0 + s["duration_min"]
        held = s["temp_start_c"] == s["temp_end_c"]
        if held and s["ambient"] in ("dry", "wet") and float(s["temp_start_c"]) in KI_OVER_CI_STAR:
            seen.append(f"{s['name']} ({s['ambient']}, {s['temp_start_c']:g} C)")
            if s["ambient"] == "dry":
                chosen = (s, t0, t1)
        t0 = t1
    if chosen is None:
        temps = ", ".join(f"{v:g}" for v in sorted(KI_OVER_CI_STAR))
        why = (f"steps at a tabulated temperature are wet: {', '.join(seen)}; AM82 K_I/C_I* was measured in dry O2"
               if seen else f"no oxidizing step is held at {temps} C, the only temperatures AM82 tabulates")
        return None, why
    s, t0, t1 = chosen
    k = (t >= t0) & (t <= t1)
    tt, xx = t[k], x[k]
    rate = np.maximum(np.gradient(xx, tt), 0.0)
    T = float(s["temp_start_c"])
    value = 1.0 + KI_OVER_CI_STAR[T] * float(np.trapezoid(rate ** GROWTH_RATE_EXPONENT, tt)) / (tt[-1] - tt[0])
    return {"value": float(value), "temperature_C": T, "method": OED_METHOD, "step": s["name"],
            "source": "antoniadis1982 eqs 5a, 15"}, None


def thermal_history(result: dict) -> dict:
    prov = result["provenance"]
    arr = result["arrays"]
    t, x, T = (np.asarray(arr[k], dtype=float) for k in ("t_min", "x_um", "temp_c"))
    block, why = _oed_block(result)
    out = {
        "schema_version": THERMAL_HISTORY_SCHEMA_VERSION,
        "kind": "thermal_history",
        "producer": dict(PRODUCER, git_commit=prov.get("git_hash", "unknown")),
        "recipe": {"name": prov["recipe_name"], "sha256": prov["recipe_hash"].removeprefix("sha256:")},
        "units": {"t": "min", "T": "C", "x_oxide": "um", "growth_rate": "um/min"},
        "t_min": t.tolist(),
        "T_C": T.tolist(),
        "x_oxide_um": x.tolist(),
        "growth_rate_um_min": np.gradient(x, t).tolist() if t.size > 1 else [0.0] * t.size,
        "oed_supersaturation": block,
    }
    if block is None:
        out["oed_supersaturation_reason"] = why
    return out


def write_thermal_history(result: dict, path) -> Path:
    path = Path(path)
    path.write_text(json.dumps(thermal_history(result), indent=2) + "\n", encoding="utf-8")
    return path
