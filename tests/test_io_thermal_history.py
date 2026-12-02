"""O8 thermal_history.json (Vol I ch01 Thermal history): arrays t_min, T_C, x_oxide_um and the OED block."""
import json
from pathlib import Path

import numpy as np
import pytest

from oxidation_kinetics import oed, run_recipe
from oxidation_kinetics.io import thermal_history, write_thermal_history

ROOT = Path(__file__).resolve().parent.parent
EXPORT = ROOT / "examples" / "example_dry_1000C_export.yaml"
WET = ROOT / "examples" / "example_wet_1000C.yaml"


def test_thermal_history_arrays(tmp_path):
    r = run_recipe(WET)
    p = write_thermal_history(r, tmp_path / "thermal_history.json")
    d = json.loads(p.read_text())
    assert d["schema_version"] == "1.0" and d["kind"] == "thermal_history"
    assert len(d["t_min"]) == len(d["T_C"]) == len(d["x_oxide_um"]) == len(d["growth_rate_um_min"])
    assert np.all(np.diff(d["t_min"]) > 0)
    assert d["x_oxide_um"][-1] == pytest.approx(r["final_um"], rel=1e-12)
    assert d["units"] == {"t": "min", "T": "C", "x_oxide": "um", "growth_rate": "um/min"}


def test_oed_block_null_off_table():
    # ch01: null with a reason when no oxidizing step is at 1000, 1090 or 1100 C
    r = run_recipe({"recipe_version": "1.0", "name": "dry950", "units": {"time": "min", "temperature": "C",
                    "thickness": "um"}, "steps": [{"name": "dry", "kind": "furnace", "duration": 30, "temp": 950,
                                                   "ambient": "dry"}]})
    d = thermal_history(r)
    assert d["oed_supersaturation"] is None and "1000, 1090, 1100 C" in d["oed_supersaturation_reason"]
    # the wet example is at 1000 C, but AM82 measured K_I/C_I* in dry O2 (D-16)
    d = thermal_history(run_recipe(WET))
    assert d["oed_supersaturation"] is None and "dry O2" in d["oed_supersaturation_reason"]


def test_oed_block_present_at_1000C():
    # the recipe engine and the O6 module agree on the 60 min dry average (9.27 regression, T2), D-16
    d = thermal_history(run_recipe(EXPORT))
    blk = d["oed_supersaturation"]
    assert blk["temperature_C"] == 1000.0 and blk["method"] == "am82_eq5a_dry_step_average"
    assert abs(blk["value"] - 9.27) <= 0.005
    assert blk["value"] == pytest.approx(oed.average_supersaturation(60.0, 1000.0, thin_set="icf_massoud"), rel=1e-3)
