"""O2 benchmarks (specs/O2_recipes_as_data.md). Rows quoting repo values are `regression` rows at tolerance
class T2 (half a unit in the last quoted digit, D-3); the 0.7406 um row is ch02 tab:ox:newtests ("four digits")."""
from pathlib import Path

import pytest

from oxidation_kinetics import load_recipe, run_recipe
from oxidation_kinetics.kinetics import (
    dg_thickness_analytic,
    dg_time_for_thickness,
    rate_constants,
    silicon_consumed_um,
)
from oxidation_kinetics.thin import time_for_thickness_numeric

ROOT = Path(__file__).resolve().parent.parent
EXAMPLE = ROOT / "examples" / "example_wet_1000C.yaml"


def t2(computed, quoted: str):
    """Tolerance class T2: |computed - quoted| <= half a unit in the last quoted digit."""
    mant, _, exp = quoted.partition("e")
    decimals = len(mant.split(".")[1]) if "." in mant else 0
    exp = int(exp) if exp else 0
    return abs(computed - float(quoted)) <= 0.5 * 10 ** (exp - decimals)


@pytest.fixture(scope="module")
def example():
    return run_recipe(EXAMPLE)


def test_example_recipe_final_thickness(example):
    # regression: repo default_recipe run (v1), ch05 O2, F5_recipe.py; four digits (ch02 tab:ox:newtests)
    assert round(example["final_um"], 4) == 0.7406
    assert t2(example["final_um"], "0.7406")


def test_recipe_inert_segments_grow_nothing(example):
    for s in example["segments"]:
        if s["ambient"] == "inert":
            assert s["growth_um"] == 0.0, s["name"]


def test_example_recipe_segment_growth(example):
    # regression, T2: dry ramp 10.80 nm, wet soak 729.77 nm (ch02 tab:ox:segments, F5_recipe.py)
    g = {s["name"]: s["growth_um"] * 1e3 for s in example["segments"]}
    assert t2(g["ramp up"], "10.80")
    assert t2(g["wet soak"], "729.77")


def test_example_recipe_silicon_consumed(example):
    # regression, T2: 326 nm consumed, 415 nm above the original surface (ch02 fig:ox:recipe caption)
    assert t2(example["silicon_consumed_um"] * 1e3, "326")
    assert t2(example["above_surface_um"] * 1e3, "415")
    # 0.5 um oxide: 0.220 / 0.280 um (ch02_ch03_checks.py)
    c, a = silicon_consumed_um(0.5)
    assert t2(float(c), "0.220") and t2(float(a), "0.280")


def test_example_recipe_thermal_budget(example):
    # regression, T2: boron (Dt)_total 1.436e-10 cm^2, soak share 88 % (ch02 Thermal budget, F5_recipe.py)
    tb = example["thermal_budget"]["boron"]
    assert tb["set"] == "icf"
    assert t2(tb["total_cm2"], "1.436e-10")
    assert t2(100 * tb["per_step_cm2"][2] / tb["total_cm2"], "88")


def test_isothermal_wet_closed_form_matches_ode():
    # v1 self-test 1 tolerance: 1e-5 um
    r = load_recipe(EXAMPLE)
    r["steps"] = [{"name": "soak", "kind": "furnace", "duration": 60, "temp": 1000, "ambient": "wet"}]
    x_ode = run_recipe(r)["final_um"]
    B, _, A = rate_constants(1000.0, "wet")
    assert abs(x_ode - float(dg_thickness_analytic(60.0, B, A))) < 1e-5


def test_target_round_trip_wet_1000C():
    # regression, T2: 0.300 um wet 1000 C (100) from bare Si takes 37.99 min (ch02_ch03_checks.py); round trip
    B, _, A = rate_constants(1000.0, "wet")
    t = dg_time_for_thickness(0.300, B, A)
    assert t2(t, "37.99")
    assert abs(float(dg_thickness_analytic(t, B, A)) - 0.300) < 1e-12


def test_target_dry_900C_150A_thin_on_off():
    # regression, T2: 150 A dry 900 C, thin term on 50.4 min / off 98.0 min (ch02_ch03_checks.py; README item 2)
    on = time_for_thickness_numeric(150e-4, 900.0, "dry", use_massoud=True)
    off = time_for_thickness_numeric(150e-4, 900.0, "dry", use_massoud=False)
    assert t2(on, "50.4") and t2(off, "98.0")


def test_recipe_hash_in_provenance(example):
    p = example["provenance"]
    assert p["recipe_hash"].startswith("sha256:") and len(p["recipe_hash"]) == 7 + 64
    assert p["schema_version"] == "1.1" and p["constants_mode"] == "exact"   # 1.1 since O8 (D-16)
    assert p["parameter_sets"]["oxidation.thin"]["name"] == "icf_massoud"
    # the hash follows content, not YAML layout
    assert run_recipe(load_recipe(EXAMPLE))["provenance"]["recipe_hash"] == p["recipe_hash"]
    r = load_recipe(EXAMPLE)
    r["steps"][2]["duration"] = 151
    assert run_recipe(r)["provenance"]["recipe_hash"] != p["recipe_hash"]
