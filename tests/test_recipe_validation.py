"""O2: each row of Vol I ch01 tab:suite:validation is rejected with its listed error (tolerance class T8, exact)."""
import copy
import warnings
from pathlib import Path

import pytest

from oxidation_kinetics import (
    ExtrapolationWarning,
    RecipeSchemaError,
    RecipeValidationError,
    RefusalError,
    load_recipe,
    run_recipe,
    validate_recipe,
)

EXAMPLE = Path(__file__).resolve().parent.parent / "examples" / "example_wet_1000C.yaml"


@pytest.fixture
def recipe():
    return load_recipe(EXAMPLE)


def test_recipe_rejects_unknown_key(recipe):
    recipe["steps"][1]["duraton"] = 20
    with pytest.raises(RecipeSchemaError, match=r"\$\.steps\[1\]"):
        validate_recipe(recipe)
    bad = copy.deepcopy(recipe)
    bad["colour"] = "blue"
    with pytest.raises(RecipeSchemaError, match="schema error at \\$"):
        validate_recipe(bad)


def test_recipe_rejects_wrong_type_and_missing_key(recipe):
    r = copy.deepcopy(recipe)
    r["steps"][0]["duration"] = "ten"
    with pytest.raises(RecipeSchemaError, match=r"\$\.steps\[0\]\.duration"):
        validate_recipe(r)
    del recipe["steps"]
    with pytest.raises(RecipeSchemaError, match="steps"):
        validate_recipe(recipe)


def test_recipe_rejects_nonpositive_duration(recipe):
    recipe["steps"][1]["duration"] = 0
    with pytest.raises(ValueError, match="step 'ramp up': duration must be positive"):
        validate_recipe(recipe)


def test_recipe_rejects_nonfinite_temperature(recipe):
    recipe["steps"][2]["temp"] = float("nan")
    with pytest.raises(ValueError, match="step 'wet soak': temperature must be finite"):
        validate_recipe(recipe)


def test_recipe_rejects_bad_ambient(recipe):
    recipe["steps"][2]["ambient"] = "steam"
    with pytest.raises(RecipeValidationError, match="allowed: inert, dry, wet"):
        validate_recipe(recipe)


def test_recipe_rejects_unsupported_orientation(recipe):
    recipe["conditions"]["orientation"] = "110"      # Massoud sets carry (100) and (111) only
    with pytest.raises(RecipeValidationError, match="supported: 100, 111"):
        validate_recipe(recipe)
    recipe["parameter_sets"]["oxidation.thin"] = "none"
    validate_recipe(recipe)                           # without the thin set, ICF covers (110)


def test_recipe_rejects_thin_set_off_1atm(recipe):
    recipe["conditions"]["pressure_atm"] = 5.0
    with pytest.raises(RefusalError, match="1 atm"):
        validate_recipe(recipe)
    recipe["parameter_sets"]["oxidation.thin"] = "none"
    assert run_recipe(recipe)["final_um"] > 0


def test_recipe_rejects_unregistered_set(recipe):
    recipe["parameter_sets"]["oxidation.dg.wet"] = "deal_grove_1965"
    with pytest.raises(RecipeValidationError, match="registered: icf"):
        validate_recipe(recipe)


def test_recipe_rejects_units_mismatch(recipe):
    recipe["units"]["time"] = "s"
    with pytest.raises(RefusalError, match="units block differs"):
        validate_recipe(recipe)


def test_recipe_rejects_constants_mode_not_run_here(recipe):
    recipe["constants_mode"] = "devsim_parity"
    with pytest.raises(RefusalError, match="constants_mode"):
        validate_recipe(recipe)


def test_wet_below_900C_warns_once(recipe):
    recipe["steps"] = [
        {"name": "cold wet 1", "kind": "furnace", "duration": 10, "temp": 850, "ambient": "wet"},
        {"name": "cold wet 2", "kind": "furnace", "duration": 10, "temp_from": 850, "temp_to": 800, "ambient": "wet"},
    ]
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        res = run_recipe(recipe)
    hits = [w for w in rec if issubclass(w.category, ExtrapolationWarning)]
    assert len(hits) == 1 and len(res["warnings"]) == 1
    assert "'cold wet 1'" in res["warnings"][0] and "'cold wet 2'" in res["warnings"][0]


def test_no_partial_run_on_late_error(recipe):
    recipe["steps"][-1]["duration"] = -1              # the last step is bad: nothing runs at all
    with pytest.raises(ValueError, match="step 'pull'"):
        run_recipe(recipe)
