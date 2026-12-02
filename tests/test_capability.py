"""O7 capability with two labelled scenarios (specs/O7_capability.md, C-24). Every sigma and spec limit is a design
choice (D-11). Cpk rows: tolerance class T4, absolute 0.03 at N = 20 000 with the seed named (ch02 baseline tolerance).
Expected values are tcad-plan figures/src/F6_cpk.py runs (own calculation, VR#28), same seeds."""
from pathlib import Path

import numpy as np
import pytest

from oxidation_kinetics import load_recipe, recipe_segments, run_recipe
from oxidation_kinetics.capability import SCENARIOS, VariationModel, capability, monte_carlo, recipe_monte_carlo
from oxidation_kinetics.kinetics import A_TO_UM, dg_thickness_analytic, rate_constants
from oxidation_kinetics.sensitivity import sensitivity_tornado

EXAMPLE = Path(__file__).resolve().parent.parent / "examples" / "example_wet_1000C.yaml"
SEGS = recipe_segments(load_recipe(EXAMPLE))
NOM_A = run_recipe(EXAMPLE)["final_um"]                     # 0.7406 um (O2)
N = 20000


def cap_a(seed, **var):
    s = recipe_monte_carlo(N, 150.0, 1000.0, variation=VariationModel(**var), segments=SEGS,
                           rng=np.random.default_rng(seed))
    return capability(s, NOM_A, 0.02)


def test_whole_recipe_baseline_cpk():
    c = cap_a(1)                                           # ch02: 0.64, rerun 0.637
    assert c["scenario"] == "A_whole_recipe" and abs(c["cpk"] - 0.637) <= 0.03


def test_pressure_feedforward_cpk():
    assert abs(cap_a(2, sigma_pressure_frac=0.001)["cpk"] - 0.777) <= 0.03      # repo 0.78


def test_tight_control_cpk():
    assert abs(cap_a(3, sigma_temp_c=0.5, sigma_pressure_frac=0.001)["cpk"] - 1.896) <= 0.03   # repo 1.90


def test_bias_lowers_cpk_not_cp():
    # D-2 / C-44: 0.279 is the whole-recipe rerun of the repo's 0.29 (F6_cpk.py line 42); Cp unchanged
    base, bias = cap_a(1), cap_a(4, bias_temp_c=2.0)
    assert abs(bias["cpk"] - 0.279) <= 0.03
    assert abs(bias["cp"] - base["cp"]) <= 0.03


def test_tornado_matches_mc_rss():
    # repo self-test 10 (stated 3 %), on the isothermal scenario it was written for
    var = VariationModel()
    _, deltas = sensitivity_tornado(150.0, 1000.0, "wet", variation=var, segments=SEGS)
    rss = float(np.sqrt(sum(d ** 2 for d in deltas.values())))
    s = monte_carlo(N, 150.0, 1000.0, "wet", variation=var, rng=np.random.default_rng(99))
    sig = float(np.std(s, ddof=1)) / A_TO_UM
    assert abs(rss - sig) / rss < 0.03


def test_isothermal_scenario_cpk():
    # F6_cpk.py: sigma_T 3 C, sigma_P 1 %, +/-2.5 % of the bare-soak nominal 0.7381 um; mean of seeds 7-16 = 0.467
    B, _, A = rate_constants(1000.0, "wet")
    nom = float(dg_thickness_analytic(150.0, B, A))
    assert abs(nom - 0.7381) <= 0.00005                    # T2
    vals = [capability(monte_carlo(N, 150.0, 1000.0, "wet", variation=VariationModel(sigma_temp_c=3.0),
                                   rng=np.random.default_rng(k)), nom, 0.025)
            for k in range(7, 17)]
    assert {v["scenario"] for v in vals} == {"B_isothermal_soak"}
    assert abs(np.mean([v["cpk"] for v in vals]) - 0.467) <= 0.03


def test_isothermal_scenario_separate_from_recipe():
    a = recipe_monte_carlo(100, 150.0, 1000.0, segments=SEGS, rng=np.random.default_rng(0))
    b = monte_carlo(100, 150.0, 1000.0, "wet", rng=np.random.default_rng(0))
    assert (a.scenario, b.scenario) == SCENARIOS
    with pytest.raises(ValueError, match="unlabelled"):
        capability(np.asarray(a), NOM_A)                   # a bare array has no scenario
    with pytest.raises(ValueError, match="not 'B_isothermal_soak'"):
        capability(a, NOM_A, scenario="B_isothermal_soak")
    assert capability(np.asarray(b), 0.74, 0.025, scenario="B_isothermal_soak")["scenario"] == "B_isothermal_soak"


def test_sampler_takes_generator_no_global_seed():
    state = np.random.get_state()[1].copy()
    r1 = monte_carlo(50, 150.0, 1000.0, "wet", rng=np.random.default_rng(5))
    r2 = monte_carlo(50, 150.0, 1000.0, "wet", rng=np.random.default_rng(5))
    assert np.array_equal(r1, r2)
    assert np.array_equal(np.random.get_state()[1], state)   # legacy global state untouched
    with pytest.raises(TypeError, match="Generator"):
        monte_carlo(50, 150.0, 1000.0, "wet", rng=5)


def test_invalid_inputs_refused():
    with pytest.raises(ValueError, match="n must be"):
        monte_carlo(0, 150.0, 1000.0, "wet")
    with pytest.raises(ValueError, match="sigma_temp_c"):
        monte_carlo(10, 150.0, 1000.0, "wet", variation=VariationModel(sigma_temp_c=-1.0))
    s = monte_carlo(10, 150.0, 1000.0, "wet", rng=np.random.default_rng(1))
    with pytest.raises(ValueError, match="tol_frac"):
        capability(s, 0.74, 0.0)
