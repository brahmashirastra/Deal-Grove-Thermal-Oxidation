"""
test_oxidation.py

Pytest wrapper around the models. `run_self_tests` already runs on every
execution of the module and is the substantive suite; this file makes it
collectable by a test runner, and adds the checks that are awkward to express
inline: the printed values from the sources, and the behaviour under inputs
the report never exercises.

    pytest -q

Nothing here duplicates physics. Where a number is checked, its source is
named.
"""

import numpy as np
import pytest

import deal_grove_oxidation as dg
import oed

# --- the existing suites, as collectable tests -----------------------------

def test_growth_self_tests_pass():
    """The eleven-plus checks in run_self_tests, run silently."""
    dg.run_self_tests(verbose=False)


def test_oed_module_imports_and_runs():
    """Eq 15 and eq 14 evaluate over a real growth history."""
    tt, cv = oed.vacancy_response(60.0, 1000.0)
    assert tt[0] == 0.0 and np.isclose(cv[0], 1.0)
    assert np.all(np.isfinite(cv))


# --- printed values, checked directly --------------------------------------

@pytest.mark.parametrize("env,b0,eab,ba0,eaba", [
    ("dry", 12.87, 1.23, 1.04e5, 2.00),
    ("wet", 7.00, 0.78, 2.95e6, 2.05),
])
def test_table_6_1_transcription(env, b0, eab, ba0, eaba):
    """ICF Table 6-1, Table 6-1, all eight numbers."""
    p = dg.ARRHENIUS[env]
    assert (p["B0"], p["EaB"], p["BA0"], p["EaBA"]) == (b0, eab, ba0, eaba)


def test_orientation_chain_is_eq_6_20():
    """(B/A)_111 = 1.4 (B/A)_110 = 1.68 (B/A)_100, ICF eq 6.20."""
    ba = {o: dg.rate_constants(1000.0, "dry", orientation=o)[1]
          for o in ("111", "110", "100")}
    assert ba["111"] / ba["110"] == pytest.approx(1.4, abs=1e-12)
    assert ba["111"] / ba["100"] == pytest.approx(1.68, abs=1e-12)


def test_boron_matches_icf_table_7_2():
    """The pair shared with the ion implantation project. If these drift
    apart the two models stop describing the same wafer."""
    assert dg.BORON["D0_cm2_s"] == 1.0
    assert dg.BORON["Ea_eV"] == 3.5


def test_massoud_agrees_with_icf_printing():
    """Massoud Table I against ICF eqs 6.15 and 6.16, two independent
    printings of the same fit. ICF gives C0 = 6.5e6 um/min and L = 7 nm."""
    c0_um_min = dg.MASSOUD["100"]["C2_0_A_min"] * dg.A_TO_UM
    assert c0_um_min == pytest.approx(6.5e6, rel=0.02)
    assert dg.MASSOUD["100"]["Ea_C2"] == 2.37
    assert dg.MASSOUD["100"]["L2_um"] / dg.A_TO_UM == pytest.approx(70.0,
                                                                    abs=1.5)


@pytest.mark.parametrize("temp_c,ki", [(1000.0, 301.1), (1090.0, 56.3),
                                       (1100.0, 45.8)])
def test_antoniadis_coefficients(temp_c, ki):
    """AM82 eq 5a, the three printed injection coefficients."""
    assert oed.KI_OVER_CI_STAR[temp_c] == ki


# --- source tables reproduced ---------------------------------------------

def test_am82_table_i_supersaturation():
    """AM82 Table I, average interstitial supersaturation, within 15 percent
    across four elements and 5 to 60 minutes."""
    for (sp, T), rows in oed.TABLE_I.items():
        for t_min, _, want in rows:
            got = oed.average_supersaturation(t_min, T)
            assert got == pytest.approx(want, rel=0.15)


def test_massoud_term_is_load_bearing_for_oed():
    """Dropping the thin-oxide correction should visibly degrade the AM82
    reproduction, since eq 15 takes the square root of the growth rate."""
    t_min, T, want = 5, 1000.0, 15.23
    with_m = oed.average_supersaturation(t_min, T, use_massoud=True)
    without = oed.average_supersaturation(t_min, T, use_massoud=False)
    assert abs(with_m - want) < abs(without - want) / 3.0


def test_oed_signs():
    """Interstitial diffusers enhanced, antimony retarded. AM82's central
    result."""
    for sp, T in (("phosphorus", 1000.0), ("boron", 1000.0),
                  ("arsenic", 1090.0)):
        assert oed.average_enhancement(sp, 60.0, T) > 1.0
    assert oed.average_enhancement("antimony", 60.0, 1100.0) < 1.0


# --- guards ----------------------------------------------------------------

def test_unsupported_orientation_raises():
    with pytest.raises(ValueError):
        dg.rate_constants(1000.0, "wet", orientation="311")


def test_unsupported_ambient_raises():
    with pytest.raises(ValueError):
        dg.rate_constants(1000.0, "plasma")


def test_target_below_initial_raises_from_both_solvers():
    B, _, A = dg.rate_constants(1000.0, "wet")
    with pytest.raises(ValueError):
        dg.dg_time_for_thickness(0.001, B, A, x_init_um=0.005)
    with pytest.raises(ValueError):
        dg.time_for_thickness_numeric(0.001, 900.0, "dry", x_init_um=0.005)


def test_massoud_refuses_off_atmospheric_pressure():
    with pytest.raises(ValueError):
        dg.final_thickness(10.0, 900.0, "dry", pressure_atm=5.0,
                           use_massoud=True)


def test_oed_refuses_untabulated_temperature():
    """AM82 prints K_I/C*_I at three temperatures and gives no temperature
    dependence, so anything else would be interpolation between three
    points."""
    with pytest.raises(ValueError):
        oed.interstitial_supersaturation(1e-3, 1050.0)


# --- properties ------------------------------------------------------------

def test_zero_growth_gives_equilibrium():
    assert oed.interstitial_supersaturation(0.0, 1000.0) == 1.0


def test_dose_of_growth_is_monotonic_in_time():
    t, x = dg.simulate_isothermal(120.0, 1000.0, "wet", use_massoud=False)
    assert np.all(np.diff(x) > 0.0)


def test_wet_exceeds_dry():
    xw = dg.final_thickness(60.0, 1000.0, "wet", use_massoud=False)
    xd = dg.final_thickness(60.0, 1000.0, "dry", use_massoud=False)
    assert xw > xd


def test_silicon_consumption_splits_and_sums():
    eaten, above = dg.silicon_consumed_um(0.5)
    assert eaten + above == pytest.approx(0.5)
    assert eaten / 0.5 == pytest.approx(dg.SI_CONSUMED_FRACTION)


def test_recipe_monte_carlo_tracks_the_recipe():
    """The vectorized recipe sampler against the fully integrated recipe."""
    res = dg.simulate_recipe(dg.default_recipe())
    s = dg.recipe_monte_carlo(20000, 150.0, 1000.0, seed=3)
    assert float(np.mean(s)) == pytest.approx(res["final_um"], abs=8e-4)


def test_bias_separates_cp_and_cpk():
    B, _, A = dg.rate_constants(1000.0, "wet")
    tgt = dg.simulate_recipe(dg.default_recipe())["final_um"]
    centred = dg.capability(
        dg.recipe_monte_carlo(20000, 150.0, 1000.0, seed=4), tgt)
    offset = dg.capability(
        dg.recipe_monte_carlo(20000, 150.0, 1000.0, seed=4,
                              variation=dg.VariationModel(bias_temp_c=2.0)),
        tgt)
    assert centred["cp"] - centred["cpk"] < 0.05
    assert offset["cp"] - offset["cpk"] > 0.15


def test_inputs_outside_the_sources_are_refused():
    """README promise: inputs outside the sources' range are refused, not extrapolated (R1 report, 2026-12-04)."""
    from oxidation_kinetics import RefusalError
    from oxidation_kinetics.thin import simulate_isothermal
    for temp_c in (650.0, 1250.0, 1500.0):
        with pytest.raises(RefusalError, match="700-1200"):
            simulate_isothermal(60.0, temp_c, "dry", thin_set="none")
    with pytest.raises(RefusalError, match="positive"):
        simulate_isothermal(-5.0, 1000.0, "dry")
    with pytest.raises(RefusalError, match="zero or positive"):
        simulate_isothermal(60.0, 1000.0, "dry", x_init_um=-0.01)
