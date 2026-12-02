"""The 14 v1 inline self-test blocks of `run_self_tests`, converted one for one into pytest functions (O1).
Each body is the original block, unchanged; `ok(...)` lines print nothing here. The v1 README says 15 checks;
the code has 14 blocks (counted 2026-12-02), recorded in test_selftest_block_count."""
from __future__ import annotations

import numpy as np  # noqa: F401
import pytest  # noqa: F401

from oxidation_kinetics.legacy import *  # noqa: F401,F403
from oxidation_kinetics.legacy import A_TO_UM  # noqa: F401

# isort: split
# O2: legacy calls without segments use the example recipe file, through the adapter
from deal_grove_oxidation import (  # noqa: E402,F401
    default_recipe,
    presoak_oxide_um,
    presoak_ramp_sensitivity_um_per_min,
    recipe_monte_carlo,
    sensitivity_tornado,
)


def ok(msg):
    return None


def test_selftest_01_ode_matches_closed_form():
    # 1) Numerical integrator reproduces the closed form (Massoud off)
    for env in ("wet", "dry"):
        B, _, A = rate_constants(1000.0, env)
        t, x_num = simulate_isothermal(150.0, 1000.0, env, use_massoud=False)
        x_ana = dg_thickness_analytic(t, B, A)
        err = float(np.max(np.abs(x_num - x_ana)))
        assert err < 1e-5, f"ODE vs analytic mismatch ({env}): {err:.2e} um"
        ok(f"ODE matches closed form ({env}): max |error| = {err:.1e} um")


def test_selftest_02_wet_faster_than_dry():
    # 2) Wet grows faster than dry at identical conditions
    xw = dg_thickness_analytic(60.0, *rate_constants(1000.0, "wet")[::2])
    xd = dg_thickness_analytic(60.0, *rate_constants(1000.0, "dry")[::2])
    assert xw > xd
    ok(f"wet ({xw:.3f} um) > dry ({xd:.3f} um) at 1000 C / 60 min")


def test_selftest_03_orientation_111_faster():
    # 3) (111) grows faster than (100) in the reaction-limited regime
    x111 = final_thickness(10.0, 900.0, "dry", orientation="111",
                           use_massoud=False)
    x100 = final_thickness(10.0, 900.0, "dry", orientation="100",
                           use_massoud=False)
    assert x111 > x100
    ok(f"(111) ({x111 / A_TO_UM:.0f} A) > (100) ({x100 / A_TO_UM:.0f} A) "
       f"in linear regime")


def test_selftest_04_inverse_round_trip():
    # 4) Inverse solver round trip (analytic)
    B, _, A = rate_constants(1000.0, "wet")
    t_star = dg_time_for_thickness(0.30, B, A)
    x_back = dg_thickness_analytic(t_star, B, A)
    assert abs(x_back - 0.30) < 1e-9
    ok(f"inverse round trip: 0.300 um -> {t_star:.2f} min -> {x_back:.3f} um")


def test_selftest_05_massoud_excess_sensible():
    # 5) Massoud enhancement adds a physically sensible excess (dry, thin).
    #    With paper-accurate single-C2-term coefficients (Table I) the excess
    #    at 950 C / 120 min is ~85 A; band is a loose guardrail around that.
    x_dg = final_thickness(120.0, 950.0, "dry", use_massoud=False)
    x_ms = final_thickness(120.0, 950.0, "dry", use_massoud=True)
    excess_a = (x_ms - x_dg) / A_TO_UM
    assert 30.0 < excess_a < 200.0, f"excess {excess_a:.0f} A outside sanity band"
    ok(f"thin-oxide excess at 950 C / 120 min: +{excess_a:.0f} A over Deal-Grove")


def test_selftest_06_massoud_decays_with_thickness():
    # 6) Massoud enhancement decays with thickness and vanishes vs Deal-Grove
    #    once the oxide is thick (guards the sourced L2 ~ 69 A decay length).
    r_thin = massoud_delta_rate(0.0, 950.0, "100")          # at interface
    r_thick = massoud_delta_rate(0.05, 950.0, "100")        # 500 A >> L2
    assert r_thin > 100 * r_thick, "enhancement should decay strongly with x"
    ok(f"thin-oxide enhancement decays: rate(0A)/rate(500A) = "
       f"{r_thin / r_thick:.0f}x")


def test_selftest_07_input_guards_raise():
    B, _, A = rate_constants(1000.0, "wet")  # carried in from block 4, where v1 set B and A before block 7
    # 7) Input guards: physically invalid requests must raise rather than
    #    return junk
    try:
        dg_time_for_thickness(0.001, B, A, x_init_um=0.005)
        raise AssertionError("expected ValueError: target below initial oxide")
    except ValueError:
        pass
    try:
        rate_constants(1000.0, "wet", orientation="311")
        raise AssertionError("expected ValueError: unsupported orientation")
    except ValueError:
        pass
    try:
        time_for_thickness_numeric(0.001, 900.0, "dry", x_init_um=0.005)
        raise AssertionError("expected ValueError: target below initial")
    except ValueError:
        pass
    ok("input guards: invalid target / orientation raise ValueError, from "
       "both the analytic and the numerical inverse solver")


def test_selftest_08_recipe_growth_sums():
    # 8) Recipe bookkeeping: per-segment growth sums to final thickness
    res = simulate_recipe(default_recipe())
    assert abs(sum(res["seg_growth_um"]) - res["final_um"]) < 1e-9
    ok("recipe per-segment growth sums to final thickness")


def test_selftest_09_orientation_ratios_eq_6_20():
    # 9) Orientation ratios reproduce ICF eq 6.20 exactly. The equation is a
    #    chain, (B/A)_111 = 1.4 (B/A)_110 = 1.68 (B/A)_100, so both ratios
    #    have to come back, rather than only the (100) one the model uses.
    ba = {o: rate_constants(1000.0, "dry", orientation=o)[1]
          for o in ("111", "110", "100")}
    assert abs(ba["111"] / ba["110"] - 1.4) < 1e-12
    assert abs(ba["111"] / ba["100"] - 1.68) < 1e-12
    ok(f"orientation chain matches eq 6.20: (B/A) ratios "
       f"111:110:100 = 1.000 : {ba['110'] / ba['111']:.3f} : "
       f"{ba['100'] / ba['111']:.3f}")


def test_selftest_10_tornado_matches_mc():
    # 10) The tornado and the Monte Carlo have to agree. They are independent
    #     analyses of the same variance: one moves each input by 1 sigma and
    #     holds the rest, the other perturbs all of them at once. If the
    #     response is locally linear the root-sum-square of the four
    #     one-at-a-time deltas must equal the Monte Carlo sigma, which is
    #     also the assumption that makes the tornado readable as a variance
    #     budget rather than just a ranking.
    var = VariationModel()
    _, deltas = sensitivity_tornado(150.0, 1000.0, "wet", variation=var)
    rss_a = float(np.sqrt(sum(d ** 2 for d in deltas.values())))
    s_mc = monte_carlo(20000, 150.0, 1000.0, "wet", variation=var, seed=99)
    B9, _, A9 = rate_constants(1000.0, "wet")
    tgt9 = dg_thickness_analytic(150.0, B9, A9,
                                 x_init_um=var.native_mean_a * A_TO_UM)
    sig_a = capability(s_mc, tgt9)["sigma"] / A_TO_UM
    assert abs(rss_a - sig_a) / rss_a < 0.03
    ok(f"tornado vs Monte Carlo: root-sum-square {rss_a:.1f} A against "
       f"sigma {sig_a:.1f} A ({abs(rss_a - sig_a) / rss_a:.1%})")


def test_selftest_11_silicon_consumption_split():
    # 11) Silicon consumption splits the oxide 44/56 about the original
    #     surface and the two parts sum back to the whole.
    consumed, above = silicon_consumed_um(0.5)
    assert abs(consumed + above - 0.5) < 1e-12
    assert abs(consumed / 0.5 - SI_CONSUMED_FRACTION) < 1e-12
    ok(f"silicon consumption: a 0.5 um oxide eats {consumed * 1e3:.0f} nm of "
       f"Si and stands {above * 1e3:.0f} nm proud")


def test_selftest_12_massoud_refuses_off_1atm():
    # 12) The Massoud term refuses to run away from 1 atm rather than mixing
    #     a pressure-scaled Deal-Grove term with an unscaled thin-oxide one.
    try:
        final_thickness(10.0, 900.0, "dry", pressure_atm=5.0,
                        use_massoud=True)
        raise AssertionError("expected ValueError: Massoud away from 1 atm")
    except ValueError:
        pass
    ok("thin-oxide term refuses pressures its coefficients do not cover")


def test_selftest_13_bias_separates_cp_cpk():
    # 13) Cp and Cpk have to separate once the tool is off-centre. Without a
    #     bias every input is drawn on its nominal, so the process is centred
    #     by construction and Cpk can only track Cp. A systematic offset is
    #     the failure mode Cpk exists to catch, so the model has to be able
    #     to express it.
    B13, _, A13 = rate_constants(1000.0, "wet")
    tgt13 = dg_thickness_analytic(150.0, B13, A13,
                                  x_init_um=VariationModel().native_mean_a
                                  * A_TO_UM)
    centred = capability(monte_carlo(20000, 150.0, 1000.0, "wet",
                                     variation=VariationModel(), seed=5),
                         tgt13)
    offset = capability(monte_carlo(20000, 150.0, 1000.0, "wet",
                                    variation=VariationModel(bias_temp_c=2.0),
                                    seed=5), tgt13)
    assert abs(centred["cp"] - centred["cpk"]) < 0.02
    assert offset["cp"] - offset["cpk"] > 0.15
    assert abs(offset["cp"] - centred["cp"]) < 0.02
    ok(f"a 2 degC tool bias separates Cpk from Cp: centred "
       f"{centred['cp']:.2f}/{centred['cpk']:.2f}, offset "
       f"{offset['cp']:.2f}/{offset['cpk']:.2f}, with Cp unchanged "
       f"because bias shifts the mean and not the spread")


def test_selftest_14_recipe_mc_tracks_recipe():
    # 14) The recipe Monte Carlo has to agree with the recipe itself. It
    #     replaces six ODE-integrated segments with an interpolated pre-soak
    #     thickness and one closed-form soak, so the check is that its mean
    #     lands on the fully integrated recipe. If it does, the capability
    #     numbers describe the same process the recipe section describes,
    #     which the soak-only version did not.
    res14 = simulate_recipe(default_recipe())
    s14 = recipe_monte_carlo(20000, 150.0, 1000.0, seed=11)
    gap14 = abs(float(np.mean(s14)) - res14["final_um"]) / A_TO_UM
    s_soak14 = monte_carlo(20000, 150.0, 1000.0, "wet", seed=11)
    split = (res14["final_um"] - float(np.mean(s_soak14))) / A_TO_UM
    assert gap14 < 8.0
    assert split > 15.0
    ok(f"recipe Monte Carlo tracks the integrated recipe to {gap14:.1f} A, "
       f"where the soak-only version sits {split:.0f} A below it")


def test_selftest_block_count():
    """Counted against the code, not the README (README says 15)."""
    assert len([n for n in globals() if n.startswith("test_selftest_") and n[14:16].isdigit()]) == 14
