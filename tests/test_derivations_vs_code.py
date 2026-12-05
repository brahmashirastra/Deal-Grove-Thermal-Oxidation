"""Rigor layer R1, item 3: the package against the independent SymPy derivations (tests/derivations/)."""
import numpy as np
import pytest
import sympy as sp
from derivations import oxidation as d

from oxidation_kinetics import kinetics, oed


@pytest.fixture(scope="module")
def closed_form():
    xt, tau, tx = d.deal_grove_closed_form()
    return (sp.lambdify((d.t, d.A, d.B, d.xi), xt, "numpy"), sp.lambdify((d.x, d.A, d.B, d.xi), tx, "numpy"))


@pytest.mark.parametrize("env,temp,orient", [("dry", 900, "100"), ("dry", 1100, "111"), ("wet", 1000, "110")])
def test_thickness_matches_derivation(closed_form, env, temp, orient):
    x_of, t_of = closed_form
    B, _, A = kinetics.rate_constants(temp, env, orient)
    ts = np.array([0.5, 10.0, 60.0, 600.0])
    for xi in (0.0, 0.002):
        got = kinetics.dg_thickness_analytic(ts, B, A, x_init_um=xi)
        assert np.allclose(got, x_of(ts, A, B, xi), rtol=1e-12)
        assert np.allclose(kinetics.dg_time_for_thickness(got, B, A, x_init_um=xi), t_of(got, A, B, xi), rtol=1e-9)


def test_orientation_factors_match_the_chain():
    f = kinetics.ORIENTATION_FACTOR
    assert f["110"] / f["100"] == pytest.approx(float(d.orientation_chain()), rel=1e-12)


def test_oed_average_matches_closed_form_for_pure_deal_grove():
    temp, t_end = 1000.0, 60.0
    B, _, A = kinetics.rate_constants(temp, "dry", "100")
    X = kinetics.dg_thickness_analytic(t_end, B, A)
    avg = sp.lambdify((d.x, d.A, d.B, d.K, d.t), d.oed_average_deal_grove(), "numpy")
    expected = avg(X, A, B, oed.KI_OVER_CI_STAR[temp], t_end)
    got = oed.average_supersaturation(t_end, temp, use_massoud=False)
    assert got == pytest.approx(expected, rel=1e-6)   # design choice (D-25): trapezoid on 2000 points, today 2e-9
