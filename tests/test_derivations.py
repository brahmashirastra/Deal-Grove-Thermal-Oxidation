"""Rigor layer R1, item 3: symbolic re-derivations and limiting cases. SymPy only; the package is not imported."""
import sympy as sp
from derivations import oxidation as d


def test_flux_balance_gives_the_deal_grove_rate():
    rate, A, B = d.deal_grove_flux()
    assert sp.simplify(rate - B / (2 * d.x + A)) == 0


def test_closed_form_solves_the_ode_and_starts_at_x_i():
    xt, tau, _ = d.deal_grove_closed_form()
    assert sp.simplify(sp.diff(xt, d.t) - d.B / (2 * xt + d.A)) == 0
    at0 = xt.subs(d.t, 0).replace(lambda a: isinstance(a, sp.Pow) and a.exp == sp.Rational(1, 2),
                                  lambda a: sp.sqrt(sp.factor(a.base)))      # sqrt((A + 2 x_i)^2) = A + 2 x_i
    assert sp.simplify(at0 - d.xi) == 0


def test_inverse_is_the_inverse():
    xt, _, tx = d.deal_grove_closed_form()
    assert sp.simplify(tx.subs(d.x, xt) - d.t) == 0


def test_linear_limit_for_thin_oxide():
    xt, _, _ = d.deal_grove_closed_form()
    lead = sp.series(xt.subs(d.xi, 0), d.t, 0, 2).removeO()
    assert sp.simplify(lead - d.B / d.A * d.t) == 0


def test_parabolic_limit_for_thick_oxide():
    xt, _, _ = d.deal_grove_closed_form()
    assert sp.limit(xt.subs(d.xi, 0) / sp.sqrt(d.B * d.t), d.t, sp.oo) == 1


def test_orientation_chain_110_over_100():
    assert d.orientation_chain() == sp.Rational(6, 5)


def test_silicon_consumed_identity_and_recorded_discrepancy():
    frac, from_densities, from_expansion = d.silicon_consumed()
    assert sp.simplify(frac - sp.Symbol("N_ox", positive=True) / sp.Symbol("N_Si", positive=True)) == 0
    assert from_densities == sp.Rational(11, 25)                  # 0.44
    assert from_expansion == sp.Rational(5, 11)                   # 0.4545...
    # the two printed inputs disagree by 3.3 %; recorded here, not settled (provenance: DISPUTED)
    assert abs(float(from_expansion / from_densities) - 1.0330578512) < 1e-9


def test_massoud_term_vanishes_for_thick_oxide():
    rate, dg = d.massoud_rate()
    assert sp.limit((rate - dg) * (2 * d.X + d.A), d.X, sp.oo) == 0
    assert sp.simplify(rate.subs(d.X, 0) - (d.B / d.A + d.C2)) == 0


def test_oed_average_closed_form():
    avg = d.oed_average_deal_grove()
    expected = 1 + d.K / d.t * ((2 * d.x + d.A) ** sp.Rational(3, 2) - d.A ** sp.Rational(3, 2)) / (3 * sp.sqrt(d.B))
    assert sp.simplify(avg - expected) == 0
