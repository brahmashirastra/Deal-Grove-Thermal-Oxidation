"""Rigor layer R1, item 5: uncertainty from the sources, propagated to results."""
import numpy as np
import pytest

from oxidation_kinetics import kinetics, provenance, uncertainty


def test_nominal_matches_the_model():
    r = uncertainty.dg_thickness(60, 1000, "dry")
    B, _, A = kinetics.rate_constants(1000, "dry", "100")
    assert r.value == pytest.approx(kinetics.dg_thickness_analytic(60, B, A), rel=1e-14)


def test_unstated_uncertainties_are_listed_not_hidden():
    r = uncertainty.dg_thickness(60, 1000, "dry")
    # ICF Table 6-1 prints no uncertainty (page image checked): the result says so instead of claiming precision
    assert r.sigma == 0.0
    assert set(r.unknown) == {"B0", "EaB", "BA0", "EaBA", "orientation_ratio"}
    assert r.unknown["B0"] == "not_stated"
    assert "no published uncertainty for 5 of 5 inputs" in r.summary()


def test_linear_propagation_matches_monte_carlo(monkeypatch):
    # inject a stated 5 % on B0 and 0.02 eV on EaBA to test the arithmetic (not a claim about the source)
    def fake(site, value):
        if site.endswith("/B0"):
            return 0.05, "stated"
        if site.endswith("/EaBA"):
            return 0.02 / value, "stated"
        return 0.0, "not_stated"
    monkeypatch.setattr(provenance, "relative_sigma", fake)
    r = uncertainty.dg_thickness(120, 1000, "dry", sigma_temp_c=2.0)
    rng = np.random.default_rng(7)
    n = 40000
    p = kinetics.ARRHENIUS["dry"]
    B0 = p["B0"] * (1 + 0.05 * rng.standard_normal(n))
    EaBA = p["EaBA"] + 0.02 * rng.standard_normal(n)
    T = 1000 + 2.0 * rng.standard_normal(n)
    xs = [kinetics.dg_thickness_analytic(120, *(lambda b, a: (b, b / a))(*kinetics.rate_constants(
        T[i], "dry", "100", params={"B0": B0[i], "EaB": p["EaB"], "BA0": p["BA0"], "EaBA": EaBA[i]})[:2]))
        for i in range(n)]
    assert r.sigma == pytest.approx(np.std(xs), rel=0.03)
    assert set(r.contributions) == {"B0", "EaBA", "temp_c"}


def test_massoud_sets_are_refused():
    with pytest.raises(ValueError):
        uncertainty.dg_thickness(10, 900, "dry", dg_set="massoud_1985")
