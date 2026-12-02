"""O6 OED (specs/O6_oed.md). Legacy rows stay in tests/test_oxidation.py; this file adds the new rows.
Rows from an earlier run of this code are labelled regression; tolerance class T2 unless stated."""
import numpy as np
import pytest

from oxidation_kinetics import RefusalError, oed


def t2(computed, quoted: str):
    mant, _, exp = quoted.partition("e")
    decimals = len(mant.split(".")[1]) if "." in mant else 0
    return abs(computed - float(quoted)) <= 0.5 * 10 ** ((int(exp) if exp else 0) - decimals)


def test_am82_transcription():
    # antoniadis1982 eq 5a and Table III, as printed (T1)
    assert oed.KI_OVER_CI_STAR == {1000.0: 301.1, 1090.0: 56.3, 1100.0: 45.8}
    assert oed.F_I_AM82 == {"phosphorus": 0.38, "boron": 0.30, "arsenic": 0.35, "antimony": 0.015}
    assert oed.F_I_ICF == {"boron": 1.0, "phosphorus": 1.0, "arsenic": 0.4, "antimony": 0.02}   # ICF Table 7.4
    assert oed.GROWTH_RATE_EXPONENT == 0.5


def test_supersaturation_at_fixed_rates():
    # tcad-plan figures/src/ch02_ch03_checks.py: 10.5 and 31.1 at 1e-3 and 1e-2 um/min, 1000 C (eq 15)
    assert t2(oed.interstitial_supersaturation(1e-3, 1000.0), "10.5")
    assert t2(oed.interstitial_supersaturation(1e-2, 1000.0), "31.1")


def test_average_supersaturation_1000C_60min():
    # regression under icf_massoud (the pairing ch02_ch03_checks.py used): 9.27, dry (100), bare, 60 min
    assert t2(oed.average_supersaturation(60.0, 1000.0, thin_set="icf_massoud"), "9.27")
    assert oed.average_supersaturation(60.0, 1000.0) == oed.average_supersaturation(60.0, 1000.0,
                                                                                    thin_set="icf_massoud")


def test_vacancy_response_lag():
    # eq 14 vs ICF eq 7.60: starts at equilibrium, falls, and lags the steady state 1/S (stays above it)
    tt, cv = oed.vacancy_response(60.0, 1000.0)
    _, _, rate = oed.growth_history(60.0, 1000.0)
    s = oed.interstitial_supersaturation(rate, 1000.0)
    assert cv[0] == 1.0
    assert cv[-1] < cv[len(cv) // 10] < 1.0
    assert np.all(cv[1:] >= 1.0 / s[1:] - 1e-12)


def test_am82_table_i_diffusivity():
    # repo self-test 5: every Table I diffusivity entry within 45 % (stated); worst found 28 % (PROVENANCE)
    worst = max(abs(oed.average_enhancement(sp, t, T) / d - 1)
                for (sp, T), rows in oed.TABLE_I.items() for t, d, _ in rows)
    assert worst < 0.45


def test_f_I_sets_never_mixed():
    with pytest.raises(RefusalError, match="C-20"):
        oed.average_enhancement("boron", 30.0, 1000.0, f_i_set="icf")
    with pytest.raises(ValueError, match="registered: am82, icf"):
        oed.f_i_value("boron", "fair1981")


def test_f_I_disagreement_asserted():
    # repo self-test 6, C-20: boron am82 < 0.5 < icf; arsenic within 0.1
    assert oed.f_i_value("boron", "am82") < 0.5 < oed.f_i_value("boron", "icf")
    assert abs(oed.f_i_value("arsenic", "am82") - oed.f_i_value("arsenic", "icf")) < 0.1


def test_species_temperature_pairing():
    # AM82 Table III: P and B at 1000 C, As at 1090 C, Sb at 1100 C; any other pairing is refused (T8)
    with pytest.raises(RefusalError, match="1090"):
        oed.average_enhancement("arsenic", 30.0, 1000.0)
    with pytest.raises(RefusalError):
        oed.average_supersaturation(30.0, 1050.0)


def test_oed_am82_table_I_under_massoud_1985():
    # C-40: the rerun under massoud_1985 is reported (PROVENANCE), not asserted. Only 1000 C is in the Massoud
    # range; 1090 and 1100 C are refused by the set (direction row, T8).
    errs = oed.table_i_supersaturation_errors("massoud_1985")
    assert set(errs) == {("phosphorus", 1000.0), ("boron", 1000.0)}
    with pytest.raises(RefusalError, match="800-1000"):
        oed.average_supersaturation(30.0, 1090.0, thin_set="massoud_1985")
