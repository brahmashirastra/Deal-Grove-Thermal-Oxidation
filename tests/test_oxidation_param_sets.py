"""O3 parameter sets (specs/O3_parameter_sets.md). Values are read from the data file; the printed digits below are
the source's (T1 transcription). Rows quoting own calculations are T2 (half a unit in the last quoted digit, D-3)."""
import pytest

from oxidation_kinetics import RecipeValidationError, RefusalError, paramdata, validate_recipe
from oxidation_kinetics.kinetics import massoud_B_BA, rate_constants

A2 = 1e-8   # A^2 -> um^2
A1 = 1e-4   # A -> um


def t2(computed, quoted: str):
    mant, _, exp = quoted.partition("e")
    decimals = len(mant.split(".")[1]) if "." in mant else 0
    return abs(computed - float(quoted)) <= 0.5 * 10 ** ((int(exp) if exp else 0) - decimals)


def test_icf_table_6_1_transcription():
    # plummer2023icf Table 6-1, PDF p.264 (VR#1): the eight printed numbers, exactly
    d = paramdata.load("oxidation_dg")
    assert [d["dry"]["icf"][k] for k in ("B0", "EaB", "BA0", "EaBA")] == [12.87, 1.23, 1.04e5, 2.0]
    assert [d["wet"]["icf"][k] for k in ("B0", "EaB", "BA0", "EaBA")] == [7.0, 0.78, 2.95e6, 2.05]
    # plummer2000vlsi Table 6.2, PDF p.300 (VR#13, VP1201), per hour
    assert [d["dry"]["pdg2000"][k] for k in ("B0", "EaB", "BA0", "EaBA")] == [7.72e2, 1.23, 6.23e6, 2.0]
    assert [d["wet"]["pdg2000_h2o"][k] for k in ("B0", "EaB", "BA0", "EaBA")] == [3.86e2, 0.78, 1.63e8, 2.05]
    assert [d["wet"]["pdg2000_wet_o2"][k] for k in ("B0", "EaB", "BA0", "EaBA")] == [2.14e2, 0.71, 8.95e7, 2.05]


def test_orientation_chain_is_eq_6_20():
    o = paramdata.load("oxidation_dg")["orientation"]
    assert o["ratio_111_over_100"] == 1.68 and o["ratio_111_over_110"] == 1.4
    b111, b110, b100 = (rate_constants(1000.0, "dry", ori)[1] for ori in ("111", "110", "100"))
    assert b111 / b100 == pytest.approx(1.68, rel=1e-12) and b111 / b110 == pytest.approx(1.4, rel=1e-12)
    assert len({float(rate_constants(1000.0, "dry", ori)[0]) for ori in ("111", "110", "100")}) == 1   # B has none


def test_icf_table_6_1_prefactors_per_hour_100():
    # own calc F3_dg_param_sets.py; ch05 O3: dry 772.2 / 3.714e6, wet 420 / 1.054e8 (per hour, (100))
    dry, wet = paramdata.dg_set("dry", "icf"), paramdata.dg_set("wet", "icf")
    assert t2(dry["B0"] * 60, "772.2") and t2(dry["BA0"] * 60 / 1.68, "3.714e6")
    assert t2(wet["B0"] * 60, "420") and t2(wet["BA0"] * 60 / 1.68, "1.054e8")


def test_pdg2000_wet_ratio_vs_icf():
    # appB tab:b-pdg: PDG H2O (100) per hour 386 / 9.70e7; ICF / PDG = 1.088 (B), 1.086 (B/A) (C-03, alternates)
    pdg, icf = paramdata.dg_set("wet", "pdg2000_h2o"), paramdata.dg_set("wet", "icf")
    assert t2(pdg["B0"] * 60, "386") and t2(pdg["BA0"] * 60 / 1.68, "9.70e7")
    assert t2(icf["B0"] / pdg["B0"], "1.088") and t2(icf["BA0"] / pdg["BA0"], "1.086")
    b_icf, ba_icf, _ = rate_constants(1000.0, "wet", dg_set="icf")
    b_pdg, ba_pdg, _ = rate_constants(1000.0, "wet", dg_set="pdg2000_h2o")
    assert t2(b_icf / b_pdg, "1.088") and t2(ba_icf / ba_pdg, "1.086")      # same at every temperature


def test_pdg2000_dry_matches_icf():
    # ch02: "ICF's dry row is the PDG dry row to 0.1 %". True for B (0.03 %); B/A differs by 0.16 %
    # (1.04e5 x 60 = 6.24e6 against 6.23e6): recorded here, register C-48 (decision D-14).
    icf, pdg = paramdata.dg_set("dry", "icf"), paramdata.dg_set("dry", "pdg2000")
    assert abs(icf["B0"] / pdg["B0"] - 1) <= 1e-3
    assert icf["BA0"] / pdg["BA0"] == pytest.approx(6.24e6 / 6.23e6, rel=1e-10)
    assert icf["EaB"] == pdg["EaB"] and icf["EaBA"] == pdg["EaBA"]


def test_icf_1000C_100_constants():
    # F3_dg_param_sets.py: dry B 0.01044 um^2/h, B/A 0.04496 um/h, A 0.2322 um; wet 0.34325, 0.80857, 0.4245
    B, BA, A = rate_constants(1000.0, "dry")
    assert t2(B * 60, "0.01044") and t2(BA * 60, "0.04496") and t2(A, "0.2322")
    B, BA, A = rate_constants(1000.0, "wet")
    assert t2(B * 60, "0.34325") and t2(BA * 60, "0.80857") and t2(A, "0.4245")


def test_orientation_1000C_dry_BA():
    # ch02_ch03_checks.py: 1.259e-3, 8.99e-4, 7.49e-4 um/min
    for ori, q in (("111", "1.259e-3"), ("110", "8.99e-4"), ("100", "7.49e-4")):
        assert t2(rate_constants(1000.0, "dry", ori)[1], q)


def test_massoud_nodes_are_table_III():
    nodes = {800: (660, 0.43), 850: (1890, 0.93), 900: (5590, 2.08), 950: (12100, 4.01), 1000: (28600, 8.65)}
    for tc, (b, ba) in nodes.items():                      # massoud1985a_kinetics Table III (100), p.1750
        B, BA = massoud_B_BA(tc, "100", "massoud_1985")
        assert B / A2 == pytest.approx(b, rel=1e-12) and BA / A1 == pytest.approx(ba, rel=1e-12)


def test_massoud_fit_vs_table_III():
    # ch02 tab:ox:newtests: the fit is within 12 % of Table III at 800-1000 C; 800 C: 638 vs 660, 0.399 vs 0.43
    for tc in (800, 850, 900, 950, 1000):
        Bn, BAn = massoud_B_BA(tc, "100", "massoud_1985")
        Bf, BAf = massoud_B_BA(tc, "100", "massoud_1985_fit")
        assert abs(Bf / Bn - 1) <= 0.12 and abs(BAf / BAn - 1) <= 0.12, tc
    Bf, BAf = massoud_B_BA(800, "100", "massoud_1985_fit")
    assert t2(Bf / A2, "638") and t2(BAf / A1, "0.399")


def test_massoud_sets_refuse_outside_range_and_110():
    for tc in (799.0, 1001.0):
        with pytest.raises(RefusalError, match="800-1000"):
            massoud_B_BA(tc, "100", "massoud_1985")
    with pytest.raises(RefusalError, match="110"):
        rate_constants(900.0, "dry", "110", dg_set="massoud_1985")
    with pytest.raises(RefusalError, match="100"):
        rate_constants(900.0, "dry", "111", dg_set="massoud_1985_fit")


def test_unknown_set_name_lists_registered():
    with pytest.raises(ValueError, match="registered: icf, pdg2000"):
        rate_constants(1000.0, "dry", dg_set="deal_grove_1965")


def test_sets_never_mixed():
    with pytest.raises(ValueError, match="not registered for dry"):
        rate_constants(1000.0, "dry", dg_set="pdg2000_h2o")       # a wet row cannot serve a dry step
    with pytest.raises(RefusalError, match="dry O2 set"):
        rate_constants(900.0, "wet", dg_set="massoud_1985")
    recipe = {"recipe_version": "1.0", "name": "mix", "units": {"time": "min", "temperature": "C", "thickness": "um"},
              "parameter_sets": {"oxidation.thin": "massoud_1985", "oxidation.dg.dry": "pdg2000"},
              "steps": [{"name": "dry", "kind": "furnace", "duration": 10, "temp": 900, "ambient": "dry"}]}
    with pytest.raises(RecipeValidationError, match="pairing rule"):
        validate_recipe(recipe)
