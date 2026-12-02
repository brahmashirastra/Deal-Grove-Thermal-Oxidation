"""O4 thin-oxide model (specs/O4_thin_oxide.md). Regression rows (earlier runs of this code or of named own-calculation
scripts) are labelled `regression`; tolerance class T2 unless the row states one."""
from pathlib import Path

import pytest

from oxidation_kinetics import RefusalError, load_recipe, paramdata, run_recipe
from oxidation_kinetics.thin import final_thickness, simulate_isothermal, time_form_constants

EXAMPLE = Path(__file__).resolve().parent.parent / "examples" / "example_wet_1000C.yaml"


def t2(computed, quoted: str):
    mant, _, exp = quoted.partition("e")
    decimals = len(mant.split(".")[1]) if "." in mant else 0
    return abs(computed - float(quoted)) <= 0.5 * 10 ** ((int(exp) if exp else 0) - decimals)


def x75(tc, x0_um, **kw):
    return final_thickness(75.06, tc, "dry", x_init_um=x0_um, **kw)


def test_massoud_agrees_with_icf_printing():
    # massoud1985b_part1 Table I (100) vs plummer2023icf eqs 6.15-6.16 (C0 6.5e6 um/min, L 7 nm; ox.icf.massoud.*)
    c = paramdata.load("massoud")["table_I_C2"]["100"]
    assert c["C2_0"] * 1e-4 == pytest.approx(6.5e6, rel=0.02)
    assert c["EaC2"] == 2.37 and abs(c["L2"] - 70.0) <= 1.5


def test_massoud_1985_nodes_regression():
    # own calc tcad-plan figures/src/massoud_pairing.py: 800 C, 75.06 min, from 6 A, (100): 59.6 A
    assert t2(x75(800, 6e-4, thin_set="massoud_1985") * 1e4, "59.6")


def test_dry_800C_75p06min_from_0p6nm_regression():
    # ICF Table 6-1 + Massoud C2, cross-source regression, not a physics benchmark (F4_massoud.py; VR#14)
    assert t2(x75(800, 6e-4, thin_set="icf_massoud") * 1e3, "4.915")
    assert t2(x75(800, 6e-4, thin_set="none") * 1e3, "2.475")
    assert x75(800, 6e-4) == x75(800, 6e-4, thin_set="icf_massoud")       # v1 default: use_massoud=True


def test_bare_surface_regression():
    assert t2(x75(800, 0.0, thin_set="icf_massoud") * 1e3, "4.501")
    assert t2(x75(800, 0.0, use_massoud=False) * 1e3, "1.878")


def test_massoud_1985_fit_regression():
    assert t2(x75(800, 6e-4, thin_set="massoud_1985_fit") * 1e3, "5.778")   # VR#14


def test_from_20A_pairings():
    # massoud_pairing.py: from 20 A, Massoud nodes 69.6 A, ICF pairing 59.2 A; from 6 A ICF pairing 49.1 A
    assert t2(x75(800, 20e-4, thin_set="massoud_1985") * 1e4, "69.6")
    assert t2(x75(800, 20e-4, thin_set="icf_massoud") * 1e4, "59.2")
    assert t2(x75(800, 6e-4, thin_set="icf_massoud") * 1e4, "49.1")


def test_time_form_tau_800C():
    # massoud1987 Table I at 800 C (ox.mp87.100.800C.*, recomputed VR#9): three digits
    c = time_form_constants(800.0, "100")
    assert t2(c["tau1"], "12.5") and t2(c["tau2"], "183") and t2(c["K1"], "1440") and t2(c["K2"], "730")


def test_time_form_75p06min_regression():
    # F4_massoud.py (VR#14): time form with Massoud's fit B, B/A, from 6 A: 7.206 nm
    assert t2(x75(800, 6e-4, thin_set="massoud_1985_fit", thin_form="time_1987") * 1e3, "7.206")


@pytest.mark.parametrize("tc, dg, icf_c2, fit_c2, fit_dg, time_form", [
    (800, "2.475", "4.915", "5.778", "3.519", "7.206"),
    (900, "12.144", "19.680", "21.515", "14.863", "22.378"),
    (1000, "47.240", "55.378", "60.497", "52.299", "59.526"),
])
def test_f4_table_900_1000C(tc, dg, icf_c2, fit_c2, fit_dg, time_form):
    # Vol I ch02 tab:ox:f4 (own calc F4_massoud.py), nm at 75.06 min from 0.6 nm. The "ICF-literal eqs 6.15-16"
    # column is not a registered set and is not asserted (decision D-14).
    x0 = 6e-4
    assert t2(x75(tc, x0, thin_set="none") * 1e3, dg)
    assert t2(x75(tc, x0, thin_set="icf_massoud") * 1e3, icf_c2)
    assert t2(x75(tc, x0, thin_set="massoud_1985_fit") * 1e3, fit_c2)
    assert t2(x75(tc, x0, thin_set="none", dg_set="massoud_1985_fit") * 1e3, fit_dg)
    assert t2(x75(tc, x0, thin_set="massoud_1985_fit", thin_form="time_1987") * 1e3, time_form)


def test_thin_refuses_off_1atm():
    for thin in ("massoud_1985", "massoud_1985_fit", "icf_massoud"):
        with pytest.raises(RefusalError):
            final_thickness(10.0, 900.0, "dry", pressure_atm=5.0, thin_set=thin)
    assert final_thickness(10.0, 900.0, "dry", pressure_atm=5.0, thin_set="none") > 0


def test_thin_refuses_110():
    for thin in ("massoud_1985", "icf_massoud"):
        with pytest.raises(RefusalError, match="110"):
            final_thickness(10.0, 900.0, "dry", orientation="110", thin_set=thin)


def test_time_form_refuses_cross_source_pairing():
    with pytest.raises(RefusalError, match="Massoud's own"):
        simulate_isothermal(10.0, 900.0, "dry", thin_set="icf_massoud", thin_form="time_1987")


def test_icf_massoud_labelled_cross_source():
    p = run_recipe(EXAMPLE)["provenance"]["parameter_sets"]
    assert p["oxidation.thin"]["name"] == "icf_massoud" and p["oxidation.thin"]["label"] == "cross-source"


def test_recipe_default_thin_is_massoud_1985():
    # D-4: a recipe that names no thin set gets massoud_1985, which also supplies the dry B, B/A
    r = load_recipe(EXAMPLE)
    del r["parameter_sets"]["oxidation.thin"], r["parameter_sets"]["oxidation.dg.dry"]
    res = run_recipe(r)
    p = res["provenance"]["parameter_sets"]
    assert p["oxidation.thin"]["name"] == "massoud_1985"
    assert p["oxidation.dg.dry"] == {"name": "massoud_1985", "source": p["oxidation.thin"]["source"],
                                     "via": "oxidation.thin pairing rule"}
    assert res["final_um"] != run_recipe(EXAMPLE)["final_um"]       # the pinned example stays on icf_massoud
    r["steps"][0] = {"name": "cold dry", "kind": "furnace", "duration": 5, "temp": 750, "ambient": "dry"}
    with pytest.raises(RefusalError, match="800-1000"):
        run_recipe(r)
    r["parameter_sets"]["oxidation.thin_form"] = "time_1987"
    with pytest.raises(RefusalError, match="time form"):
        run_recipe(r)
