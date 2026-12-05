"""Rigor layer R1, item 1: provenance chains. Every number traced, every chain re-computed (spec R1)."""
import copy
from pathlib import Path

import pytest

from oxidation_kinetics import provenance as P

KNOWN = Path(__file__).parent / "data" / "provenance_known_failures.txt"


def _known():
    return {ln.strip() for ln in KNOWN.read_text("utf-8").splitlines() if ln.strip() and not ln.startswith("#")}


def test_no_new_provenance_failures():
    # ratchet (D-25): every failure is listed by name; a new one fails CI, a fixed one must be removed from the list
    res = P.check()
    got = set(P.failure_keys(res))
    new = sorted(got - _known())
    fixed = sorted(_known() - got)
    assert not new, "new provenance failures:\n" + "\n".join(new) + "\n" + P.report(res, listing=True)
    assert not fixed, "these now pass; delete them from provenance_known_failures.txt:\n" + "\n".join(fixed)


def test_every_number_is_covered_or_failing():
    res = P.check()
    c = res.counts()
    assert c["numbers"] == c["pass"] + c["fail"] and c["numbers"] > 150


def _mutated(site, fn):
    recs = copy.deepcopy(P.load_records())
    for r in recs["records"]:
        if r["site"] == site:
            fn(r)
    return P.check(recs)


def _cats(res, where):
    return {cat for cat, w, _ in res.failures if w.startswith(where)}


def test_checker_catches_a_unit_slip():
    # ICF prints um^2/min; a record that says um^2/h breaks the chain
    site = "data/oxidation_dg.yaml#/dry/icf/B0"
    res = _mutated(site, lambda r: r["printed"].update(units="um**2/h"))
    assert "BROKEN" in _cats(res, site)


def test_checker_catches_a_miscopied_digit():
    site = "data/massoud.yaml#/table_III/nodes/100"
    res = _mutated(site, lambda r: r["printed"]["cells"].update({"1000/1": "8.56"}))
    assert "BROKEN" in _cats(res, site + "/1000/1")


def test_checker_catches_a_loader_conversion_slip():
    # the PDG sets are printed per hour; the loader must hand the model per-minute values
    site = "data/oxidation_dg.yaml#/dry/pdg2000/B0"
    res = _mutated(site, lambda r: r["runtime"][0].update(units="um**2/h"))
    assert "BROKEN" in _cats(res, site)


def test_checker_flags_a_dropped_record_as_untraced():
    recs = copy.deepcopy(P.load_records())
    recs["records"] = [r for r in recs["records"] if r["site"] != "kinetics.py#BORON/Ea_eV"]
    assert "UNTRACED" in _cats(P.check(recs), "kinetics.py#BORON/Ea_eV")


def test_disputed_values_stay_failing():
    res = P.check()
    assert {"DISPUTED kinetics.py#SI_CONSUMED_FRACTION", "DISPUTED oed.py#TABLE_I"} <= set(P.failure_keys(res))


@pytest.mark.parametrize("text,value", [("1.04 × 10^5", 1.04e5), ("6.57 x 10^10", 6.57e10), ("28,600", 28600.0),
                                        ("8.617 333 262", 8.617333262), ("−0.5", -0.5), ("1.04e5", 1.04e5)])
def test_printed_number_parser(text, value):
    from oxidation_kinetics.units import parse_printed
    assert parse_printed(text) == pytest.approx(value, rel=1e-15)
