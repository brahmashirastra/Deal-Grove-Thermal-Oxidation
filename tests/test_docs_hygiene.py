"""O5 (C-01): the unsourced "3.20 nm at 75.06 min, 800 C, from 0.6 nm" figure is withdrawn and must not return as a
benchmark in src/, tests/, README.md or docs/. This file is the one documented non-benchmark mention."""
import re
from pathlib import Path

from oxidation_kinetics.thin import time_for_thickness_numeric

ROOT = Path(__file__).resolve().parent.parent
PATTERN = re.compile(r"(?<![\d.])(3\.20?\s*nm|32(\.0)?\s*(A|Å|angstrom)\b|0\.0032\b)")


def test_no_3p20nm_benchmark():
    files = [*ROOT.joinpath("src").rglob("*.py"), *ROOT.joinpath("src").rglob("*.yaml"),
             *ROOT.joinpath("tests").rglob("*.py"), *ROOT.joinpath("tests").rglob("*.yaml"), ROOT / "README.md",
             *ROOT.joinpath("docs").rglob("*.md")]
    hits = []
    for f in files:
        if f.name == Path(__file__).name or not f.exists():
            continue
        for n, line in enumerate(f.read_text(encoding="utf-8").splitlines(), 1):
            if PATTERN.search(line):
                hits.append(f"{f.relative_to(ROOT)}:{n}: {line.strip()}")
    assert not hits, "\n".join(hits)


def test_3p20nm_is_reached_at_42min_not_75min():
    # documented non-benchmark (ch02, ch02_ch03_checks.py): the ICF + C2 pairing reaches 3.20 nm from 0.6 nm after
    # 42.01 min at 800 C, nowhere near 75.06 min. Recorded, T2.
    t = time_for_thickness_numeric(0.0032, 800.0, "dry", x_init_um=0.0006, thin_set="icf_massoud")
    assert abs(t - 42.01) <= 0.005


DOCS = [ROOT / "README.md", ROOT / "PROVENANCE.md", *ROOT.joinpath("docs").rglob("*.md")]


def test_icf_citation_year():
    # C-09: plummer2023icf (online Dec 2023, hardback Jan 2024); never "Cambridge, 2022"
    bad = [f"{f.name}:{n}" for f in DOCS if f.exists()
           for n, line in enumerate(f.read_text(encoding="utf-8").splitlines(), 1)
           if re.search(r"Cambridge,\s*2022|plummer2022", line)]
    assert not bad, bad


def test_cpk_quotes_labelled():
    # C-24: a paragraph that quotes a Cpk value names its scenario (whole recipe or isothermal soak)
    num = re.compile(r"Cpk[^.\n]{0,40}?\d\.\d")
    label = re.compile(r"whole[- ]recipe|scenario|isothermal", re.I)
    bad = []
    for f in DOCS:
        if not f.exists():
            continue
        for para in re.split(r"\n\s*\n", f.read_text(encoding="utf-8")):
            if num.search(para) and not label.search(para):
                bad.append(f"{f.name}: {para.strip()[:80]}")
    assert not bad, bad
