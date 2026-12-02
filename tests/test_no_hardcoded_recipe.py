"""O2 guard (Vol I ch01 gate (a); decision D-10): no recipe literal in src/.

The patterns are built from the shipped example files at test time, so the guard follows the files: for every step,
any of its temperatures, its duration and its ambient as a string literal on one source line (a segment written in
code, as v1 wrote them), plus the removed function name. Decision D-13 refines D-10 by adding the ambient."""
import re
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "src" / "oxidation_kinetics"


def _num(v):
    v = float(v)
    s = f"{v:g}"
    return rf"(?<![\w.]){re.escape(s)}(?:\.0+)?(?![\w.])"


def _patterns():
    pats = []
    for f in sorted((ROOT / "examples").glob("*.yaml")):
        for st in yaml.safe_load(f.read_text(encoding="utf-8"))["steps"]:
            d = _num(st["duration"])
            amb = rf"""["']{re.escape(st["ambient"])}["']"""
            for k in ("temp", "temp_from", "temp_to"):
                if k in st:
                    t = _num(st[k])
                    pats.append((f"{f.name}: {st['name']} ({st[k]} with {st['duration']})",
                                 (re.compile(rf"{t}.*{d}|{d}.*{t}"), re.compile(amb))))
    return pats


def test_no_recipe_literals_in_src():
    pats = _patterns()
    assert pats, "no example recipe found in examples/"
    hits = []
    for f in sorted(SRC.rglob("*.py")):
        for n, line in enumerate(f.read_text(encoding="utf-8").splitlines(), 1):
            for label, (rx, amb) in pats:
                if rx.search(line) and amb.search(line):
                    hits.append(f"{f.relative_to(ROOT)}:{n}: {label}: {line.strip()}")
    assert not hits, "recipe literal(s) in src/:\n" + "\n".join(hits)


def test_default_recipe_removed():
    import oxidation_kinetics
    import oxidation_kinetics.legacy as legacy
    import oxidation_kinetics.recipe as recipe
    for mod in (oxidation_kinetics, legacy, recipe):
        assert not hasattr(mod, "default_recipe")
    for f in SRC.rglob("*.py"):
        assert "default_recipe" not in f.read_text(encoding="utf-8"), f.name
