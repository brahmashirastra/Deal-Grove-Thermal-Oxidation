"""docs/parameter_sets.md names every registered parameter set and its default (D-19)."""
from pathlib import Path

from oxidation_kinetics.parameter_sets import DEFAULTS, REGISTRY

DOC = (Path(__file__).resolve().parent.parent / "docs" / "parameter_sets.md").read_text(encoding="utf-8")


def test_every_registered_set_is_documented():
    rows = {(line.split("|")[1].strip(" `"), line.split("|")[2].strip(" `")): line
            for line in DOC.splitlines() if line.startswith("| `")}
    assert set(rows) == {(k, n) for k, sets in REGISTRY.items() for n in sets}
    for kind, name in DEFAULTS.items():
        assert rows[(kind, name)].rstrip().endswith("| yes |"), (kind, name)
