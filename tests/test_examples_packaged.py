"""The example recipes ship inside the package (installed-wheel quick start) and stay identical to examples/."""
from pathlib import Path

import pytest

from oxidation_kinetics import examples, run_recipe

ROOT = Path(__file__).resolve().parent.parent


def test_packaged_examples_match_repo_examples():
    repo = sorted(p.name for p in (ROOT / "examples").glob("*.yaml"))
    assert examples.names() == repo
    for name in repo:
        assert examples.path(name).read_bytes() == (ROOT / "examples" / name).read_bytes(), name


def test_packaged_example_runs():
    # regression: the O2 example recipe, 0.7406 um (four digits, spec O2)
    assert round(run_recipe(examples.path("example_wet_1000C.yaml"))["final_um"], 4) == 0.7406


def test_unknown_example_refused():
    with pytest.raises(ValueError, match="shipped"):
        examples.path("nonsense.yaml")
