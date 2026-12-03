"""Notebooks in examples/notebooks/ are valid nbformat 4 JSON with no stored outputs, and every `ox.<name>` they call
exists in oxidation_kinetics.interactive (D-19)."""
import json
import re
from pathlib import Path

from oxidation_kinetics import interactive

ROOT = Path(__file__).resolve().parent.parent
NOTEBOOKS = sorted((ROOT / "examples" / "notebooks").glob("*.ipynb"))


def test_notebooks_exist():
    assert [p.name for p in NOTEBOOKS] == ["explore_oxidation.ipynb"]


def test_valid_nbformat4_without_outputs():
    for p in NOTEBOOKS:
        nb = json.loads(p.read_text(encoding="utf-8"))
        assert nb["nbformat"] == 4 and isinstance(nb["cells"], list) and nb["cells"]
        for c in nb["cells"]:
            assert c["cell_type"] in ("markdown", "code") and isinstance(c["source"], list)
            if c["cell_type"] == "code":
                assert c["outputs"] == [] and c["execution_count"] is None, p.name


def test_called_functions_exist():
    for p in NOTEBOOKS:
        nb = json.loads(p.read_text(encoding="utf-8"))
        src = "".join("".join(c["source"]) for c in nb["cells"] if c["cell_type"] == "code")
        called = set(re.findall(r"\box\.(\w+)", src))
        assert called, p.name
        assert called <= set(interactive.FUNCTIONS), called - set(interactive.FUNCTIONS)
        for name in called:
            assert callable(getattr(interactive, name))


def test_colab_cell_installs_this_repo_with_interactive_extra():
    nb = json.loads(NOTEBOOKS[0].read_text(encoding="utf-8"))
    first = "".join(nb["cells"][1]["source"])
    assert "google.colab" in first and "[interactive]" in first
    assert "github.com/brahmashirastra/deal-grove-thermal-oxidation" in first


def test_binder_installs_interactive_extra():
    assert 'pip install ".[interactive]"' in (ROOT / ".binder" / "postBuild").read_text(encoding="utf-8")
    assert (ROOT / ".binder" / "runtime.txt").read_text(encoding="utf-8").strip() == "python-3.12"
