"""O1 layout checks (spec O1, Tests): adapter imports, a library without plotting or prints, error types."""
import re
from pathlib import Path

import pytest

SRC = Path(__file__).resolve().parent.parent / "src" / "oxidation_kinetics"


def test_legacy_adapter_imports():
    import deal_grove_oxidation as dg
    import oed
    for name in ("rate_constants", "dg_thickness_analytic", "simulate_isothermal", "simulate_recipe",
                 "default_recipe", "recipe_monte_carlo", "capability", "sensitivity_tornado", "run_self_tests"):
        assert callable(getattr(dg, name))
    for name in ("interstitial_supersaturation", "average_enhancement", "vacancy_response"):
        assert callable(getattr(oed, name))


def test_src_has_no_plotting_or_print():
    for f in SRC.glob("*.py"):
        text = f.read_text(encoding="utf-8")
        code = "\n".join(line for line in text.splitlines() if not line.lstrip().startswith("#"))
        assert not re.search(r"\bprint\(", code), f"print( in {f.name}"
        if f.name in ("interactive.py", "paperstyle.py"):   # D-19, D-20: plotting helpers; matplotlib only inside
            continue                                           # functions (test below)
        assert not re.search(r"\bdef fig_|matplotlib", code), f"plotting in {f.name}"


@pytest.mark.parametrize("name", ["interactive.py", "paperstyle.py"])
def test_plot_helpers_import_matplotlib_lazily(name):
    # D-19, D-20: importing the package (or these modules) never imports matplotlib; no module-level plotting import
    import ast
    tree = ast.parse((SRC / name).read_text(encoding="utf-8"))
    top = [n for n in tree.body if isinstance(n, (ast.Import, ast.ImportFrom))]
    names = [a.name for n in top for a in n.names] + [n.module or "" for n in top if isinstance(n, ast.ImportFrom)]
    assert not any(x.split(".")[0] in ("matplotlib", "ipywidgets") for x in names), names


def test_refusal_error_is_value_error():
    from oxidation_kinetics.errors import RefusalError
    assert issubclass(RefusalError, ValueError)
    with pytest.raises(ValueError):
        raise RefusalError("outside range")


def test_constants_mode_default_is_exact():
    from oxidation_kinetics import constants
    assert constants.DEFAULT_MODE == "exact"
    assert constants.K_B == 8.617333262e-5      # codata2022 p1, T1 transcription
    assert constants.get_mode("book_examples")["k_B"] == 8.617e-5
    with pytest.raises(ValueError):
        constants.get_mode("nonsense")
