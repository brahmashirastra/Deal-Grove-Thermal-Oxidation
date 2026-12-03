"""The notebook plot functions (src/oxidation_kinetics/interactive.py, D-19): each returns a matplotlib Figure, its
numbers come from the package, and a refused combination comes back as a readable figure, not a traceback."""
import subprocess
import sys

import numpy as np
import pytest

from oxidation_kinetics import interactive as ix
from oxidation_kinetics import paperstyle

pytest.importorskip("matplotlib")
from matplotlib.figure import Figure  # noqa: E402

from oxidation_kinetics.thin import simulate_isothermal  # noqa: E402

DEFAULTS = {name: {} for name in ix.FUNCTIONS}
DEFAULTS["cpk_vs_sigma"] = {"n": 2000}


@pytest.mark.parametrize("name", ix.FUNCTIONS)
def test_returns_figure(name):
    fig = getattr(ix, name)(**DEFAULTS[name])
    assert isinstance(fig, Figure) and fig.axes
    assert not hasattr(fig, "refusal"), getattr(fig, "refusal", "")


def test_growth_curve_numbers_are_the_package_numbers():
    fig = ix.growth_curve(temp_c=900.0, ambient="dry", minutes=100.0, thin_set="massoud_1985")
    y = fig.axes[0].lines[0].get_ydata()
    _, x = simulate_isothermal(100.0, 900.0, "dry", thin_set="massoud_1985", n_pts=200)
    assert np.allclose(y, x * 1e3, rtol=0, atol=1e-12)


def test_recipe_profile_default_is_the_example_recipe():
    fig = ix.recipe_profile()
    assert round(fig.result["final_um"], 4) == 0.7406                 # regression, spec O2


def test_cpk_figure_carries_both_scenarios():
    fig = ix.cpk_vs_sigma(n=2000)
    assert fig.capability["A"]["scenario"] == "A_whole_recipe"
    assert fig.capability["B"]["scenario"] == "B_isothermal_soak"


@pytest.mark.parametrize("call", [
    lambda: ix.growth_curve(temp_c=1100.0, ambient="dry", thin_set="massoud_1985"),   # outside 800-1000 C
    lambda: ix.thin_regime(temp_c=1100.0, thin_set="massoud_1985"),
    lambda: ix.thin_regime(thin_set="none"),
    lambda: ix.recipe_profile(soak_temp_c=1100.0, thin_set="massoud_1985"),           # dry ramp beyond 1000 C
    lambda: ix.compare_sets(ambient="steam"),
])
def test_refusals_become_figures(call):
    fig = call()
    assert isinstance(fig, Figure) and "Refused" in fig.axes[0].texts[0].get_text()
    assert fig.refusal


def test_compare_sets_lists_refused_sets():
    fig = ix.compare_sets(temp_c=1100.0, ambient="dry")
    assert any(r.startswith("thin massoud_1985") for r in fig.refused)
    assert any(paperstyle.setname("icf_massoud") in line.get_label() for line in fig.axes[0].lines)


def test_wet_extrapolation_is_flagged():
    fig = ix.recipe_profile(soak_temp_c=850.0)
    assert any("C-04" in t.get_text() for t in fig.axes[1].texts)


def test_style_is_the_shared_paper_style():
    # the notebook figures use paperstyle without LaTeX, with the same palette as scripts/make_figures.py
    import matplotlib
    sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent.parent / "scripts"))
    import make_figures
    ix.growth_curve()
    assert not matplotlib.rcParams["text.usetex"] and matplotlib.rcParams["mathtext.fontset"] == "cm"
    assert ix.PALETTE == paperstyle.PALETTE and make_figures.SET_COLOR["icf"] == ix.SET_COLOR["icf"]
    assert not hasattr(make_figures, "STYLE")


def test_import_does_not_load_matplotlib():
    code = "import sys, oxidation_kinetics.interactive; print('matplotlib' in sys.modules)"
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    assert out.stdout.strip() == "False"
