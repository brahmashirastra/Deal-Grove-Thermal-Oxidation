"""The shared figure style (src/oxidation_kinetics/paperstyle.py, D-20): no matplotlib at import, Computer Modern
fallback without LaTeX, and label helpers whose output draws in both modes."""
import subprocess
import sys

import pytest

from oxidation_kinetics import paperstyle


def test_import_does_not_load_matplotlib():
    code = "import sys, oxidation_kinetics.paperstyle; print('matplotlib' in sys.modules)"
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    assert out.stdout.strip() == "False"


def test_fallback_uses_computer_modern_math():
    pytest.importorskip("matplotlib")
    import matplotlib
    assert paperstyle.apply(usetex=False) is False
    assert matplotlib.rcParams["mathtext.fontset"] == "cm"
    assert not matplotlib.rcParams["text.usetex"] and not paperstyle.usetex()


def test_fallback_labels_draw():
    pytest.importorskip("matplotlib")
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    paperstyle.apply(usetex=False)
    fig = Figure(figsize=paperstyle.figsize(paperstyle.SINGLE))
    FigureCanvasAgg(fig)
    ax = fig.add_subplot()
    ax.plot([0, 1], [0, 1], label=paperstyle.text("a_b 5%") + " " + paperstyle.setname("massoud_1985"))
    ax.set_xlabel(r"Temperature ($^\circ$C)")
    ax.legend()
    paperstyle.panel_label(ax, "a")
    fig.canvas.draw()


def test_usetex_escapes_text():
    if not paperstyle.latex_available():
        pytest.skip("LaTeX not installed (CI uses the matplotlib Computer Modern fallback)")
    pytest.importorskip("matplotlib")
    try:
        paperstyle.apply(usetex=True)
        assert paperstyle.text("a_b 5%") == r"a\_b 5\%"
        assert paperstyle.text(r"x_1 $x_1$ 5%") == r"x\_1 $x_1$ 5\%"
        assert paperstyle.setname("massoud_1985") == r"\texttt{massoud\_1985}"
    finally:
        paperstyle.apply(usetex=False)
