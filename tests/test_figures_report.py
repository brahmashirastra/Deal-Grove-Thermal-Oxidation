"""V5 bookkeeping without running matplotlib: the committed figures, the expected text report that CI diffs, and the
figure functions of scripts/make_figures.py name the same files; demos stay under the 2 MB README budget (D-18)."""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FIGS = ROOT / "docs" / "figures"
REPORT = ROOT / "tests" / "data" / "figures_report_expected.txt"


def test_report_lists_every_committed_figure():
    committed = sorted(p.name for p in FIGS.glob("fig*.png"))
    reported = re.findall(r"^(fig\d\d_\w+\.png)$", REPORT.read_text(encoding="utf-8"), re.M)
    assert committed and reported == committed


def test_generator_writes_the_reported_files():
    src = (ROOT / "scripts" / "make_figures.py").read_text(encoding="utf-8")
    written = sorted(set(re.findall(r'"(fig\d\d_\w+\.png)"', src)))
    assert written == sorted(p.name for p in FIGS.glob("fig*.png"))


def test_figures_numbered_consecutively():
    nums = [int(p.name[3:5]) for p in sorted(FIGS.glob("fig*.png"))]
    assert nums == list(range(1, len(nums) + 1))


def test_demos_present_and_small():
    demos = sorted(FIGS.glob("demo_*.gif"))
    assert [p.name for p in demos] == ["demo_cpk_vs_sigma.gif", "demo_massoud_switch.gif", "demo_recipe_growth.gif"]
    for p in demos:
        assert p.stat().st_size < 2_000_000, p.name      # design choice (D-18): README budget per GIF
