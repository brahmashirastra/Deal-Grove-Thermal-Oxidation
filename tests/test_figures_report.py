"""V5 bookkeeping without running matplotlib: the committed figures, the expected text report that CI diffs, and the
figure functions of scripts/make_figures.py name the same files; every figure has a PDF beside its PNG; the README
embeds only files that exist; demos stay under 1 MB each (D-18, D-20)."""
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FIGS = ROOT / "docs" / "figures"
REPORT = ROOT / "tests" / "data" / "figures_report_expected.txt"


def test_report_lists_every_committed_figure():
    committed = sorted(p.name for p in FIGS.glob("fig*.png"))
    reported = re.findall(r"^(fig\d\d_\w+\.png)$", REPORT.read_text(encoding="utf-8"), re.M)
    assert committed and reported == committed


def test_report_has_caption_and_source_per_figure():
    blocks = REPORT.read_text(encoding="utf-8").split("\n\n")[1:]
    for b in blocks:
        lines = b.splitlines()
        assert lines[1].startswith("  caption: ") and lines[2].startswith("  source: "), lines[0]


def test_generator_writes_the_reported_files():
    src = (ROOT / "scripts" / "make_figures.py").read_text(encoding="utf-8")
    written = sorted(set(re.findall(r'"(fig\d\d_\w+)"', src)))
    assert written == sorted(p.stem for p in FIGS.glob("fig*.png"))


def test_every_figure_has_a_pdf():
    pngs = sorted(p.stem for p in FIGS.glob("fig*.png"))
    pdfs = sorted(p.stem for p in (FIGS / "pdf").glob("fig*.pdf"))
    assert pngs and pdfs == pngs


def test_figures_numbered_consecutively():
    nums = [int(p.name[3:5]) for p in sorted(FIGS.glob("fig*.png"))]
    assert nums == list(range(1, len(nums) + 1))


def test_readme_references_existing_figures():
    text = (ROOT / "README.md").read_text(encoding="utf-8")
    refs = set(re.findall(r"docs/figures/[\w./-]+", text))
    assert refs
    missing = sorted(r for r in refs if not (ROOT / r).exists())
    assert not missing, missing


def test_demos_present_and_small():
    demos = sorted(FIGS.glob("demo_*.gif"))
    assert [p.name for p in demos] == ["demo_cpk_vs_sigma.gif", "demo_massoud_switch.gif", "demo_recipe_growth.gif"]
    for p in demos:
        assert p.stat().st_size < 1_000_000, p.name      # design choice (D-20): README budget per GIF
