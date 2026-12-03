"""Overlap check for the figures of make_figures.py (D-20, D-21): legends and text labels against plotted line points
and bars, and against each other. Runs every figure function in memory (nothing is written) and prints one line per
overlap; exit status 1 when there is any.

    PAPERSTYLE_USETEX=0 python scripts/check_figure_overlap.py [fig06 fig07 ...]
"""
from __future__ import annotations

import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import make_figures as mf  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.legend import Legend  # noqa: E402
from matplotlib.text import Annotation, Text  # noqa: E402

FOUND = []


_line_points, _hits = mf.line_points, mf.box_hits


def check(fig, name):
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    boxes = []                                    # (kind, label, bbox) of the whole figure
    for ax in fig.axes:
        own = []
        for child in ax.get_children():
            if isinstance(child, Legend):
                own.append(("legend", "legend", child.get_window_extent(rend)))
            elif isinstance(child, Text) and child.get_text() and child.get_visible() and (
                    isinstance(child, Annotation) or child in ax.texts):
                own.append(("text", child.get_text()[:24], Text.get_window_extent(child, rend)))
        boxes += own
        pts = _line_points(ax)
        bars = [p.get_window_extent(rend) for c in ax.containers for p in c.patches]
        for kind, lab, bb in own:
            n = _hits(bb, pts)
            if n:
                FOUND.append(f"{name}: {kind} '{lab}' covers {n} line points")
            for b in bars:
                if b.overlaps(bb) and b.width > 0 and b.height > 0:
                    FOUND.append(f"{name}: {kind} '{lab}' covers a bar")
                    break
    for t in fig.texts:
        boxes.append(("text", t.get_text()[:24], t.get_window_extent(rend)))
    for i, (k1, l1, b1) in enumerate(boxes):
        for k2, l2, b2 in boxes[i + 1:]:
            if b1.overlaps(b2):
                FOUND.append(f"{name}: {k1} '{l1}' overlaps {k2} '{l2}'")
    for kind, lab, bb in boxes:
        fb = fig.bbox
        if bb.x0 < fb.x0 - 1 or bb.x1 > fb.x1 + 1 or bb.y0 < fb.y0 - 1 or bb.y1 > fb.y1 + 1:
            FOUND.append(f"{name}: {kind} '{lab}' leaves the figure")


def main(argv=None):
    only = (argv if argv is not None else sys.argv[1:])
    mf.apply_style()

    def finish(fig, outdir, stem):
        check(fig, stem)
        plt.close(fig)

    mf.finish = finish
    with tempfile.TemporaryDirectory() as d:
        for f in mf.FIGURES:
            if only and f.__name__ not in only:
                continue
            f(d)
    for line in FOUND:
        print(line)
    print(f"{len(FOUND)} overlap(s)")
    return 1 if FOUND else 0


if __name__ == "__main__":
    sys.exit(main())
