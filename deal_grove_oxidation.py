"""Legacy adapter (milestone O1). The v1 module now lives in the package `oxidation_kinetics` (src/).
`import deal_grove_oxidation as dg` keeps every v1 name; `python deal_grove_oxidation.py` still prints the report and
writes the figures (now `figures/make_figures.py`)."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
for _p in (HERE / "src", HERE / "tests"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from oxidation_kinetics.legacy import *  # noqa: E402,F401,F403
from oxidation_kinetics.legacy import A_TO_UM  # noqa: E402,F401


def run_self_tests(verbose=True):
    """The v1 inline self-tests, now in tests/_legacy_selftests.py."""
    from _legacy_selftests import run_self_tests as _run
    return _run(verbose=verbose)


def main(outdir=None):
    sys.path.insert(0, str(HERE / "figures"))
    import make_figures
    return make_figures.main(outdir=str(HERE / "figures") if outdir is None else outdir)


def __getattr__(name):
    """v1 plotting names (fig_*, helpers) live in figures/make_figures.py; loaded on first use (needs matplotlib)."""
    sys.path.insert(0, str(HERE / "figures"))
    import make_figures
    try:
        return getattr(make_figures, name)
    except AttributeError:
        raise AttributeError(f"module 'deal_grove_oxidation' has no attribute {name!r}") from None


if __name__ == "__main__":
    main()
