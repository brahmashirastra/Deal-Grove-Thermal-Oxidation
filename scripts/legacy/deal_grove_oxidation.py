"""Legacy adapter (milestone O1). The v1 module now lives in the package `oxidation_kinetics` (src/).
`import deal_grove_oxidation as dg` keeps every v1 name (with scripts/legacy on sys.path);
`python scripts/legacy/deal_grove_oxidation.py` still prints the v1 report and writes the eleven v1 figures
(code in `_legacy_figures.py`, output in build/legacy_figures/, D-17). The current figures are made by
scripts/make_figures.py."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
for _p in (ROOT / "src", HERE):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from oxidation_kinetics import capability as _cap  # noqa: E402
from oxidation_kinetics import sensitivity as _sens  # noqa: E402
from oxidation_kinetics.legacy import *  # noqa: E402,F401,F403
from oxidation_kinetics.legacy import A_TO_UM  # noqa: E402,F401
from oxidation_kinetics.recipe import Segment  # noqa: E402
from oxidation_kinetics.recipe_io import load_recipe, recipe_segments, validate_recipe  # noqa: E402,F401

EXAMPLE_RECIPE = ROOT / "examples" / "example_wet_1000C.yaml"


def default_recipe(soak_min=150.0, soak_temp_c=1000.0):
    """v1 `default_recipe()`, now read from examples/example_wet_1000C.yaml (O2; no recipe in src/).
    As in v1, `soak_min` sets the wet step's duration and `soak_temp_c` replaces every temperature equal to the
    file's soak temperature (ramp-up end, soak, anneal, ramp-down start)."""
    segs = recipe_segments(validate_recipe(load_recipe(EXAMPLE_RECIPE)))
    t_soak = next(s.temp_start_c for s in segs if s.ambient == "wet")
    sub = (lambda t: float(soak_temp_c) if t == t_soak else t)
    return [Segment(s.name, float(soak_min) if s.ambient == "wet" else s.duration_min,
                    sub(s.temp_start_c), sub(s.temp_end_c), s.ambient) for s in segs]


def presoak_oxide_um(soak_temp_c, segments=None, **kw):
    return _cap.presoak_oxide_um(soak_temp_c, segments=default_recipe() if segments is None else segments, **kw)


def presoak_ramp_sensitivity_um_per_min(soak_temp_c, segments=None, **kw):
    return _cap.presoak_ramp_sensitivity_um_per_min(
        soak_temp_c, segments=default_recipe() if segments is None else segments, **kw)


def recipe_monte_carlo(n, soak_min, temp_c, segments=None, **kw):
    return _cap.recipe_monte_carlo(n, soak_min, temp_c, segments=default_recipe() if segments is None else segments,
                                   **kw)


def sensitivity_tornado(soak_min, temp_c, environment, segments=None, **kw):
    return _sens.sensitivity_tornado(soak_min, temp_c, environment,
                                     segments=default_recipe() if segments is None else segments, **kw)


for _f in (presoak_oxide_um, presoak_ramp_sensitivity_um_per_min, recipe_monte_carlo, sensitivity_tornado):
    _f.__doc__ = (getattr(_cap, _f.__name__, None) or getattr(_sens, _f.__name__)).__doc__ + (
        "\n    Legacy adapter: segments default to the example recipe file (O2).")


def run_self_tests(verbose=True):
    """The v1 inline self-tests, now in scripts/legacy/_legacy_selftests.py."""
    from _legacy_selftests import run_self_tests as _run
    return _run(verbose=verbose)


def main(outdir=None):
    import _legacy_figures
    return _legacy_figures.main(outdir=str(ROOT / "build" / "legacy_figures") if outdir is None else outdir)


def __getattr__(name):
    """v1 plotting names (fig_*, helpers) live in _legacy_figures.py; loaded on first use (needs matplotlib)."""
    if name.startswith("__"):          # import machinery probes (__path__, ...) must not load the figures module
        raise AttributeError(name)
    import _legacy_figures
    try:
        return getattr(_legacy_figures, name)
    except AttributeError:
        raise AttributeError(f"module 'deal_grove_oxidation' has no attribute {name!r}") from None


if __name__ == "__main__":
    main()
