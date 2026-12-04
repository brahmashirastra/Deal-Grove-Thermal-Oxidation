"""O5 thin-regime benchmark against eye-read points of massoud1987 Fig. 5 (specs/O5_thin_benchmark.md).

The only physics benchmark of the thin regime. The start thickness is the printed native oxide, 10-15 A
(massoud1987 p.3416), run at both ends. Each point must lie within the model band over that range, widened by
the T5 model tolerance (4 %, D-3) and the +/-5 A reading uncertainty added in quadrature. `massoud_1985` was
fitted by Massoud to these same runs, so this is a consistency check, not an independent validation;
the cross-source `icf_massoud` pairing is recorded as low by 4-25 % at every point (direction row, not a pass of
that pairing). Points are eye-read, not digitised (C-01)."""
from pathlib import Path

import pytest
import yaml

from oxidation_kinetics.thin import simulate_isothermal

DATA = yaml.safe_load((Path(__file__).parent / "data" / "massoud1987_fig5_eyeread.yaml").read_text(encoding="utf-8"))
X0_UM = DATA["x0_A"] * 1e-4
X0_RANGE_UM = [x * 1e-4 for x in DATA["x0_range_A"]]
READ_A = DATA["uncertainty_A"]


def thickness_A(t, tc, x0_um, thin_set):
    return simulate_isothermal(t, tc, "dry", x_init_um=x0_um, thin_set=thin_set, n_pts=2)[1][-1] * 1e4


def deviations(tc, thin_set):
    pts = DATA["points"][tc]
    t_end = max(t for t, _ in pts)
    out = []
    for t, x in pts:
        tt, xx = simulate_isothermal(t, tc, "dry", x_init_um=X0_UM, thin_set=thin_set, n_pts=2)
        out.append((xx[-1] * 1e4 - x) / x)
    assert t_end > 0
    return out


@pytest.mark.eyeread
@pytest.mark.parametrize("tc", [800, 900, 1000])
def test_fig5_massoud_1985(tc):
    misses = []
    for t, x in DATA["points"][tc]:
        lo, hi = (thickness_A(t, tc, x0, "massoud_1985") for x0 in X0_RANGE_UM)
        tol = (READ_A ** 2 + (0.04 * x) ** 2) ** 0.5
        if not lo - tol <= x <= hi + tol:
            misses.append((t, x, round(lo, 1), round(hi, 1), round(tol, 1)))
    assert not misses, misses


@pytest.mark.eyeread
def test_fig5_icf_massoud_is_low():
    dev = [d for tc in (800, 900, 1000) for d in deviations(tc, "icf_massoud")]
    assert max(dev) <= -0.04 and min(dev) >= -0.25, [f"{d:+.1%}" for d in dev]
