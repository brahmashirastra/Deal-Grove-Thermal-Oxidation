"""O5 thin-regime benchmark against eye-read points of massoud1987 Fig. 5 (specs/O5_thin_benchmark.md).

The only physics benchmark of the thin regime. Tolerance class T5 (design choice, D-3): the default pairing
`massoud_1985` within 4 % of every eye-read point (worst found 3.2 %, tcad-plan figures/src/massoud_pairing.py);
the cross-source `icf_massoud` pairing is recorded as low by 4-25 % at every point (direction row, not a pass of
that pairing). Points are eye-read, not digitised (C-01)."""
from pathlib import Path

import pytest
import yaml

from oxidation_kinetics.thin import simulate_isothermal

DATA = yaml.safe_load((Path(__file__).parent / "data" / "massoud1987_fig5_eyeread.yaml").read_text(encoding="utf-8"))
X0_UM = DATA["x0_A"] * 1e-4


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
    dev = deviations(tc, "massoud_1985")
    assert max(abs(d) for d in dev) <= 0.04, [f"{d:+.1%}" for d in dev]


@pytest.mark.eyeread
def test_fig5_icf_massoud_is_low():
    dev = [d for tc in (800, 900, 1000) for d in deviations(tc, "icf_massoud")]
    assert max(dev) <= -0.04 and min(dev) >= -0.25, [f"{d:+.1%}" for d in dev]
