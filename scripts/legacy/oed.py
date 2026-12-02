"""Legacy adapter (milestone O1): the OED model now lives in `oxidation_kinetics.oed`.
`import oed` keeps every v1 name (with scripts/legacy on sys.path); `python scripts/legacy/oed.py` still runs the v1
report and its checks."""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
for _p in (HERE.parent.parent / "src", HERE):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from oxidation_kinetics.oed import *  # noqa: E402,F401,F403
from oxidation_kinetics.oed import (  # noqa: E402,F401
    F_I_AM82,
    GROWTH_RATE_EXPONENT,
    KI_OVER_CI_STAR,
    TABLE_I,
    TAU_V_S,
    _check_temp,
)

if __name__ == "__main__":
    from _legacy_oed_report import main
    main()
