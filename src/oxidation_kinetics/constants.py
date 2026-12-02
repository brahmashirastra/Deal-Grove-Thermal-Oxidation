"""Physical constants and constants modes (O1; decision D-5, register C-10).

Modes are explicit and printed in outputs (Vol I ch01 tab:suite:modes):
- ``exact`` (default): k_B = 8.617333262e-5 eV/K, T(K) = T(C) + 273.15. Source: CODATA 2022 recommended values,
  NIST SP 961 (May 2024), (1 K)k = 8.617 333 262... x 10^-5 eV (codata2022 p1).
- ``book_examples``: k_B = 8.617e-5 eV/K, T(K) = T(C) + 273.0, only to reproduce printed worked examples
  (plummer2023icf; tcad-plan registry rows fund.kB.eV_K.book, T0 book offset).
The v1 module used 8.617333e-5 (3e-8 relative from exact); O1 switches to the exact value (D-5).
"""
from __future__ import annotations

MODES = {
    "exact": {"k_B": 8.617333262e-5, "C_TO_K": 273.15},
    "book_examples": {"k_B": 8.617e-5, "C_TO_K": 273.0},
}
DEFAULT_MODE = "exact"

K_B = MODES[DEFAULT_MODE]["k_B"]        # Boltzmann constant, eV/K
C_TO_K = MODES[DEFAULT_MODE]["C_TO_K"]  # Celsius to kelvin


def get_mode(name: str = DEFAULT_MODE) -> dict:
    """Return a copy of the constants of one named mode; unknown names raise ValueError."""
    if name not in MODES:
        raise ValueError(f"unknown constants mode {name!r}; choose one of {sorted(MODES)}")
    return dict(MODES[name], mode=name)
