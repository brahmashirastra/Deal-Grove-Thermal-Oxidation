"""Unit adapters (Vol I ch01 tab:suite:units). The public API is um, min and C; cm, s and K appear only here."""
from __future__ import annotations

from .constants import get_mode

UM_PER_CM = 1.0e4


def um_to_cm(x_um):
    return x_um / UM_PER_CM


def cm_to_um(x_cm):
    return x_cm * UM_PER_CM


def min_to_s(t_min):
    return t_min * 60.0


def c_to_k(temp_c, mode="exact"):
    """Kelvin with the named constants mode's offset (exact: 273.15)."""
    return temp_c + get_mode(mode)["C_TO_K"]
