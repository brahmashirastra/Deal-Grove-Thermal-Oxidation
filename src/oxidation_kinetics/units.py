"""Units as types (rigor layer R1, item 2). One pint registry for the package and its provenance checker.

The numerical core stays on plain floats in the public units (um, min, C); this module is the typed boundary:
`typed.py` takes and returns pint Quantities, and the provenance checker converts every printed value to the code's
units through pint instead of hand-written factors. A bare float, a length where a time belongs, or a kelvin read as
a Celsius value fails here instead of running.
This file is kept identical in the oxidation and implant repos (no imports between suite repos).
"""
from __future__ import annotations

import re

import pint

ureg = pint.UnitRegistry(autoconvert_offset_to_baseunit=True)
ureg.define("Angstrom = angstrom")      # registry spelling (tcad-plan constants.csv)
Q_ = ureg.Quantity
DimensionalityError = pint.DimensionalityError

# Printed numbers come as "1.04 x 10^5", "1.04 × 10^5", "28,600", "6.57 x 10^10", "8.617 333 262", "-0.5" or "1.04e5".
_TIMES_TEN = re.compile(r"\s*[x×]\s*10\s*\^?\s*\{?\s*([+\-−]?\d+)\s*\}?")


def parse_printed(text) -> float:
    """The number a printed string shows (thousands commas, digit-group spaces and 'x 10^n' handled)."""
    if isinstance(text, (int, float)) and not isinstance(text, bool):
        return float(text)
    s = str(text).strip().replace("−", "-").replace(" ", " ").replace(" ", " ")
    s = _TIMES_TEN.sub(lambda m: "e" + m.group(1).replace("−", "-"), s)
    s = s.replace(",", "").replace(" ", "")
    return float(s)


def unit(text: str):
    """A pint Unit from a units string; '1', '' and 'dimensionless' mean dimensionless."""
    t = (text or "").strip()
    if t in ("", "1", "dimensionless", "-"):
        return ureg.dimensionless
    return ureg.Unit(t.replace("^", "**"))


def factor(from_units: str, to_units: str) -> float:
    """Multiplicative factor taking a value in from_units to to_units; raises DimensionalityError on a mismatch.
    Offset units (degC) are refused here: temperatures are compared with `to_magnitude`."""
    return float(Q_(1.0, unit(from_units)).to(unit(to_units)).magnitude)


def to_magnitude(value: float, from_units: str, to_units: str) -> float:
    """value in from_units expressed in to_units (handles offset units such as degC to K)."""
    return float(Q_(value, unit(from_units)).to(unit(to_units)).magnitude)


def require(q, units: str, name: str):
    """Magnitude of Quantity q in `units`; a bare number or a wrong dimension raises TypeError / DimensionalityError."""
    if not isinstance(q, Q_):
        raise TypeError(f"{name} must be a pint Quantity with units (e.g. Q_(1000, 'degC')), got {type(q).__name__}")
    return q.to(unit(units)).magnitude
