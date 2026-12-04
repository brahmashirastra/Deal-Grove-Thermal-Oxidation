"""Unit-typed entry points (rigor layer R1, item 2). Same physics as kinetics.py, but every argument and result is a
pint Quantity: Q_(1000, "degC") and Q_(1273.15, "K") give the same answer, a bare float raises TypeError, and a
length where a time belongs raises DimensionalityError instead of running.

    >>> from oxidation_kinetics.typed import thickness
    >>> from oxidation_kinetics.units import Q_
    >>> thickness(Q_(1, "h"), Q_(1000, "degC"), "dry").to("nm")
"""
from __future__ import annotations

from . import kinetics, paramdata
from .units import Q_, require

_DG_UNITS = {"B0": "um**2/min", "EaB": "eV", "BA0": "um/min", "EaBA": "eV"}


def rate_constants(temperature, environment: str, orientation: str = "100", pressure=Q_(1.0, "atm"),
                   dg_set: str = "icf"):
    """(B, B/A, A) as Quantities in um^2/min, um/min and um."""
    B, BA, A = kinetics.rate_constants(require(temperature, "degC", "temperature"), environment, orientation,
                                       require(pressure, "atm", "pressure"), dg_set)
    return Q_(B, "um**2/min"), Q_(BA, "um/min"), Q_(A, "um")


def thickness(time, temperature, environment: str, orientation: str = "100", pressure=Q_(1.0, "atm"),
              dg_set: str = "icf", initial_oxide=Q_(0.0, "um")):
    """Closed-form Deal-Grove oxide thickness after `time` at constant `temperature`."""
    B, _, A = rate_constants(temperature, environment, orientation, pressure, dg_set)
    x = kinetics.dg_thickness_analytic(require(time, "min", "time"), B.magnitude, A.magnitude,
                                       x_init_um=require(initial_oxide, "um", "initial_oxide"))
    return Q_(x, "um")


def time_for_thickness(target, temperature, environment: str, orientation: str = "100", pressure=Q_(1.0, "atm"),
                       dg_set: str = "icf", initial_oxide=Q_(0.0, "um")):
    """Time to grow from initial_oxide to target (closed-form inverse)."""
    B, _, A = rate_constants(temperature, environment, orientation, pressure, dg_set)
    t = kinetics.dg_time_for_thickness(require(target, "um", "target"), B.magnitude, A.magnitude,
                                       x_init_um=require(initial_oxide, "um", "initial_oxide"))
    return Q_(t, "min")


def silicon_consumed(oxide):
    """(silicon consumed, oxide above the original surface) for `oxide`. Uses kinetics.SI_CONSUMED_FRACTION, a
    disputed value (see the provenance records)."""
    below, above = kinetics.silicon_consumed_um(require(oxide, "um", "oxide"))
    return Q_(below, "um"), Q_(above, "um")


def parameter_set(environment: str, name: str) -> dict:
    """One Deal-Grove set as Quantities (per-hour sources already converted to per minute by the loader)."""
    s = paramdata.dg_set(environment, name)
    return {k: Q_(s[k], u) for k, u in _DG_UNITS.items()}
