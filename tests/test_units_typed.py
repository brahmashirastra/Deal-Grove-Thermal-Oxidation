"""Rigor layer R1, item 2: units as types. Mixed or missing units fail; equivalent units agree."""
import numpy as np
import pytest

from oxidation_kinetics import kinetics
from oxidation_kinetics.typed import parameter_set, rate_constants, silicon_consumed, thickness, time_for_thickness
from oxidation_kinetics.units import Q_, DimensionalityError


def test_kelvin_and_celsius_agree():
    a = thickness(Q_(60, "min"), Q_(1000, "degC"), "dry")
    b = thickness(Q_(1, "h"), Q_(1273.15, "K"), "dry")
    assert a.to("um").magnitude == pytest.approx(b.to("um").magnitude, rel=1e-12)


def test_typed_matches_float_core():
    B, BA, A = kinetics.rate_constants(1000.0, "wet", "100")
    x = kinetics.dg_thickness_analytic(30.0, B, A)
    assert thickness(Q_(30, "min"), Q_(1000, "degC"), "wet").m_as("um") == pytest.approx(x, rel=1e-14)


def test_bare_float_is_refused():
    with pytest.raises(TypeError):
        thickness(60.0, Q_(1000, "degC"), "dry")
    with pytest.raises(TypeError):
        rate_constants(1000.0, "dry")


@pytest.mark.parametrize("bad", [Q_(60, "um"), Q_(1, "eV"), Q_(3, "cm")])
def test_wrong_dimension_is_refused(bad):
    with pytest.raises(DimensionalityError):
        thickness(bad, Q_(1000, "degC"), "dry")


def test_temperature_given_as_a_time_is_refused():
    with pytest.raises(DimensionalityError):
        thickness(Q_(60, "min"), Q_(1000, "s"), "dry")


def test_round_trip_in_other_units():
    x = thickness(Q_(2, "h"), Q_(1100, "degC"), "dry", initial_oxide=Q_(2, "nm"))
    t = time_for_thickness(x.to("angstrom"), Q_(1100, "degC"), "dry", initial_oxide=Q_(20, "angstrom"))
    assert t.m_as("min") == pytest.approx(120.0, rel=1e-10)


def test_pressure_units_convert():
    a = rate_constants(Q_(1000, "degC"), "wet", pressure=Q_(2, "atm"))[0]
    b = rate_constants(Q_(1000, "degC"), "wet", pressure=Q_(202650, "Pa"))[0]
    assert a.m_as("um**2/min") == pytest.approx(b.m_as("um**2/min"), rel=1e-12)


def test_parameter_set_units():
    p = parameter_set("dry", "pdg2000")      # printed per hour; the loader hands per minute
    assert p["B0"].m_as("um**2/h") == pytest.approx(772.0, rel=1e-12)
    assert np.isclose(silicon_consumed(Q_(100, "nm"))[0].m_as("nm") + silicon_consumed(Q_(100, "nm"))[1].m_as("nm"),
                      100.0)
