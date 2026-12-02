"""Massoud thin-oxide correction and numerical integration (v1 Section 3, moved unchanged in O1)."""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from .constants import C_TO_K
from .kinetics import *  # noqa: F401,F403
from .kinetics import A_TO_UM, MASSOUD, arrhenius, rate_constants

#----------------------------------------------------------------------------
# Section 3 - Massoud Thin-Oxide Correction and Numerical Integration
#----------------------------------------------------------------------------

def massoud_delta_rate(x_um, temp_c, orientation="100"):
    """
    Growth-rate enhancement (um/min) beyond Deal-Grove for the dry O2 thin regime.

    Real thin dry oxides grow faster than Deal-Grove predicts. Massoud et al. (1985) measured
    the excess growth rate and fit it to a decaying exponential. From Massoud's Eq. [12]:
        dX/dt_excess = C2*exp(-X/L2),   C2 = C2_0*exp(-Ea_C2/kT).
    The exp(-X/L2) means the enhancement is largest at the bare Si surface and fades
    over a length L2 ~ 69 angstrom for (100) Si and ~78 angstrom for (111) Si.
    """
    m = MASSOUD[orientation]
    temp_k = temp_c + C_TO_K
    # Compute the temperature-dependent C2 in um/min from the Arrhenius law.
    c2_A_min = arrhenius(m["C2_0_A_min"], m["Ea_C2"], temp_k)
    c2_um_min = c2_A_min * A_TO_UM
    return c2_um_min * np.exp(-x_um / m["L2_um"])

def simulate_isothermal(t_total_min, temp_c, environment, orientation="100",
                        pressure_atm=1.0, x_init_um=0.0, use_massoud=True, n_pts=500):
    """
    Numerically integrate dx/dt = B/(2x+A) + C2 * exp(-x / L2).
    Returns (t array [min], x array [um]).

    Numerical integration is required because adding the Massoud term makes the rate equation
    have no closed-form solution.
    """
    B, _, A = rate_constants(temp_c, environment, orientation, pressure_atm)
    # Massoud enhancement only applies to dry oxidation because wet blows through the thin regime too quickly
    # for it to matter.
    thin = use_massoud and environment.lower() == "dry"
    if thin and not np.isclose(np.max(pressure_atm), 1.0):
        raise ValueError(
            "The Massoud coefficients are 1 atm measurements and no source "
            "here scales them with pressure, while ICF chapter 6 notes the "
            "thin regime has its own nonlinear pressure dependence. Pass "
            "use_massoud=False to run away from 1 atm.")

    # rhs represents the right-hand side of the ODE. The ODE solver will call this function repeatedly
    # to compute the growth rate at each time step. _t is the current time, required by the ODE solver
    # but not used in the calculation because rate depends only on current oxide thickness (stored in y[0]).
    def rhs(_t, y):
        x = y[0]
        rate = B / (2.0 * x + A)
        if thin:
            rate += massoud_delta_rate(x, temp_c, orientation)
        return [rate]

    t_eval = np.linspace(0.0, t_total_min, n_pts)
    sol = solve_ivp(rhs, (0.0, t_total_min), [x_init_um], t_eval=t_eval,
                    method="RK45",                              # Adaptive Runge-Kutta method of order 4(5)
                    rtol=1e-8, atol=1e-12,                      # Tight tolerances for high accuracy
                    max_step=max(t_total_min / 200.0, 1e-3))    # Limit step size to avoid overshooting in thin regime
    if not sol.success:
        raise RuntimeError(f"ODE solver failed: {sol.message}")
    return sol.t, sol.y[0]

def final_thickness(t_total_min, temp_c, environment, **kw):
    """
    Final thickness in um. Convenience wrapper for solvers/tests.

    When only the endpoint is required, n_pts=2 is the fastest way to get it.
    The ODE solver will take a single step from t=0 to t=t_total_min.
    **kw forwards any extra arguments (orientation, pressure_atm, use_massoud...) straight through.
    """
    _, x = simulate_isothermal(t_total_min, temp_c, environment, n_pts=2, **kw)
    return x[-1]

def time_for_thickness_numeric(x_target_um, temp_c, environment, orientation="100",
                               pressure_atm=1.0, x_init_um=0.0, use_massoud=True,
                               t_max_min=2000.0):
    """
    Inverse solver with Massoud enhancement. Returns the time in minutes to reach x_target_um.

    With the Massoud enhancement, the growth rate is no longer analytically invertible,
    so a numerical root find (Brent's method) gives the time at which
    the oxide thickness reaches the target value. The function final_thickness(t, ...)
    computes the oxide thickness at a given time, so the root sought is
    f(t) = final_thickness(t) - x_target_um = 0.
    """
    # Match the guard dg_time_for_thickness gives, so both inverse solvers
    # fail the same way instead of one raising a bracketing error from brentq.
    if x_target_um < x_init_um:
        raise ValueError("x_target cannot be below initial oxide thickness.")
    # f(t) < 0 means the oxide is thinner than the target; f(t) > 0 means the target has been exceeded.
    f = lambda t: final_thickness(t, temp_c, environment, orientation=orientation,
                                  pressure_atm=pressure_atm, x_init_um=x_init_um,
                                  use_massoud=use_massoud) - x_target_um
    # brentq requires that f(a) and f(b) have opposite signs.
    # At lo~0 thickness~0 so f(lo) < 0. Grow hi until f(hi) > 0 (target reached),
    # meaning the root is guaranteed to be bracketed between lo and hi.
    lo, hi = 1e-6, t_max_min
    while f(hi) < 0.0:
        hi *= 2.0
        if hi > 1e6:
            raise ValueError("Target thickness unreachable in reasonable time.")
    return brentq(f, lo, hi, xtol=1e-6)
