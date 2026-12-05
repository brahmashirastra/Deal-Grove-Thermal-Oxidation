"""Massoud thin-oxide correction and numerical integration (v1 Section 3, moved in O1; named thin sets and the
1987 time form added in O4).

Thin sets (`thin_set`): `massoud_1985` (default of the recipe engine, D-4: Massoud Table III B, B/A + C2),
`massoud_1985_fit` (Massoud's Arrhenius fits + C2), `icf_massoud` (ICF Table 6-1 B, B/A + Massoud C2, labelled
cross-source; the v1 behaviour of `use_massoud=True`), `none`. Forms (`thin_form`, D-9): `c2` (thickness form,
Massoud Part I eq 9 without C1) and `time_1987` (Massoud-Plummer 1987 eqs 5 and 9, isothermal only).
The legacy keyword `use_massoud` still selects `icf_massoud` / `none` when `thin_set` is not given."""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from . import paramdata
from .constants import C_TO_K
from .errors import RefusalError
from .kinetics import *  # noqa: F401,F403
from .kinetics import A_TO_UM, MASSOUD, MASSOUD_DG_SETS, arrhenius, rate_constants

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
    if orientation not in MASSOUD:
        raise RefusalError(f"the Massoud C2 term is used for (100) and (111) only until (110) is tested (spec O4); "
                           f"got {orientation!r}")
    m = MASSOUD[orientation]
    temp_k = temp_c + C_TO_K
    # Compute the temperature-dependent C2 in um/min from the Arrhenius law.
    c2_A_min = arrhenius(m["C2_0_A_min"], m["Ea_C2"], temp_k)
    c2_um_min = c2_A_min * A_TO_UM
    return c2_um_min * np.exp(-x_um / m["L2_um"])

THIN_SETS = ("massoud_1985", "massoud_1985_fit", "icf_massoud", "none")
THIN_FORMS = ("c2", "time_1987")
CROSS_SOURCE_THIN_SETS = ("icf_massoud",)   # Massoud C2 on ICF B, B/A: labelled cross-source (C-26)


def resolve_thin(thin_set=None, use_massoud=True):
    """The thin set a call uses: `thin_set` if given, else the v1 meaning of `use_massoud`."""
    name = thin_set if thin_set is not None else ("icf_massoud" if use_massoud else "none")
    if name not in THIN_SETS:
        raise ValueError(f"unknown thin set {name!r}; registered: {', '.join(THIN_SETS)}")
    return name


def dry_dg_set_for(thin_set, dg_set="icf"):
    """Pairing rule (ch02): a massoud_1985* thin set supplies the dry B, B/A as well as C2."""
    return thin_set if thin_set in MASSOUD_DG_SETS else dg_set


def time_form_thickness(t_min, temp_c, orientation="100", thin_set="massoud_1985", x_native_um=0.0):
    """Massoud-Plummer 1987 time form (eq 9), X(t) in um, t from the onset of oxidation at X = X_n.

    X = sqrt((A/2)^2 + B t + M1 (1 - e^(-t/tau1)) + M2 (1 - e^(-t/tau2)) + M0) - A/2, Mi = Ki taui,
    M0 = Xn^2 + A Xn; K = K(0) e^(-dE/kT), tau = tau(0) e^(+dE/kT) (massoud1987 p.3418; C-28).
    B, B/A are the chosen Massoud set's (the time form is Massoud's own; `icf_massoud` is refused).
    """
    if thin_set not in MASSOUD_DG_SETS:
        raise RefusalError(f"time_1987 is defined with Massoud's own B, B/A; use thin_set massoud_1985 or "
                           f"massoud_1985_fit, not {thin_set!r}")
    p = paramdata.load("massoud")["time_1987"].get(orientation)
    if p is None or orientation == "110":
        raise RefusalError(f"time_1987 is used for (100) and (111) only until (110) is tested; got {orientation!r}")
    B, _, A = rate_constants(temp_c, "dry", orientation, 1.0, dg_set=thin_set)
    temp_k = temp_c + C_TO_K
    k1 = arrhenius(p["K1_0"], p["EaK1"], temp_k) * A_TO_UM ** 2
    k2 = arrhenius(p["K2_0"], p["EaK2"], temp_k) * A_TO_UM ** 2
    tau1 = arrhenius(p["tau1_0"], -p["Etau1"], temp_k)
    tau2 = arrhenius(p["tau2_0"], -p["Etau2"], temp_k)
    t = np.asarray(t_min, dtype=float)
    rhs = (A / 2.0) ** 2 + B * t + k1 * tau1 * (1 - np.exp(-t / tau1)) + k2 * tau2 * (1 - np.exp(-t / tau2)) \
        + x_native_um ** 2 + A * x_native_um
    return np.sqrt(rhs) - A / 2.0


def time_form_constants(temp_c, orientation="100"):
    """tau1, tau2 (min) and K1, K2 (A^2/min) of the 1987 time form at one temperature."""
    p = paramdata.load("massoud")["time_1987"][orientation]
    temp_k = temp_c + C_TO_K
    return {"tau1": arrhenius(p["tau1_0"], -p["Etau1"], temp_k), "tau2": arrhenius(p["tau2_0"], -p["Etau2"], temp_k),
            "K1": arrhenius(p["K1_0"], p["EaK1"], temp_k), "K2": arrhenius(p["K2_0"], p["EaK2"], temp_k)}


def simulate_isothermal(t_total_min, temp_c, environment, orientation="100",
                        pressure_atm=1.0, x_init_um=0.0, use_massoud=True, n_pts=500,
                        thin_set=None, thin_form="c2", dg_set="icf"):
    """
    Numerically integrate dx/dt = B/(2x+A) + C2 * exp(-x / L2).
    Returns (t array [min], x array [um]).

    Numerical integration is required because adding the Massoud term makes the rate equation
    have no closed-form solution.
    """
    name = resolve_thin(thin_set, use_massoud)
    if not t_total_min > 0:
        raise RefusalError(f"oxidation time must be positive; got {t_total_min} min")
    if not x_init_um >= 0:
        raise RefusalError(f"start oxide thickness must be zero or positive; got {x_init_um} um")
    if thin_form not in THIN_FORMS:
        raise ValueError(f"unknown thin_form {thin_form!r}; choose one of {', '.join(THIN_FORMS)}")
    dry = environment.lower() == "dry"
    # Massoud enhancement only applies to dry oxidation because wet blows through the thin regime too quickly
    # for it to matter.
    thin = name != "none" and dry
    if thin and not np.isclose(np.max(pressure_atm), 1.0):
        raise RefusalError(
            "The Massoud coefficients are 1 atm measurements and no source "
            "here scales them with pressure, while ICF chapter 6 notes the "
            "thin regime has its own nonlinear pressure dependence. Pass "
            "use_massoud=False to run away from 1 atm.")
    if thin and thin_form == "time_1987":
        t_eval = np.linspace(0.0, t_total_min, n_pts)
        return t_eval, time_form_thickness(t_eval, temp_c, orientation, name, x_native_um=x_init_um)
    B, _, A = rate_constants(temp_c, environment, orientation, pressure_atm,
                             dg_set=dry_dg_set_for(name, dg_set) if dry else dg_set)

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
                               t_max_min=2000.0, thin_set=None, thin_form="c2", dg_set="icf"):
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
                                  use_massoud=use_massoud, thin_set=thin_set, thin_form=thin_form,
                                  dg_set=dg_set) - x_target_um
    # brentq requires that f(a) and f(b) have opposite signs.
    # At lo~0 thickness~0 so f(lo) < 0. Grow hi until f(hi) > 0 (target reached),
    # meaning the root is guaranteed to be bracketed between lo and hi.
    lo, hi = 1e-6, t_max_min
    while f(hi) < 0.0:
        hi *= 2.0
        if hi > 1e6:
            raise ValueError("Target thickness unreachable in reasonable time.")
    return brentq(f, lo, hi, xtol=1e-6)
