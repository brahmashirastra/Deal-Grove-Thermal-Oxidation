"""
oed.py

Oxidation-enhanced and oxidation-retarded diffusion. The bridge between
this oxidation model and dopant diffusion.

A growing oxide injects silicon self-interstitials into the substrate.
Dopants that diffuse by pairing with interstitials speed up; dopants that
diffuse by vacancies slow down, because the excess interstitials consume
vacancies by recombination. Phosphorus, boron and arsenic show enhancement,
antimony shows retardation.

Sources
-------
Antoniadis and Moskowitz, "Diffusion of substitutional impurities in silicon
at short oxidation times: an insight into point defect kinetics," J. Appl.
Phys. 53, 6788 (1982). Referred to below as AM82. It supplies every number
this module needs.

  Eq 1, 3   D_A / D*_A = f_I (C_I/C*_I) + (1 - f_I)(C_V/C*_V)
            The dual interstitialcy-vacancy mechanism. ICF prints the same
            relation as eq 7.52 with f_I + f_V = 1.
  Eq 15     C_I/C*_I = 1 + (K_I/C*_I)(dX/dt)^0.5,  oxidation under 60 min.
            The interstitial supersaturation a growing oxide produces, as a
            power law in the growth rate. This is the relation that was
            missing before this paper was read.
  Eq 5a     Its time average over a growth history.
  Eq 14     d(C_V/C*_V)/dt = K C*_I [1 - (C_I/C*_I)(C_V/C*_V)]
            Rate-limited recombination for the vacancy side.
  Eq 17     The time-averaged enhancement, eq 3 integrated.
  Table I   Normalized average diffusivity and interstitial concentration for
            P, B, As and Sb at 5 to 60 minutes. The validation target.
  Table III f_I per element and the recombination lifetime.

Two cautions carried from the paper
-----------------------------------
The interstitial supersaturation and the fractional interstitialcy f_I were
extracted together from the same experiments, so they are used together. In
particular this module does not take f_I from ICF Table 7.4, which prints
1.0 for boron and phosphorus against AM82's 0.30 and 0.38. See F_I_AM82.

The steady-state relation C_I C_V = C*_I C*_V, which ICF prints as eq 7.60
and which makes the vacancy undersaturation the exact inverse of the
interstitial supersaturation, is what this paper argues does not hold at
short times. Section III B shows the vacancy population lags, taking of order
the recombination lifetime to catch up. Eq 14 is the time-dependent form and
reduces to eq 7.60 at long times.

Units: oxide thickness um, time minutes, growth rate um/min, temperature C.
"""

from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp

from .kinetics import rate_constants
from .thin import massoud_delta_rate, simulate_isothermal

# AM82 eq 5a, the interstitial injection coefficient, in (min/um)^0.5. Printed
# at three temperatures only, and no Arrhenius form is given for it, so this
# module refuses any other temperature rather than interpolating between
# three points.
KI_OVER_CI_STAR = {1000.0: 301.1, 1090.0: 56.3, 1100.0: 45.8}

# AM82 Appendix A. Fitting eq A2 to the experimentally derived eq A3 yields
# this exponent, the power of the growth rate that the excess interstitial
# concentration follows.
GROWTH_RATE_EXPONENT = 0.5

# AM82 Table III. Fractional interstitialcy, the share of a dopant's
# diffusion carried by interstitials, each at the temperature it was measured.
#
# These disagree with ICF Table 7.4, which prints 1.0 for both boron and
# phosphorus, 0.4 for arsenic and 0.02 for antimony. Arsenic and antimony
# broadly agree; boron and phosphorus differ widely. ICF is
# the later assessment and modern work does treat boron and phosphorus as
# almost purely interstitial. But AM82's f_I and its K_I/C*_I were fitted
# together to one set of experiments, so mixing one source's f_I with the
# other's supersaturation would be unsound. This module stays inside AM82.
F_I_AM82 = {
    "phosphorus": 0.38,     # 1000 C
    "boron": 0.30,          # 1000 C
    "arsenic": 0.35,        # 1090 C
    "antimony": 0.015,      # 1100 C
}

# AM82 Table III. Vacancy recombination lifetime tau_V = 1/(K C*_I), seconds,
# converted to minutes at use. Sets how fast the vacancy population responds
# to an interstitial excess.
TAU_V_S = {1000.0: 9.0e3, 1090.0: 3.0e3, 1100.0: 2.0e3}

# AM82 Table I, the validation target: time-averaged normalized diffusivity
# and interstitial concentration against oxidation time in minutes.
TABLE_I = {
    ("phosphorus", 1000.0): [(5, 6.38, 15.23), (10, 6.69, 14.22),
                             (20, 5.19, 12.78), (30, 4.43, 11.77),
                             (60, 3.53, 10.06)],
    ("boron", 1000.0): [(5, 5.24, 15.23), (10, 5.00, 14.22),
                        (20, 4.24, 13.44), (30, 3.75, 11.77),
                        (60, 3.14, 10.06)],
    ("arsenic", 1090.0): [(5, 1.88, 4.78), (10, 2.05, 4.56),
                          (20, 1.76, 4.03), (30, 1.63, 3.76),
                          (60, 1.46, 3.16)],
    ("antimony", 1100.0): [(5, 1.11, 4.62), (10, 0.92, 4.07),
                           (20, 0.66, 3.69), (30, 0.52, 3.48),
                           (60, 0.38, 3.01)],
}


def _check_temp(temp_c):
    if float(temp_c) not in KI_OVER_CI_STAR:
        raise ValueError(
            f"AM82 prints K_I/C*_I at {sorted(KI_OVER_CI_STAR)} C only, and "
            f"gives no temperature dependence for it, so {temp_c} C would be "
            f"an interpolation between three points. Refused.")
    return float(temp_c)


def interstitial_supersaturation(growth_rate_um_min, temp_c):
    """
    C_I/C*_I from the instantaneous oxide growth rate. AM82 eq 15.

        C_I/C*_I = 1 + (K_I/C*_I) (dX/dt)^0.5

    A bare surface with no oxidation gives 1, equilibrium. The square root
    means the supersaturation falls only slowly as growth slows, which is why
    oxidation enhancement persists well past the fast initial growth.
    """
    t = _check_temp(temp_c)
    r = np.maximum(np.asarray(growth_rate_um_min, dtype=float), 0.0)
    return 1.0 + KI_OVER_CI_STAR[t] * r ** GROWTH_RATE_EXPONENT


def growth_history(t_end_min, temp_c, use_massoud=True, n_pts=2000):
    """
    Oxide thickness and growth rate against time for a dry oxidation from a
    bare surface, using this project's own growth model.

    The Massoud thin-oxide term matters here more than anywhere else. AM82
    computed its supersaturations from measured growth curves for oxidations
    under 60 minutes, precisely the regime where Deal-Grove alone
    underpredicts the rate. Since eq 15 takes the square root of that rate,
    the error carries through. Self-test 2 measures what the correction buys.

    Returns (t, x, dx/dt) with time in minutes.
    """
    t = _check_temp(temp_c)
    tt, xx = simulate_isothermal(t_end_min, t, "dry", orientation="100",
                                 use_massoud=use_massoud, n_pts=n_pts)
    B, _, A = rate_constants(t, "dry")
    rate = B / (2.0 * xx + A)
    if use_massoud:
        rate = rate + massoud_delta_rate(xx, t, "100")
    return tt, xx, rate


def average_supersaturation(t_end_min, temp_c, use_massoud=True):
    """
    Time-averaged interstitial supersaturation over an oxidation. AM82 eq 5a.

        <C_I>/C*_I = 1 + (K_I/C*_I) (1/t) integral_0^t (dX/dt')^0.5 dt'

    This is the quantity AM82 Table I tabulates, so it is what the model has
    to reproduce.
    """
    tt, _, rate = growth_history(t_end_min, temp_c, use_massoud)
    t = _check_temp(temp_c)
    integ = np.trapezoid(rate ** GROWTH_RATE_EXPONENT, tt)
    return 1.0 + KI_OVER_CI_STAR[t] * integ / t_end_min


def vacancy_response(t_end_min, temp_c, use_massoud=True, n_pts=2000):
    """
    C_V/C*_V against time, AM82 eq 14, by integration.

        d(C_V/C*_V)/dt = (1/tau_V) [1 - (C_I/C*_I)(C_V/C*_V)]

    An interstitial excess drives the vacancy population down, but not
    instantly: tau_V sets the lag. The steady state of this equation is
    C_V/C*_V = 1/(C_I/C*_I), which is ICF eq 7.60, so the two agree once the
    transient has passed and differ while it has not.

    Returns (t, C_V/C*_V), starting from equilibrium.
    """
    t = _check_temp(temp_c)
    tau_min = TAU_V_S[t] / 60.0
    tt, _, rate = growth_history(t_end_min, temp_c, use_massoud, n_pts)
    s_of_t = np.interp
    s_arr = interstitial_supersaturation(rate, t)

    def rhs(tv, y):
        s = float(s_of_t(tv, tt, s_arr))
        return [(1.0 - s * y[0]) / tau_min]

    sol = solve_ivp(rhs, (0.0, t_end_min), [1.0], t_eval=tt,
                    method="RK45", rtol=1e-8, atol=1e-12)
    if not sol.success:
        raise RuntimeError(f"vacancy ODE failed: {sol.message}")
    return tt, sol.y[0]


def average_enhancement(species, t_end_min, temp_c, use_massoud=True,
                        f_i=None):
    """
    Time-averaged diffusivity enhancement <D_A>/D*_A. AM82 eq 17.

        <D_A>/D*_A = f_I <C_I/C*_I> + (1 - f_I) <C_V/C*_V>

    Above 1 means oxidation-enhanced diffusion, below 1 means retarded. The
    sign is set by f_I: a mostly interstitial diffuser is swept up by the
    injection, a mostly vacancy diffuser is starved by it. Antimony, at
    f_I = 0.015, is the retarded case.

    f_i defaults to the AM82 Table III value for the species.
    """
    sp = species.lower()
    fi = F_I_AM82[sp] if f_i is None else float(f_i)
    tt, cv = vacancy_response(t_end_min, temp_c, use_massoud)
    _, _, rate = growth_history(t_end_min, temp_c, use_massoud)
    ci = interstitial_supersaturation(rate, temp_c)
    avg_ci = float(np.trapezoid(ci, tt) / t_end_min)
    avg_cv = float(np.trapezoid(cv, tt) / t_end_min)
    return fi * avg_ci + (1.0 - fi) * avg_cv


# Self-tests against AM82's own tables.
