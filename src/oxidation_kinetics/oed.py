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

from . import paramdata
from .errors import RefusalError
from .kinetics import rate_constants
from .thin import dry_dg_set_for, massoud_delta_rate, resolve_thin, simulate_isothermal

_AM82 = paramdata.load("oed")["am82"]
_ICF = paramdata.load("oed")["icf"]

# AM82 eq 5a, the interstitial injection coefficient, in (min/um)^0.5. Printed
# at three temperatures only, and no Arrhenius form is given for it, so this
# module refuses any other temperature rather than interpolating between
# three points. Values in data/oed.yaml.
KI_OVER_CI_STAR = dict(_AM82["KI_over_CI_star"]["values"])

# AM82 Appendix A. Fitting eq A2 to the experimentally derived eq A3 yields
# this exponent, the power of the growth rate that the excess interstitial
# concentration follows.
GROWTH_RATE_EXPONENT = _AM82["growth_rate_exponent"]["value"]

# AM82 Table III. Fractional interstitialcy, the share of a dopant's
# diffusion carried by interstitials, each at the temperature it was measured.
#
# These disagree with ICF Table 7.4, which prints 1.0 for both boron and
# phosphorus, 0.4 for arsenic and 0.02 for antimony. AM82's f_I and its
# K_I/C*_I were fitted together to one set of experiments, so mixing one
# source's f_I with the other's supersaturation would be unsound. The ICF
# values are registered as the named set `icf` for comparison (C-20) and are
# refused in any enhancement calculation, which needs AM82's K_I/C*_I.
F_I_AM82 = dict(_AM82["f_I"]["values"])
F_I_ICF = dict(_ICF["f_I"]["values"])
F_I_SETS = {"am82": F_I_AM82, "icf": F_I_ICF}
SPECIES_TEMP_C = dict(_AM82["species_temp_c"])

# AM82 Table III. Vacancy recombination lifetime tau_V = 1/(K C*_I), seconds,
# converted to minutes at use (second-hand, see data/oed.yaml).
TAU_V_S = dict(_AM82["tau_V_s"]["values"])

# AM82 Table I, the validation target: time-averaged normalized diffusivity
# and interstitial concentration against oxidation time in minutes.
# Checked against the page image (antoniadis1982 PDF p.4, 2026-12-04): the third
# boron row is 15 min and the arsenic 60-min supersaturation is 3.36.
TABLE_I = {
    ("phosphorus", 1000.0): [(5, 6.38, 15.23), (10, 6.69, 14.22),
                             (20, 5.19, 12.78), (30, 4.43, 11.77),
                             (60, 3.53, 10.06)],
    ("boron", 1000.0): [(5, 5.24, 15.23), (10, 5.00, 14.22),
                        (15, 4.24, 13.44), (30, 3.75, 11.77),
                        (60, 3.14, 10.06)],
    ("arsenic", 1090.0): [(5, 1.88, 4.78), (10, 2.05, 4.56),
                          (20, 1.76, 4.03), (30, 1.63, 3.76),
                          (60, 1.46, 3.36)],
    ("antimony", 1100.0): [(5, 1.11, 4.62), (10, 0.92, 4.07),
                           (20, 0.66, 3.69), (30, 0.52, 3.48),
                           (60, 0.38, 3.01)],
}


def _check_temp(temp_c):
    if float(temp_c) not in KI_OVER_CI_STAR:
        raise RefusalError(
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


def growth_history(t_end_min, temp_c, use_massoud=True, n_pts=2000, thin_set=None):
    """
    Oxide thickness and growth rate against time for a dry oxidation from a
    bare surface, using this project's own growth model.

    The Massoud thin-oxide term matters here more than anywhere else. AM82
    computed its supersaturations from measured growth curves for oxidations
    under 60 minutes, precisely the regime where Deal-Grove alone
    underpredicts the rate. Since eq 15 takes the square root of that rate,
    the error carries through. Self-test 2 measures what the correction buys.

    `thin_set` selects the thin-regime set (O4); without it the v1 meaning of
    `use_massoud` applies (True -> icf_massoud, False -> none). A massoud_1985*
    set also supplies B and B/A (pairing rule) and refuses above 1000 C.

    Returns (t, x, dx/dt) with time in minutes.
    """
    t = _check_temp(temp_c)
    name = resolve_thin(thin_set, use_massoud)
    tt, xx = simulate_isothermal(t_end_min, t, "dry", orientation="100",
                                 n_pts=n_pts, thin_set=name)
    B, _, A = rate_constants(t, "dry", dg_set=dry_dg_set_for(name))
    rate = B / (2.0 * xx + A)
    if name != "none":
        rate = rate + massoud_delta_rate(xx, t, "100")
    return tt, xx, rate


def average_supersaturation(t_end_min, temp_c, use_massoud=True, thin_set=None):
    """
    Time-averaged interstitial supersaturation over an oxidation. AM82 eq 5a.

        <C_I>/C*_I = 1 + (K_I/C*_I) (1/t) integral_0^t (dX/dt')^0.5 dt'

    This is the quantity AM82 Table I tabulates, so it is what the model has
    to reproduce.
    """
    tt, _, rate = growth_history(t_end_min, temp_c, use_massoud, thin_set=thin_set)
    t = _check_temp(temp_c)
    integ = np.trapezoid(rate ** GROWTH_RATE_EXPONENT, tt)
    return 1.0 + KI_OVER_CI_STAR[t] * integ / t_end_min


def vacancy_response(t_end_min, temp_c, use_massoud=True, n_pts=2000, thin_set=None):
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
    tt, _, rate = growth_history(t_end_min, temp_c, use_massoud, n_pts, thin_set=thin_set)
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


def f_i_value(species, f_i_set="am82"):
    """f_I of one species from a named set. Only `am82` can be used in an
    enhancement: `icf` has no matching supersaturation set (C-20)."""
    if f_i_set not in F_I_SETS:
        raise ValueError(f"unknown f_I set {f_i_set!r}; registered: {', '.join(F_I_SETS)}")
    sp = species.lower()
    if sp not in F_I_SETS[f_i_set]:
        raise ValueError(f"no f_I for {species!r} in set {f_i_set!r}; registered: {', '.join(F_I_SETS[f_i_set])}")
    return F_I_SETS[f_i_set][sp]


def average_enhancement(species, t_end_min, temp_c, use_massoud=True,
                        f_i=None, thin_set=None, f_i_set="am82"):
    """
    Time-averaged diffusivity enhancement <D_A>/D*_A. AM82 eq 17.

        <D_A>/D*_A = f_I <C_I/C*_I> + (1 - f_I) <C_V/C*_V>

    Above 1 means oxidation-enhanced diffusion, below 1 means retarded. The
    sign is set by f_I: a mostly interstitial diffuser is swept up by the
    injection, a mostly vacancy diffuser is starved by it. Antimony, at
    f_I = 0.015, is the retarded case.

    f_I comes from the named set `f_i_set` (default `am82`, Table III). The
    species must be run at the temperature AM82 measured it at (Table III).
    `f_i` (v1) overrides the value explicitly.
    """
    sp = species.lower()
    if f_i_set != "am82":
        raise RefusalError(f"f_I set {f_i_set!r} cannot be combined with AM82's K_I/C*_I in one run (C-20); "
                           f"only 'am82' has a matching supersaturation set")
    fi = f_i_value(sp, f_i_set) if f_i is None else float(f_i)
    t = _check_temp(temp_c)
    if SPECIES_TEMP_C.get(sp, t) != t:
        raise RefusalError(f"AM82 Table III gives f_I for {species} at {SPECIES_TEMP_C[sp]:g} C only; got {temp_c} C")
    tt, cv = vacancy_response(t_end_min, temp_c, use_massoud, thin_set=thin_set)
    _, _, rate = growth_history(t_end_min, temp_c, use_massoud, thin_set=thin_set)
    ci = interstitial_supersaturation(rate, temp_c)
    avg_ci = float(np.trapezoid(ci, tt) / t_end_min)
    avg_cv = float(np.trapezoid(cv, tt) / t_end_min)
    return fi * avg_ci + (1.0 - fi) * avg_cv


def table_i_supersaturation_errors(thin_set="icf_massoud"):
    """Relative error of `average_supersaturation` against every AM82 Table I
    supersaturation entry, {(species, T): [(t_min, model, printed, rel_err)]}.
    Temperatures a thin set refuses (massoud_1985* above 1000 C) are left out.
    A reporting helper: the rerun under massoud_1985 is reported, not asserted (O6, C-40)."""
    out = {}
    for (sp, T), rows in TABLE_I.items():
        try:
            vals = [(t, average_supersaturation(t, T, thin_set=thin_set)) for t, _, _ in rows]
        except RefusalError:
            continue
        out[(sp, T)] = [(t, m, c, m / c - 1.0) for (t, m), (_, _, c) in zip(vals, rows)]
    return out


# Self-tests against AM82's own tables.
