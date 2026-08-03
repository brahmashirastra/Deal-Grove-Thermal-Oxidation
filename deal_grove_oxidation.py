"""
deal_grove_oxidation.py
=======================
Thermal oxidation of silicon: an extended Deal-Grove process model.

Scope
-----
This module models oxide growth: how thick a film gets, how fast, under what
conditions, and with what variability. Its companion oed.py takes the growth
rate from here and turns it into a dopant diffusivity, which is the effect
the growing oxide has on the silicon underneath.

Outside the model boundary, for now: interface and oxide charge (ICF section 6.9), interface
characterization (6.10), and oxide flow and stress in two dimensions (6.8).
None is a growth model. PROVENANCE.md separates these from what is left out
for want of a source.

Physics
-------
* Deal-Grove linear-parabolic kinetics, ICF eqs 6.9 to 6.11, originally
  B. E. Deal and A. S. Grove, J. Appl. Phys. 36, 3770 (1965).
* Arrhenius rate constants from Plummer and Griffin, "Integrated Circuit
  Fabrication: Science and Technology" (ICF), Table 6-1 on Table 6-1, for
  (111) Si at 1 atm.
* Crystal orientation, ICF eq 6.20: (B/A)_111 = 1.4 (B/A)_110 = 1.68
  (B/A)_100. Only the linear constant carries it, because orientation sets
  the density of Si bonds available at the reacting interface; B is
  diffusion through existing oxide and does not care.
* Pressure, ICF eqs 6.18 and 6.19. Wet: B and B/A both linear in P by
  Henry's law. Dry: B linear, B/A as P^n with n about 0.7 to 0.8. Lie,
  Razouk and Deal (1982) measured about 0.7; 0.75 is used here.
* Why wet exceeds dry: the oxidant solubility C* in SiO2 at 1000 C is about
  3e19 cm^-3 for H2O against 5e16 for O2 (ICF chapter 6), a factor of several
  hundred. B scales with C*, and the wet activation energy is lower too.
* Thin-oxide growth-rate enhancement in dry O2, from Massoud, Plummer and
  Irene, J. Electrochem. Soc. 132, 2685 (1985), Table I. The paper's full
  form (eq 9) has two decaying exponentials; it reports that dropping the
  initial-phase C1 term costs under 5 percent in the fit, so only
  the dominant C2 term is kept (their eq 12):
      dx/dt = B/(2x + A) + C2*exp(-x/L2),   C2 = C2_0 * exp(-Ea_C2 / kT)
  ICF prints the same model independently as eqs 6.15 and 6.16 with its own
  coefficients, which agree with Massoud's to about 1 percent.
* Substrate consumption: oxidation eats silicon, and the 2.2 times volume
  expansion of ICF chapter 6 puts 44 percent of the final film below the
  original surface and 56 percent above.
* Non-isothermal furnace recipes: piecewise-linear T(t) segments, each with
  its own ambient ('inert' | 'dry' | 'wet'). Growth is integrated through the
  whole profile with scipy.integrate.solve_ivp.
* Thermal-budget link to diffusion: boron intrinsic diffusivity
  D = D0*exp(-Ea/kT) with D0 = 1.0 cm^2/s and Ea = 3.5 eV from ICF Table 7.2, integrated over the entire recipe to report Dt and sqrt(Dt).
  These are the same constants the ion implantation project uses, which they
  must be before the two can be coupled. The concentration-dependent (p/ni)
  enhancement of eq 7.44 is not applied, so this is an intrinsic lower bound
  on dopant motion. Oxidation-enhanced diffusion is modelled, in oed.py.

Statistics
----------
* Monte Carlo propagation of tool variation: furnace temperature, soak time,
  ambient pressure, native oxide, ramp duration, and a systematic temperature
  bias. recipe_monte_carlo runs the whole recipe by tabulating the pre-soak
  oxide against soak temperature and keeping the wet soak closed-form;
  monte_carlo runs the isothermal soak alone and is kept for comparison.
* Process capability Cp and Cpk against a thickness spec, plus estimated
  out-of-spec ppm. Cpk separates from Cp only when a bias is set, since
  otherwise the process is centred by construction.
* One-at-a-time sensitivity (tornado chart) in angstroms per 1-sigma
  perturbation. Its root-sum-square is required to match the Monte Carlo
  sigma, which is what makes it a variance budget rather than a ranking.

Known limits, each with its cause in PROVENANCE.md
--------------------------------------------------
* Wet oxidation below about 900 C extrapolates past a break in Table 6-1
  that ICF notes and then ignores.
* The thin-oxide term is fixed at 1 atmosphere and refuses other pressures,
  since its coefficients are 1 atm measurements.
* No substrate doping effect. ICF eq 6.21 prints it, but the vacancy energy
  levels it needs appear only as an unlabelled schematic in figure 3.11.
* No chlorine chemistry, LOCOS geometry, or deposited oxides.

Units
-----
Thickness in micrometers (1 A = 1e-4 um), time in minutes, temperature in
Celsius at interfaces / Kelvin internally, energies in eV.
"""

from __future__ import annotations

import os
from dataclasses import dataclass
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.stats import norm
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

from pathlib import Path
HERE = Path(__file__).parent

#----------------------------------------------------------------------------
# Section 1 - Constants and Rate-Constant Model
#----------------------------------------------------------------------------

K_B = 8.617333e-5           # Boltzmann constant in eV/K
C_TO_K = 273.15             # Celsius to Kelvin
A_TO_UM = 1.0e-4            # Angstrom to micrometer

# Arrhenius parameters for (111) Si at 1 atm.
# Source: Plummer and Griffin, Integrated Circuit Fabrication, Table 6-1
#, transcribed. The table prints, verbatim:
#     Dry O2 : B/A = 1.04e5 exp(-2.0 eV / kT),  B = 12.87 exp(-1.23 eV / kT)
#     H2O    : B/A = 2.95e6 exp(-2.05 eV / kT), B = 7.0 exp(-0.78 eV / kT)
# with the caption "Deal-Grove (111) oxidation kinetics at 1 atmosphere.
# For (100) silicon, the B/A values should be divided by 1.68."
# B is in um^2/min; B/A is in um/min; activation energy is in eV.
ARRHENIUS = {
    "dry": {"B0": 12.87, "EaB": 1.23, "BA0": 1.04e5, "EaBA": 2.00},
    "wet": {"B0": 7.00,  "EaB": 0.78, "BA0": 2.95e6, "EaBA": 2.05}
}

# Table 6-1 carries a limitation that this model inherits: for wet
# oxidation below about 900 C the linear constant is roughly twice, and the
# parabolic constant roughly half, what the table gives, reaching a factor of
# two by 750 C. The book ignores the break for simplicity and notes that
# modern simulators do not. Growth below this temperature in a wet ambient is
# therefore extrapolation, and simulate_recipe warns once when a recipe
# crosses it.
WET_TABLE_VALID_MIN_C = 900.0

# Why wet >> dry: the oxidant's equilibrium solubility C* in SiO2 at 1000 C
# is ~3e19 cm^-3 for H2O vs ~5.2e16 cm^-3 for O2 (Deal & Grove 1965);
# this is a ~600x ratio. B scales with C*, and the wet Ea is lower as well.

# Orientation dependence of the linear rate constant, ICF eq 6.20:
#     (B/A)_111 = 1.4 (B/A)_110 = 1.68 (B/A)_100
# so the factors below are B/A relative to (111). Only B/A carries the
# orientation, because it is the interface reaction that sees the available
# bond density; B is diffusion through existing oxide and does not.
ORIENTATION_FACTOR = {"111": 1.0, "110": 1.0 / 1.4, "100": 1.0 / 1.68}

# Pressure dependence, ICF eqs 6.18 and 6.19:
#     H2O : B/A = (B/A)_1atm * P,      B = B_1atm * P
#     O2  : B/A = (B/A)_1atm * P^n,    B = B_1atm * P,   n = 0.7 to 0.8
# Both are Henry's law on the oxidant solubility, with the dry linear term
# empirically sublinear. Lie, Razouk and Deal (1982) measured about 0.7.
DRY_PRESSURE_EXPONENT = 0.75

# Si consumed per unit oxide grown: N(SiO2)/N(Si) = 2.2e22/5.0e22 = 0.44.
# ICF chapter 6 states the same thing as a 2.2 times volume expansion of the
# oxide over the silicon it consumes, and figure 6.4 draws it: 44 percent of
# the final oxide lies below the original silicon surface and 56 percent
# above. Consumed by silicon_consumed_um and reported per recipe.
SI_CONSUMED_FRACTION = 0.44


def silicon_consumed_um(x_oxide_um):
    """
    Silicon eaten to grow a given oxide, um, and where the original surface
    ends up.

    Oxidation consumes the substrate, so a grown oxide is not a coating: the
    interface moves down by 0.44 of the final thickness while the outer
    surface rises by 0.56. That matters for step height, for how much of a
    doped layer is swallowed, and for where a junction sits afterwards.

    Returns (silicon consumed, oxide above the original surface).
    """
    x = np.asarray(x_oxide_um, dtype=float)
    return x * SI_CONSUMED_FRACTION, x * (1.0 - SI_CONSUMED_FRACTION)

# Thin-oxide (Massoud) enhancement, dry O2 only.
# Source: Massoud, Plummer & Irene, J. Electrochem. Soc. 132, 2685 (1985),
# Table I (lightly doped Si, dry O2); coefficients transcribed directly from
# the paper. The full model (Eq. [9]) has two decaying-exponential terms;
# the paper reports that dropping the C1 (initial-phase) term costs <5%
# in the fit, so only the dominant C2 term is kept, as in Eq. [12]:
#     dX/dt = B/(2X + A) + C2 * exp(-X / L2),   C2 = C2_0 * exp(-Ea_C2 / kT)
# C2_0 is in angstrom/min; L2 is in um (69, 78 angstrom for (100), (111) Si).
# Values are orientation-specific, so the dict is keyed by orientation.
#
# Independently corroborated. ICF prints the same model as eqs 6.15 and 6.16
# with its own coefficients: C0 = 6.5e6 um/min, Ea = 2.37 eV,
# L = 7 nm. Converting the (100) values below, 6.57e10 A/min is 6.57e6
# um/min against ICF's 6.5e6, agreeing to about 1 percent, with the same
# activation energy and a decay length of 69 A against 70. Two independent
# printings of the same fit.
#
# Pressure is not applied to this term. The coefficients are 1 atm
# measurements and no source here scales them, while ICF chapter 6 notes
# that a nonlinear pressure dependence has been observed in the thin regime
# too. rate_constants therefore refuses use_massoud away from 1 atm rather
# than mixing a scaled Deal-Grove term with an unscaled thin-oxide one.
MASSOUD = {
    "100": {"C2_0_A_min": 6.57e10, "Ea_C2": 2.37, "L2_um": 69.0e-4},
    "111": {"C2_0_A_min": 5.87e10, "Ea_C2": 2.32, "L2_um": 78.0e-4},
}

# Boron intrinsic diffusivity in Si.
# Source: Plummer and Griffin, Integrated Circuit Fabrication, Table 7.2
#: D0 = 1.0 cm^2/s, Ea = 3.5 eV for
# the single-Arrhenius intrinsic fit. Table 7.3 resolves the same
# quantity into neutral and singly positive components, 0.05 and 0.95, both
# at 3.5 eV, which sum to the Table 7.2 value exactly.
#
# This replaces an earlier pair, D0 = 0.037 + 0.76 = 0.797 at 3.46 eV, taken
# from an older printing of the same Fair-derived table. The two differ by 10
# to 24 percent in D across 800 to 1200 C. The change was made so that this
# model and the ion implantation project compute boron motion with the same
# numbers, which they must before the two can be coupled through
# oxidation-enhanced diffusion. Both printings are defensible in isolation;
# the one below is the one verified against the page.
#
# Still not modelled here: the concentration-dependent (p/ni) enhancement of
# eq 7.44, and OED itself. This is an intrinsic lower bound on dopant motion.
BORON = {"D0_cm2_s": 1.0, "Ea_eV": 3.5}

def arrhenius(prefactor: float, ea_ev: float, temp_k):
    """
    Generic Arrhenius expression. Vectorized over temp_k.
    The Arrhenius law k = A*exp(-Ea/kT) describes any thermally-activated process:
    a reaction or diffusion hop must clear an energy barrier Ea, and the fraction
    of atoms with sufficient thermal energy to do so is proportional to the Boltzmann
    factor exp(-Ea/kT). 

    temp_k may be a scalar or a numpy array for Monte Carlo. Prefactor A is the
    rate constant, and Ea is the activation energy in eV. Because the Boltzmann factor
    is dimensionless, the result is in the same units as A.
    """
    return prefactor * np.exp(-ea_ev / (K_B * temp_k))

def rate_constants(temp_c, environment: str, orientation: str = "100", pressure_atm = 1.0):
    """
    Return B, B/A, A for the given conditions.
    B     : parabolic rate constant, um^2/min (oxidant diffusion through oxide)
    B/A   : linear rate constant, um/min (Si/SiO2 interface reaction)
    A     : B / (B/A), um; ~2x the linear->parabolic transition thickness

    Vectorized: temp_c and pressure_atm may be numpy arrays for Monte Carlo.
    """
    env = environment.lower()
    if env not in ARRHENIUS:
         raise ValueError(f"Environment must be 'dry' or 'wet', got {environment!r}")
    if orientation not in ORIENTATION_FACTOR:
        raise ValueError(f"Orientation must be one of {sorted(ORIENTATION_FACTOR)}, "
                         f"got {orientation!r}. Eq 6.20 gives the (111), (110) "
                         f"and (100) chain and nothing further.")
    p = ARRHENIUS[env]
    temp_k = np.asarray(temp_c, dtype=float) + C_TO_K

    # Base rate constants at 1 atm.
    B = arrhenius(p["B0"], p["EaB"], temp_k)    # Parabolic, diffusion-limited
    # Only B/A (linear, interface reaction) gets the orientation factor because orientation
    # changes the density of Si bonds available at the reacting interface; orientation has
    # no impact on B because B depends on diffusion through existing oxide.
    BA = arrhenius(p["BA0"], p["EaBA"], temp_k) * ORIENTATION_FACTOR[orientation]

    # Pressure scaling: B* and BA* are proportional to the oxidant's equilibrium
    # solubility C* in SiO2, which is proportional to the oxidant's partial pressure P 
    # by Henry's Law. The dry linear rate constant is empirically sublinear with pressure,
    # so a power-law exponent between 0.7 and 0.8 is applied.
    P = np.asarray(pressure_atm, dtype=float)
    B = B * P                                  
    if env == "dry":
        BA = BA * P ** DRY_PRESSURE_EXPONENT
    else:
        BA = BA * P
    
    A = B / BA
    return B, BA, A

#----------------------------------------------------------------------------
# Section 2 - Closed-Form Deal-Grove Solution and Inverse Recipe Solver
#----------------------------------------------------------------------------

def dg_thickness_analytic(t_min, B, A, x_init_um=0.0):
    """
    Closed-form Deal-Grove thickness x(t), um.
    
    Deal-Grove gives thickness implicitly: x^2 + A*x = B*(t + tau).
    The x^2 term is parabolic (diffusion-limited, dominates when x >> A);
    the A*x term is linear (interface-reaction-limited, dominates when x << A).
    Solving the quadratic gives the explicit solution below. tau maps an initial
    oxide thickness x_init onto the time axis so x(0)=x_init.
    The solution is vectorized over t_min and the rate constants.
    """
    # tau is the time it would take to grow x_init from a bare Si surface, 
    # solved from the implicit equation when x=x_init and t=0.
    tau = (x_init_um ** 2 + A * x_init_um) / B
    # Characteristic time for the linear->parabolic transition, when x ~ A.
    # t << t_char: linear regime; t >> t_char: parabolic regime.
    t_char = A ** 2 / (4.0 * B)
    # The closed-form solution is the positive root of the quadratic equation.
    return 0.5 * A * (np.sqrt(1.0 + (np.asarray(t_min, float) + tau) / t_char) - 1.0)
    
def dg_time_for_thickness(x_target_um, B, A, x_init_um=0.0):
    """
    Inverse Deal-Grove: minutes required to reach x_target.

    Fabs need to know how long to oxidize to a target thickness. The implicit equation
    x^2 + A*x = B*(t + tau) is linear in t, so t follows explicitly.
    """
    if np.any(np.asarray(x_target_um) < x_init_um):
        raise ValueError("x_target cannot be below initial oxide thickness.")
    tau = (x_init_um ** 2 + A * x_init_um) / B
    return (x_target_um ** 2 + A * x_target_um) / B - tau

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

# ----------------------------------------------------------------------------
# Section 4 -- Non-Isothermal Furnace Recipes
# ----------------------------------------------------------------------------

@dataclass(frozen=True)
class Segment:
    """
    One furnace recipe segment with a linear temperature ramp and an ambient.

    A real oxide is grown through a sequence of steps at different temperatures.
    Each step is one Segment, defined by a start and end temperature, a duration,
    and an ambient (dry or wet).
    """
    name        : str
    duration_min: float
    temp_start_c: float
    temp_end_c  : float
    ambient     : str    # 'inert', 'dry', or 'wet'

def default_recipe(soak_min=150.0, soak_temp_c=1000.0):
    """
    A representative atmospheric-furnace wet-oxidation recipe.

    push     : load wafers into cooler furnace (no oxidation yet)
    ramp up  : heat to soak temperature under dry O2 (thin base oxide forms)
    wet soak : main oxidation step in steam
    N2 anneal: densify the oxide in inert N2 (no further growth)
    ramp down: cool furnace (inert)
    pull     : unload wafers
    """
    return [
        Segment("push",      10.0,  800.0,  800.0, "inert"),
        Segment("ramp up",   20.0,  800.0, soak_temp_c, "dry"),
        Segment("wet soak",  soak_min, soak_temp_c, soak_temp_c, "wet"),
        Segment("N2 anneal", 10.0, soak_temp_c, soak_temp_c, "inert"),
        Segment("ramp down", 40.0, soak_temp_c, 800.0, "inert"),
        Segment("pull",      10.0,  800.0,  800.0, "inert"),
    ]

def simulate_recipe(segments, orientation="100", pressure_atm=1.0, x_init_um=0.0,
                    use_massoud=True, pts_per_segment=150):
    """
    Integrate the oxide growth over a multi-segment furnace recipe.
    The oxide thickness x is the state variable, so it carries correctly
    from one segment to the next (across ambient changes).

    Returns dict with t, x, temp_c arrays, per-segment growth and Dt,
    and segment boundaries for plotting.
    """
    # Initialize arrays to hold the time, thickness, temperature, and segment boundaries.
    t_all = [np.array([0.0])]
    x_all = [np.array([x_init_um])]
    T_all = [np.array([segments[0].temp_start_c])]
    seg_growth, seg_dt_cm2, boundaries = [], [], [0.0]

    t0, x0 = 0.0, x_init_um
    for seg in segments:
        # Local time array for this segment, and the corresponding linear temperature ramp.
        tt = np.linspace(0.0, seg.duration_min, pts_per_segment)
        Tc = seg.temp_start_c + (seg.temp_end_c - seg.temp_start_c) * (
            tt / seg.duration_min)
        
        if seg.ambient.lower() == "inert":
            # No oxidant, no growth. The oxide thickness remains constant.
            xx = np.full_like(tt, x0)
        else:
            # Growing segment: integrate the ODE, but temperature changes with time, so
            # rhs uses t unlike the isothermal case.
            def rhs(t_loc, y, seg=seg):
                T_loc = seg.temp_start_c + (seg.temp_end_c - seg.temp_start_c) * (
                    t_loc / seg.duration_min)
                B, _, A = rate_constants(T_loc, seg.ambient, orientation, pressure_atm)
                rate = B / (2.0 * y[0] + A)
                if use_massoud and seg.ambient.lower() == "dry":
                    rate += massoud_delta_rate(y[0], T_loc, orientation)
                return [rate]
            
            # Start segment from the current thickness x0, integrate over the segment duration.
            sol = solve_ivp(rhs, (0.0, seg.duration_min), [x0], t_eval=tt,
                            method="RK45", rtol=1e-8, atol=1e-12,
                            max_step=max(seg.duration_min / 100.0, 1e-3))
            if not sol.success:
                raise RuntimeError(f"ODE solver failed in segment {seg.name}: {sol.message}")
            xx = sol.y[0]
            
        # Boron diffusion: integrate D(t) over the segment to get the diffusion length squared.
        # This runs even for inert steps because boron diffusion occurs regardless of the ambient.
        # D in cm^2/s, tt in min, so multiply by 60 to convert to seconds for the integral.
        D = BORON["D0_cm2_s"] * np.exp(-BORON["Ea_eV"] / (K_B * (Tc + C_TO_K)))
        seg_dt_cm2.append(np.trapezoid(D, tt * 60.0))

        seg_growth.append(xx[-1] - x0)  # Growth in this segment
        # Append everything except the first point to avoid duplicates at segment boundaries.
        t_all.append(t0 + tt[1:])
        x_all.append(xx[1:])
        T_all.append(Tc[1:])
        t0 += seg.duration_min          # Advance running time
        x0 = xx[-1]                     # Hand final thickness to next segment
        boundaries.append(t0)           # Segment edge, for plotting
    
    # Stitch all segments into single arrays for output.
    return {
        "t"            : np.concatenate(t_all),
        "x"            : np.concatenate(x_all),
        "temp_c"       : np.concatenate(T_all),
        "segments"     : segments,
        "seg_growth_um": seg_growth,             # Per-segment oxide grown
        "seg_dt_cm2"   : seg_dt_cm2,             # Per-segment thermal budget
        "boundaries"   : boundaries,
        "final_um"     : x0,                     # Final oxide thickness
        "dt_total_cm2" : float(sum(seg_dt_cm2)), # Total boron thermal budget
    }

# ----------------------------------------------------------------------------
# Section 5 -- Monte Carlo Variability and Process Capability
# ----------------------------------------------------------------------------

@dataclass(frozen=True)
class VariationModel:
    """
    1-sigma tool-level variation model for an atmospheric oxidation furnace.

    These are probable ranges of variation in the furnace's temperature, duration, 
    and pressure. Each is a 1-sigma standard deviation. The Monte Carlo perturbs
    all of them simultaneously to simulate the combined effect of tool-level variation
    on the final oxide thickness.
    """
    sigma_temp_c       : float = 1.5    # Furnace controller / zone error
    sigma_time_min     : float = 0.5    # Automation and push/pull jitter
    sigma_pressure_frac: float = 0.01   # Barometric swing
    native_mean_a      : float = 15.0   # Native oxide on incoming wafers, angstrom
    native_sigma_a     : float = 5.0    # Wafer-to-wafer variation of native oxide
    # A systematic offset rather than scatter: a furnace whose thermocouple
    # reads low
    # runs every wafer at the wrong temperature. Zero by default, so the
    # baseline result is unchanged. Setting it is what lets Cpk fall below Cp,
    # since a centred process has nothing for Cpk to catch.
    bias_temp_c        : float = 0.0
    # Ramp duration jitter. The dry ramp seeds about 100 A before the steam
    # is turned on, so a longer ramp starts the soak from a thicker film.
    # Included for completeness of the variance budget; the tornado shows it
    # is the smallest term.
    sigma_ramp_min     : float = 1.0

def monte_carlo(n, soak_min, temp_c, environment, orientation="100",
                pressure_atm=1.0, variation: VariationModel = VariationModel(),
                seed=42):
    """
    Vectorized Monte Carlo over an isothermal soak, using the closed form.

    Draw n random values for each input at once and push all n through the
    vectorized closed-form solution in a single call, which is much faster
    than looping n times.

    This samples the soak alone, from a native oxide. The report's capability
    analysis uses recipe_monte_carlo instead, which starts the soak from the
    oxide the dry ramp actually leaves and so describes the same process the
    recipe section does. The two differ by about 22 A. This one is kept
    because it isolates the soak, and self-test 14 uses the difference.

    Ramp duration is not sampled here, since there is no ramp in an
    isothermal soak.
    """
    rng = np.random.default_rng(seed)  # Seeded random number generator for reproducibility
    # Draw n samples of each varying input from a normal distribution. The
    # temperature bias shifts every draw together, so it moves the mean
    # without widening the distribution: Cp is untouched, Cpk falls.
    T = rng.normal(temp_c + variation.bias_temp_c,
                   variation.sigma_temp_c, n)
    t = rng.normal(soak_min, variation.sigma_time_min, n)
    P = pressure_atm * rng.normal(1.0, variation.sigma_pressure_frac, n)
    # Native oxide can't be negative, clip at 0. Convert angstrom to um.
    xi = np.clip(rng.normal(variation.native_mean_a,
                            variation.native_sigma_a, n), 0.0, None) * A_TO_UM
    # rate_constants and dg_thickness_analytic are vectorized, so T and P being
    # length-n arrays yields length-n B, A, and finally length-n thicknesses.
    B, _, A = rate_constants(T, environment, orientation, P)
    return dg_thickness_analytic(t, B, A, x_init_um=xi)

def presoak_oxide_um(soak_temp_c, segments=None, orientation="100",
                     pressure_atm=1.0, x_init_um=0.0, n_temp=9):
    """
    Oxide already on the wafer when the wet soak begins, against soak
    temperature, as an interpolating function.

    Everything before the soak in the default recipe is a push in inert
    ambient, which grows nothing, and a dry ramp that ends at the soak
    temperature, which grows about 100 A. That ramp contribution is
    deterministic once the soak temperature is fixed, so it can be tabulated
    on a small grid and interpolated rather than integrated per sample. This
    is what lets the Monte Carlo run the whole recipe at closed-form speed.

    Returns a callable mapping soak temperature in C to pre-soak oxide in um.
    """
    segs = default_recipe() if segments is None else segments
    pre = [s for s in segs if s.ambient.lower() != "wet"]
    # Keep only the segments that run before the first wet step.
    lead = []
    for s in segs:
        if s.ambient.lower() == "wet":
            break
        lead.append(s)

    lo, hi = float(soak_temp_c) - 8.0, float(soak_temp_c) + 8.0
    grid = np.linspace(lo, hi, n_temp)
    vals = np.empty_like(grid)
    for i, T in enumerate(grid):
        rebuilt = [Segment(s.name, s.duration_min,
                           s.temp_start_c,
                           T if s.temp_end_c != s.temp_start_c else s.temp_end_c,
                           s.ambient) for s in lead]
        vals[i] = simulate_recipe(rebuilt, orientation=orientation,
                                  pressure_atm=pressure_atm,
                                  x_init_um=x_init_um)["final_um"]

    def f(temp_c):
        return np.interp(np.asarray(temp_c, dtype=float), grid, vals)

    return f


def presoak_ramp_sensitivity_um_per_min(soak_temp_c, segments=None,
                                        orientation="100",
                                        pressure_atm=1.0):
    """
    How much pre-soak oxide one extra minute of dry ramp is worth, um/min.

    The ramp contribution is close to linear in its duration over the small
    excursions a furnace actually shows, so one slope is enough and the
    Monte Carlo does not need a second interpolation axis.
    """
    segs = default_recipe() if segments is None else segments
    lead = []
    for s in segs:
        if s.ambient.lower() == "wet":
            break
        lead.append(s)
    ramp_i = max(range(len(lead)), key=lambda i: lead[i].duration_min
                 if lead[i].ambient.lower() != "inert" else -1.0)

    def presoak(delta):
        rebuilt = list(lead)
        r = rebuilt[ramp_i]
        rebuilt[ramp_i] = Segment(r.name, r.duration_min + delta,
                                  r.temp_start_c, r.temp_end_c, r.ambient)
        return simulate_recipe(rebuilt, orientation=orientation,
                               pressure_atm=pressure_atm)["final_um"]

    h = 1.0
    return (presoak(h) - presoak(-h)) / (2.0 * h)


def recipe_monte_carlo(n, soak_min, temp_c, orientation="100",
                       pressure_atm=1.0,
                       variation: VariationModel = VariationModel(),
                       seed=42, segments=None):
    """
    Monte Carlo over the whole recipe rather than the soak alone.

    `monte_carlo` pushes samples through an isothermal soak from a native
    oxide. That understates the process the recipe section models, which also
    carries a dry ramp seeding about 100 A before the steam is turned on. The
    two therefore describe different processes and land about 25 A apart,
    which is a sixth of the spec half width.

    This version keeps the closed form for the wet soak, which is where the
    time and pressure variation acts, and starts it from the pre-soak
    thickness the ramp actually leaves, interpolated against the sampled
    temperature. The inert segments grow nothing, so nothing is lost.

    Pressure is applied to the soak but not to the ramp. A one percent
    barometric swing moves the roughly 100 A ramp oxide by under 2 A, against
    45 A on the soak, so the omission is smaller than the grid this model is
    plotted on. Stated rather than hidden.
    """
    rng = np.random.default_rng(seed)
    T = rng.normal(temp_c + variation.bias_temp_c,
                   variation.sigma_temp_c, n)
    t = rng.normal(soak_min, variation.sigma_time_min, n)
    P = pressure_atm * rng.normal(1.0, variation.sigma_pressure_frac, n)
    native = np.clip(rng.normal(variation.native_mean_a,
                                variation.native_sigma_a, n),
                     0.0, None) * A_TO_UM
    d_ramp = rng.normal(0.0, variation.sigma_ramp_min, n)

    pre = presoak_oxide_um(temp_c, segments=segments,
                           orientation=orientation,
                           pressure_atm=pressure_atm)
    slope = presoak_ramp_sensitivity_um_per_min(
        temp_c, segments=segments, orientation=orientation,
        pressure_atm=pressure_atm)
    # Each wafer enters the ramp with its own native oxide, so the pre-soak
    # curve is offset by it. The ramp adds far more than the native layer, so
    # treating the two as additive is accurate to well under an angstrom.
    x_start = np.maximum(pre(T) + slope * d_ramp + native, 0.0)

    B, _, A = rate_constants(T, "wet", orientation, P)
    return dg_thickness_analytic(t, B, A, x_init_um=x_start)


def capability(samples_um, target_um, tol_frac=0.02):
    """
    Cp, Cpk, and out-of-spec estimate against target +/- tol_frac.

    Process capability estimates the ability of a process to produce output
    within specification limits. Cp measures spread relative to the spec width,
    while Cpk measures how centered the process is within the spec. 
    Cpk >= 1.33 is generally taken as capable, >= 1.67 for critical steps.
    """
    # Lower/upper spec limits (+/- 2% of target).
    lsl, usl = target_um * (1 - tol_frac), target_um * (1 + tol_frac)
    mu, s = float(np.mean(samples_um)), float(np.std(samples_um, ddof=1))   # Sample mean and standard deviation
    n_out = int(np.sum((samples_um < lsl) | (samples_um > usl)))            # Count of out-of-spec samples
    if s == 0.0:    # Degenerate zero-variance input (guard)
        inside = lsl <= mu <= usl
        val = float("inf") if inside else 0.0
        return {"lsl": lsl, "usl": usl, "mean": mu, "sigma": 0.0,
                "cp": val, "cpk": val,
                "ppm_normal": 0.0 if inside else 1e6,
                "ppm_observed": 1e6 * n_out / samples_um.size}
    cp = (usl - lsl) / (6.0 * s)                # Spec width / 6-sigma spread
    cpk = min(usl - mu, mu - lsl) / (3.0 * s)   # Distance to nearest limit / 3-sigma
    # Predicted out-of-spec parts-per-million assuming a normal distribution:
    # area of both tails beyond the spec limits.
    ppm_normal = 1e6 * (norm.cdf((lsl - mu) / s) + norm.sf((usl - mu) / s))
    return {"lsl": lsl, "usl": usl, "mean": mu, "sigma": s,
            "cp": cp, "cpk": cpk, "ppm_normal": ppm_normal,
            "ppm_observed": 1e6 * n_out / samples_um.size}   # Observed ppm out-of-spec from the actual samples

# ----------------------------------------------------------------------------
# Section 6 -- one-at-a-time sensitivity (per 1-sigma perturbation)
# ----------------------------------------------------------------------------

def sensitivity_tornado(soak_min, temp_c, environment, orientation="100",
                        pressure_atm=1.0,
                        variation: VariationModel = VariationModel()):
    """Delta thickness (angstrom) for a +1-sigma move of each input.

    Unlike the Monte Carlo, this moves one input by its 1-sigma while holding
    the rest fixed, to rank which input has the largest effect on the final thickness.
    That ranking justifies where to spend control effort.
    """
    # Helper: thickness for a given set of input values.
    def x_of(T, t, P, xi_a):
        B, _, A = rate_constants(T, environment, orientation, P)
        return dg_thickness_analytic(t, B, A, x_init_um=xi_a * A_TO_UM)

    # Baseline thickness with every input at its nominal value.
    x0 = x_of(temp_c, soak_min, pressure_atm, variation.native_mean_a)
    # For each input, recompute with only that input bumped by +1 sigma, and
    # report the change from baseline.
    deltas = {
        f"Temperature +{variation.sigma_temp_c:g} degC":
            x_of(temp_c + variation.sigma_temp_c, soak_min, pressure_atm,
                 variation.native_mean_a) - x0,
        f"Soak time +{variation.sigma_time_min:g} min":
            x_of(temp_c, soak_min + variation.sigma_time_min, pressure_atm,
                 variation.native_mean_a) - x0,
        f"Pressure +{100 * variation.sigma_pressure_frac:g} %":
            x_of(temp_c, soak_min,
                 pressure_atm * (1 + variation.sigma_pressure_frac),
                 variation.native_mean_a) - x0,
        f"Native oxide +{variation.native_sigma_a:g} A":
            x_of(temp_c, soak_min, pressure_atm,
                 variation.native_mean_a + variation.native_sigma_a) - x0,
        f"Ramp duration +{variation.sigma_ramp_min:g} min":
            x_of(temp_c, soak_min, pressure_atm,
                 variation.native_mean_a
                 + presoak_ramp_sensitivity_um_per_min(temp_c)
                 * variation.sigma_ramp_min / A_TO_UM) - x0,
    }
    # Return baseline and the deltas converted um to angstrom for readability.
    return x0, {k: v / A_TO_UM for k, v in deltas.items()}

# ----------------------------------------------------------------------------
# Section 7 -- Self Tests
# ----------------------------------------------------------------------------

def run_self_tests(verbose=True):
    # Each block below both checks a property (assert) and prints a pass line.
    # Two kinds of checks: (a) numerics -- does the ODE match the exact
    # formula; (b) physics sanity -- are known orderings (wet>dry, etc.) true.
    # If any assert fails the program stops, so a clean run means all held.
    ok = lambda msg: verbose and print(f"  PASS  {msg}")

    # 1) Numerical integrator reproduces the closed form (Massoud off)
    for env in ("wet", "dry"):
        B, _, A = rate_constants(1000.0, env)
        t, x_num = simulate_isothermal(150.0, 1000.0, env, use_massoud=False)
        x_ana = dg_thickness_analytic(t, B, A)
        err = float(np.max(np.abs(x_num - x_ana)))
        assert err < 1e-5, f"ODE vs analytic mismatch ({env}): {err:.2e} um"
        ok(f"ODE matches closed form ({env}): max |error| = {err:.1e} um")

    # 2) Wet grows faster than dry at identical conditions
    xw = dg_thickness_analytic(60.0, *rate_constants(1000.0, "wet")[::2])
    xd = dg_thickness_analytic(60.0, *rate_constants(1000.0, "dry")[::2])
    assert xw > xd
    ok(f"wet ({xw:.3f} um) > dry ({xd:.3f} um) at 1000 C / 60 min")

    # 3) (111) grows faster than (100) in the reaction-limited regime
    x111 = final_thickness(10.0, 900.0, "dry", orientation="111",
                           use_massoud=False)
    x100 = final_thickness(10.0, 900.0, "dry", orientation="100",
                           use_massoud=False)
    assert x111 > x100
    ok(f"(111) ({x111 / A_TO_UM:.0f} A) > (100) ({x100 / A_TO_UM:.0f} A) "
       f"in linear regime")

    # 4) Inverse solver round trip (analytic)
    B, _, A = rate_constants(1000.0, "wet")
    t_star = dg_time_for_thickness(0.30, B, A)
    x_back = dg_thickness_analytic(t_star, B, A)
    assert abs(x_back - 0.30) < 1e-9
    ok(f"inverse round trip: 0.300 um -> {t_star:.2f} min -> {x_back:.3f} um")

    # 5) Massoud enhancement adds a physically sensible excess (dry, thin).
    #    With paper-accurate single-C2-term coefficients (Table I) the excess
    #    at 950 C / 120 min is ~85 A; band is a loose guardrail around that.
    x_dg = final_thickness(120.0, 950.0, "dry", use_massoud=False)
    x_ms = final_thickness(120.0, 950.0, "dry", use_massoud=True)
    excess_a = (x_ms - x_dg) / A_TO_UM
    assert 30.0 < excess_a < 200.0, f"excess {excess_a:.0f} A outside sanity band"
    ok(f"thin-oxide excess at 950 C / 120 min: +{excess_a:.0f} A over Deal-Grove")

    # 6) Massoud enhancement decays with thickness and vanishes vs Deal-Grove
    #    once the oxide is thick (guards the sourced L2 ~ 69 A decay length).
    r_thin = massoud_delta_rate(0.0, 950.0, "100")          # at interface
    r_thick = massoud_delta_rate(0.05, 950.0, "100")        # 500 A >> L2
    assert r_thin > 100 * r_thick, "enhancement should decay strongly with x"
    ok(f"thin-oxide enhancement decays: rate(0A)/rate(500A) = "
       f"{r_thin / r_thick:.0f}x")

    # 7) Input guards: physically invalid requests must raise rather than
    #    return junk
    try:
        dg_time_for_thickness(0.001, B, A, x_init_um=0.005)
        raise AssertionError("expected ValueError: target below initial oxide")
    except ValueError:
        pass
    try:
        rate_constants(1000.0, "wet", orientation="311")
        raise AssertionError("expected ValueError: unsupported orientation")
    except ValueError:
        pass
    try:
        time_for_thickness_numeric(0.001, 900.0, "dry", x_init_um=0.005)
        raise AssertionError("expected ValueError: target below initial")
    except ValueError:
        pass
    ok("input guards: invalid target / orientation raise ValueError, from "
       "both the analytic and the numerical inverse solver")

    # 8) Recipe bookkeeping: per-segment growth sums to final thickness
    res = simulate_recipe(default_recipe())
    assert abs(sum(res["seg_growth_um"]) - res["final_um"]) < 1e-9
    ok("recipe per-segment growth sums to final thickness")

    # 9) Orientation ratios reproduce ICF eq 6.20 exactly. The equation is a
    #    chain, (B/A)_111 = 1.4 (B/A)_110 = 1.68 (B/A)_100, so both ratios
    #    have to come back, rather than only the (100) one the model uses.
    ba = {o: rate_constants(1000.0, "dry", orientation=o)[1]
          for o in ("111", "110", "100")}
    assert abs(ba["111"] / ba["110"] - 1.4) < 1e-12
    assert abs(ba["111"] / ba["100"] - 1.68) < 1e-12
    ok(f"orientation chain matches eq 6.20: (B/A) ratios "
       f"111:110:100 = 1.000 : {ba['110'] / ba['111']:.3f} : "
       f"{ba['100'] / ba['111']:.3f}")

    # 10) The tornado and the Monte Carlo have to agree. They are independent
    #     analyses of the same variance: one moves each input by 1 sigma and
    #     holds the rest, the other perturbs all of them at once. If the
    #     response is locally linear the root-sum-square of the four
    #     one-at-a-time deltas must equal the Monte Carlo sigma, which is
    #     also the assumption that makes the tornado readable as a variance
    #     budget rather than just a ranking.
    var = VariationModel()
    _, deltas = sensitivity_tornado(150.0, 1000.0, "wet", variation=var)
    rss_a = float(np.sqrt(sum(d ** 2 for d in deltas.values())))
    s_mc = monte_carlo(20000, 150.0, 1000.0, "wet", variation=var, seed=99)
    B9, _, A9 = rate_constants(1000.0, "wet")
    tgt9 = dg_thickness_analytic(150.0, B9, A9,
                                 x_init_um=var.native_mean_a * A_TO_UM)
    sig_a = capability(s_mc, tgt9)["sigma"] / A_TO_UM
    assert abs(rss_a - sig_a) / rss_a < 0.03
    ok(f"tornado vs Monte Carlo: root-sum-square {rss_a:.1f} A against "
       f"sigma {sig_a:.1f} A ({abs(rss_a - sig_a) / rss_a:.1%})")

    # 11) Silicon consumption splits the oxide 44/56 about the original
    #     surface and the two parts sum back to the whole.
    consumed, above = silicon_consumed_um(0.5)
    assert abs(consumed + above - 0.5) < 1e-12
    assert abs(consumed / 0.5 - SI_CONSUMED_FRACTION) < 1e-12
    ok(f"silicon consumption: a 0.5 um oxide eats {consumed * 1e3:.0f} nm of "
       f"Si and stands {above * 1e3:.0f} nm proud")

    # 12) The Massoud term refuses to run away from 1 atm rather than mixing
    #     a pressure-scaled Deal-Grove term with an unscaled thin-oxide one.
    try:
        final_thickness(10.0, 900.0, "dry", pressure_atm=5.0,
                        use_massoud=True)
        raise AssertionError("expected ValueError: Massoud away from 1 atm")
    except ValueError:
        pass
    ok("thin-oxide term refuses pressures its coefficients do not cover")

    # 13) Cp and Cpk have to separate once the tool is off-centre. Without a
    #     bias every input is drawn on its nominal, so the process is centred
    #     by construction and Cpk can only track Cp. A systematic offset is
    #     the failure mode Cpk exists to catch, so the model has to be able
    #     to express it.
    B13, _, A13 = rate_constants(1000.0, "wet")
    tgt13 = dg_thickness_analytic(150.0, B13, A13,
                                  x_init_um=VariationModel().native_mean_a
                                  * A_TO_UM)
    centred = capability(monte_carlo(20000, 150.0, 1000.0, "wet",
                                     variation=VariationModel(), seed=5),
                         tgt13)
    offset = capability(monte_carlo(20000, 150.0, 1000.0, "wet",
                                    variation=VariationModel(bias_temp_c=2.0),
                                    seed=5), tgt13)
    assert abs(centred["cp"] - centred["cpk"]) < 0.02
    assert offset["cp"] - offset["cpk"] > 0.15
    assert abs(offset["cp"] - centred["cp"]) < 0.02
    ok(f"a 2 degC tool bias separates Cpk from Cp: centred "
       f"{centred['cp']:.2f}/{centred['cpk']:.2f}, offset "
       f"{offset['cp']:.2f}/{offset['cpk']:.2f}, with Cp unchanged "
       f"because bias shifts the mean and not the spread")

    # 14) The recipe Monte Carlo has to agree with the recipe itself. It
    #     replaces six ODE-integrated segments with an interpolated pre-soak
    #     thickness and one closed-form soak, so the check is that its mean
    #     lands on the fully integrated recipe. If it does, the capability
    #     numbers describe the same process the recipe section describes,
    #     which the soak-only version did not.
    res14 = simulate_recipe(default_recipe())
    s14 = recipe_monte_carlo(20000, 150.0, 1000.0, seed=11)
    gap14 = abs(float(np.mean(s14)) - res14["final_um"]) / A_TO_UM
    s_soak14 = monte_carlo(20000, 150.0, 1000.0, "wet", seed=11)
    split = (res14["final_um"] - float(np.mean(s_soak14))) / A_TO_UM
    assert gap14 < 8.0
    assert split > 15.0
    ok(f"recipe Monte Carlo tracks the integrated recipe to {gap14:.1f} A, "
       f"where the soak-only version sits {split:.0f} A below it")

    if verbose:
        print("  All self-tests passed.\n")

# ----------------------------------------------------------------------------
# Section 8 -- Figures
# ----------------------------------------------------------------------------

from matplotlib.lines import Line2D
from matplotlib.patches import Patch

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Bitstream Vera Serif", "serif"],
    "mathtext.fontset": "dejavuserif",
    "axes.titlesize": 12,
    "axes.titleweight": "normal",
    "axes.titlepad": 7,
    "axes.labelsize": 10.5,
    "axes.labelpad": 4,
    "axes.edgecolor": "0.3",
    "axes.linewidth": 0.8,
    "axes.axisbelow": True,
    "axes.grid": True,
    "grid.color": "0.85",
    "grid.linewidth": 0.6,
    "legend.fontsize": 8.5,
    "legend.frameon": True,
    "legend.framealpha": 0.9,
    "legend.edgecolor": "0.8",
    "legend.borderpad": 0.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "xtick.color": "0.3",
    "ytick.color": "0.3",
    "xtick.minor.visible": True,
    "ytick.minor.visible": True,
    "xtick.minor.width": 0.5,
    "ytick.minor.width": 0.5,
    "figure.facecolor": "white",
    "figure.dpi": 120,
    "savefig.dpi": 200,
    "savefig.bbox": "tight",
})

ENV_COLOR = {"dry": "#d95f02", "wet": "#1f77b4", "inert": "#8c8c8c"}
ENV_SHADE = {"dry": "#fbe3c9", "wet": "#d5e5f4", "inert": "#ececec"}

def _save(fig, path):
    """Write the figure and close it (the Agg backend keeps figures alive)."""
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)

def _fmt_um(x_um):
    """Readable thickness label: angstrom below 100 A, nm below 1 um."""
    if x_um < 0.01:
        return f"{x_um / A_TO_UM:.0f} \u00c5"
    if x_um < 1.0:
        return f"{x_um * 1e3:.4g} nm"
    return f"{x_um:.3g} \u00b5m"

def _panel_tag(ax, text):
    """Bold (a)/(b) tag just outside the top-left corner, journal style."""
    ax.annotate(text, xy=(0.0, 1.0), xycoords="axes fraction",
                xytext=(2, 6), textcoords="offset points",
                ha="left", va="bottom", fontsize=11, fontweight="normal",
                color="0.15", annotation_clip=False)

def _sci(x, sig=1):
    """Number as mathtext scientific form: 2.8e-10 -> $2.8\\times10^{-10}$."""
    if x == 0:
        return "0"
    exp = int(np.floor(np.log10(abs(x))))
    mant = x / 10.0 ** exp
    return fr"${mant:.{sig}f}\times10^{{{exp}}}$"

def fig_arrhenius(path):
    """
    Fig 01 -- Arrhenius plot of both rate constants, dry vs wet, (100) Si.

    Plotting log(rate) against 1000/T turns k = k0*exp(-Ea/kT) into a
    straight line whose slope encodes Ea, so the panels read directly as the
    Section 1 activation energies. The large vertical wet/dry offset in B is
    the ~600x solubility ratio of H2O vs O2 in SiO2; the steeper B/A lines
    reflect the ~2 eV barrier of the interface reaction.
    """
    temp_c = np.linspace(800.0, 1200.0, 300)
    inv_kk = 1000.0 / (temp_c + C_TO_K)

    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.3), sharex=True)
    for env in ("wet", "dry"):
        B, BA, _ = rate_constants(temp_c, env)
        axes[0].semilogy(inv_kk, B, color=ENV_COLOR[env], lw=2,
                         label=fr"{env.capitalize()}:  $E_a$ = "
                               fr"{ARRHENIUS[env]['EaB']:.2f} eV")
        axes[1].semilogy(inv_kk, BA, color=ENV_COLOR[env], lw=2,
                         label=fr"{env.capitalize()}:  $E_a$ = "
                               fr"{ARRHENIUS[env]['EaBA']:.2f} eV")

    axes[0].set_title("Parabolic Rate Constant $B$ (Oxidant Diffusion)")
    axes[0].set_ylabel("$B$  (\u00b5m\u00b2/min)")
    axes[1].set_title("Linear Rate Constant $B/A$ (Interface Reaction)")
    axes[1].set_ylabel("$B/A$  (\u00b5m/min)")
    axes[0].text(0.04, 0.06, "(100) Si, 1 atm", transform=axes[0].transAxes,
                 fontsize=8.5, color="0.35")
    for ax in axes:
        ax.set_xlabel("1000 / $T$  (K$^{-1}$)")
        ax.legend(loc="upper right")
        ax.grid(which="minor", color="0.92", linewidth=0.4)
        sec = ax.secondary_xaxis(
            "top", functions=(lambda ik: 1000.0 / ik - C_TO_K,
                              lambda tc: 1000.0 / (tc + C_TO_K)))
        sec.set_xticks([800, 900, 1000, 1100, 1200])
        sec.set_xlabel("Temperature  (\u00b0C)", fontsize=9)
        sec.minorticks_off()
    fig.suptitle("Arrhenius Behaviour of the Oxidation Rate Constants",
                 fontsize=13.5, y=1.02)
    fig.tight_layout()
    _save(fig, path)

def fig_kinetics_validation(path):
    """
    Fig 02 -- Growth kinetics at 1000 degC plus the numerics check.

    Left: closed-form Deal-Grove (lines) with the RK45 integration (open
    markers) on top, wet and dry -- self-test 1 shown graphically.
    Right: the dry curve on log-log axes over four decades of time. The
    slope-1 (reaction-limited) and slope-1/2 (diffusion-limited) asymptotes
    cross at the characteristic time A^2/4B, where the thickness is
    comparable to A.
    """
    temp_c = 1000.0
    fig, (axl, axr) = plt.subplots(1, 2, figsize=(9.6, 4.3))

    t_line = np.linspace(0.0, 240.0, 300)
    err_max = 0.0
    for env in ("wet", "dry"):
        B, _, A = rate_constants(temp_c, env)
        axl.plot(t_line, dg_thickness_analytic(t_line, B, A),
                 color=ENV_COLOR[env], lw=2,
                 label=f"{env.capitalize()}, closed form")
        t_ode, x_ode = simulate_isothermal(240.0, temp_c, env,
                                           use_massoud=False, n_pts=13)
        axl.plot(t_ode, x_ode, "o", ms=5.5, mfc="none",
                 color=ENV_COLOR[env], label=f"{env.capitalize()}, RK45")
        err_max = max(err_max, float(np.max(np.abs(
            x_ode - dg_thickness_analytic(t_ode, B, A)))))
    axl.set_xlabel("Oxidation Time  (min)")
    axl.set_ylabel("Oxide Thickness  (\u00b5m)")
    axl.set_title("Numerical Integration vs Closed Form")
    axl.legend(loc="upper left")
    axl.text(0.97, 0.06,
             f"max $|$ODE $-$ analytic$|$ = {_sci(err_max)} \u00b5m",
             transform=axl.transAxes, ha="right", fontsize=8.5,
             bbox=dict(boxstyle="round", fc="white", alpha=0.85))

    B, BA, A = rate_constants(temp_c, "dry")
    t_char = A ** 2 / (4.0 * B)        
    t_log = np.logspace(0.0, 4.0, 300)
    axr.loglog(t_log, dg_thickness_analytic(t_log, B, A),
               color=ENV_COLOR["dry"], lw=2, label="Deal\u2013Grove, dry")
    axr.loglog(t_log, BA * t_log, "--", color="0.35", lw=1.1,
               label=r"$x = (B/A)\,t$   (slope 1)")
    axr.loglog(t_log, np.sqrt(B * t_log), ":", color="0.35", lw=1.4,
               label="$x = \\sqrt{B\\,t}$   (slope \u00bd)")
    axr.axvline(t_char, color="0.6", lw=0.9, ls="-.")
    axr.axhline(A, color="0.6", lw=0.9, ls="-.")
    axr.grid(which="minor", color="0.92", linewidth=0.4)
    axr.text(t_char * 1.12, 1.4e-3, fr"$A^2/4B$ = {t_char:.0f} min",
             rotation=90, va="bottom", fontsize=8.5, color="0.35")
    axr.text(3.5e3, A * 1.18, f"$x = A$ = {A:.2f} \u00b5m", ha="right",
             fontsize=8.5, color="0.35")
    axr.text(1.6, BA * 1.6 * 2.8, "Reaction-limited", fontsize=8.5,
             color="0.35")
    axr.text(1.0e3, np.sqrt(B * 1.0e3) * 0.40, "Diffusion-limited",
             fontsize=8.5, color="0.35")
    axr.set_ylim(6e-4, 3.0)
    axr.set_xlabel("Oxidation Time  (min)")
    axr.set_ylabel("Oxide Thickness  (\u00b5m)")
    axr.set_title("Linear and Parabolic Regimes (Dry)")
    axr.legend(loc="upper left")
    _panel_tag(axl, "(a)")
    _panel_tag(axr, "(b)")
    fig.suptitle("Growth Kinetics and Numerical Validation at 1000 \u00b0C",
                 fontsize=13.5, y=1.01)
    fig.tight_layout()
    _save(fig, path)

def fig_thin_oxide(path):
    """
    Fig 03 -- Where pure Deal-Grove fails: the thin dry regime.

    Left: dry growth at 900 degC from a bare surface. Deal-Grove alone
    (dashed) underpredicts thin-oxide growth; with the Massoud term (solid)
    the 150 A target of report item [3] is reached roughly twice as fast.
    Right: the two rate terms against current thickness. The Massoud excess
    starts well above the interface term but decays over L2 ~ 69 A, so the
    two models agree again once the film is a few hundred angstrom thick.
    """
    temp_c, env, target_a = 900.0, "dry", 150.0
    B, BA, A = rate_constants(temp_c, env)
    fig, (axl, axr) = plt.subplots(1, 2, figsize=(9.6, 4.3))

    t_end = 120.0
    t_ms, x_ms = simulate_isothermal(t_end, temp_c, env, use_massoud=True)
    axl.plot(t_ms, x_ms / A_TO_UM, color=ENV_COLOR["dry"], lw=2,
             label="With Massoud term")
    t_g = np.linspace(0.0, t_end, 300)
    axl.plot(t_g, dg_thickness_analytic(t_g, B, A) / A_TO_UM, "--",
             color="0.4", lw=1.8, label="Pure Deal\u2013Grove")
    t1 = time_for_thickness_numeric(target_a * A_TO_UM, temp_c, env)
    t2 = dg_time_for_thickness(target_a * A_TO_UM, B, A)
    axl.axhline(target_a, color="0.75", lw=0.9)
    for t_hit in (t1, t2):
        axl.vlines(t_hit, 0.0, target_a, color="0.55", lw=0.9, ls=":")
        axl.plot(t_hit, target_a, "o", ms=4.5, color="0.15", zorder=5)
    axl.text(0.03, 0.955,
             f"Time to {target_a:.0f} \u00c5:\n"
             f"{t1:.0f} min (Massoud) vs {t2:.0f} min (DG)\n"
             f"pure DG overestimates by {t2 / t1:.1f}\u00d7",
             transform=axl.transAxes, va="top", fontsize=8,
             bbox=dict(boxstyle="round", fc="white", alpha=0.85))
    axl.set_xlim(0.0, t_end)
    axl.set_ylim(0.0, None)
    axl.set_xlabel("Oxidation Time  (min)")
    axl.set_ylabel("Oxide Thickness  (\u00c5)")
    axl.set_title("Thin Dry Oxide at 900 \u00b0C")
    axl.legend(loc="lower right")

    x_a = np.linspace(0.0, 400.0, 400)
    x_um = x_a * A_TO_UM
    r_dg = (B / (2.0 * x_um + A)) / A_TO_UM                
    r_ms = massoud_delta_rate(x_um, temp_c, "100") / A_TO_UM
    axr.semilogy(x_a, r_dg + r_ms, color=ENV_COLOR["dry"], lw=2,
                 label="Total")
    axr.semilogy(x_a, r_dg, "--", color="0.4", lw=1.6,
                 label="Deal\u2013Grove:  $B/(2x + A)$")
    axr.semilogy(x_a, r_ms, ":", color="#7b3294", lw=1.8,
                 label=r"Massoud:  $C_2\,e^{-x/L_2}$")
    l2_a = MASSOUD["100"]["L2_um"] / A_TO_UM
    axr.axvline(l2_a, color="0.6", lw=0.9, ls="-.")
    axr.grid(which="minor", color="0.92", linewidth=0.4)
    axr.text(l2_a + 8.0, 2.0e-2, f"$L_2$ = {l2_a:.0f} \u00c5", fontsize=8.5,
             color="0.35")
    axr.set_xlabel("Current Oxide Thickness  (\u00c5)")
    axr.set_ylabel("Growth Rate  (\u00c5/min)")
    axr.set_title("Growth-Rate Components (900 \u00b0C, Dry)")
    axr.legend(loc="upper right")
    _panel_tag(axl, "(a)")
    _panel_tag(axr, "(b)")
    fig.suptitle("Thin-Oxide Regime: The Massoud Enhancement",
                 fontsize=13.5, y=1.01)
    fig.tight_layout()
    _save(fig, path)

def fig_recipe(path, res):
    """
    Fig 04 -- The full furnace recipe of Section 4.

    Top: wafer temperature (left axis) and oxide thickness (right axis) vs
    time, with each segment's ambient shaded behind the curves. Nearly all
    growth happens in the wet soak; the dry ramp-up only seeds a thin base.
    Bottom: each segment's share of total growth against its share of the
    boron thermal budget Dt -- ramps and anneal buy almost no oxide yet
    still spend Dt, the quantitative case for fast ramps when dopant motion
    matters.
    """
    t, x = res["t"], res["x"]
    segs, bounds = res["segments"], res["boundaries"]

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8.8, 7.2),
                                   gridspec_kw={"height_ratios": [1.5, 1.0]})

    for i, seg in enumerate(segs):
        ax1.axvspan(bounds[i], bounds[i + 1], color=ENV_SHADE[seg.ambient],
                    zorder=0)
        ax1.text(0.5 * (bounds[i] + bounds[i + 1]), 1.015, seg.name.title(),
                 transform=ax1.get_xaxis_transform(), ha="left", va="bottom",
                 rotation=26, fontsize=8, color="0.3", clip_on=False)
    ax1.plot(t, res["temp_c"], color="0.15", lw=2)
    ax1.set_ylabel("Temperature  (\u00b0C)")
    ax1.set_ylim(740.0, 1075.0)
    ax1.set_xlim(t[0], t[-1])
    ax1.set_xlabel("Time  (min)")
    ax1r = ax1.twinx()
    ax1r.plot(t, x * 1.0e3, color="#2ca02c", lw=2)
    ax1r.set_ylabel("Oxide Thickness  (nm)", color="#2ca02c")
    ax1r.tick_params(axis="y", colors="#2ca02c")
    ax1r.set_ylim(0.0, res["final_um"] * 1.0e3 * 1.12)
    ax1r.grid(False)
    ax1r.minorticks_off()
    handles = [Line2D([], [], color="0.15", lw=2, label="Temperature"),
               Line2D([], [], color="#2ca02c", lw=2, label="Oxide thickness"),
               Patch(fc=ENV_SHADE["dry"], label=r"Dry $\mathrm{O_2}$"),
               Patch(fc=ENV_SHADE["wet"], label="Wet (steam)"),
               Patch(fc=ENV_SHADE["inert"], label=r"Inert $\mathrm{N_2}$")]
    ax1.legend(handles=handles, loc="center left")

    g = np.asarray(res["seg_growth_um"])
    d = np.asarray(res["seg_dt_cm2"])
    g_pct, d_pct = 100.0 * g / g.sum(), 100.0 * d / d.sum()
    xpos, w = np.arange(len(segs)), 0.38
    ax2.bar(xpos - w / 2, g_pct, w, color="#2ca02c", label="Share of growth")
    ax2.bar(xpos + w / 2, d_pct, w, color="#9467bd",
            label=r"Share of boron $Dt$")
    for xp, v, col in [*zip(xpos - w / 2, g_pct, ["#1a6b1a"] * len(segs)),
                       *zip(xpos + w / 2, d_pct, ["#5e3a8c"] * len(segs))]:
        ax2.text(xp, v + 2.0, f"{v:.0f}%" if v >= 0.5 else "<1%",
                 ha="center", fontsize=7.5, color=col)
    ax2.set_xticks(xpos)
    ax2.set_xticklabels([s.name.title() for s in segs])
    ax2.tick_params(axis="x", which="minor", bottom=False)
    ax2.set_ylim(0.0, 112.0)
    ax2.set_ylabel("Share of Recipe Total  (%)")
    ax2.legend(loc="upper left")
    fig.suptitle("Furnace Recipe: Temperature, Oxide Growth, and Thermal "
                 "Budget", fontsize=13.5, y=0.99)
    fig.tight_layout()
    _save(fig, path)

def fig_monte_carlo(path, runs, target_a):
    """
    Fig 05 -- Monte Carlo thickness distributions for the three control
    scenarios of report item [5], on a common axis against the +/-2% spec.

    Each panel is a 20,000-sample histogram with its fitted normal curve and
    capability numbers. Read top to bottom to see what each control upgrade
    buys: pressure feed-forward cheaply removes the second-largest variance
    term (see the tornado, Fig 06); tighter temperature control then
    attacks the largest.

    The samples come from recipe_monte_carlo, so they carry the dry ramp as
    well as the wet soak and the spec is set on the full-recipe thickness.
    Cpk tracks Cp in all three panels because no tool bias is set; the
    variation model can express one, and self-test 13 exercises it.
    """
    lsl_a = runs[0][2]["lsl"] / A_TO_UM
    usl_a = runs[0][2]["usl"] / A_TO_UM
    mus = [r[2]["mean"] / A_TO_UM for r in runs]
    sds = [r[2]["sigma"] / A_TO_UM for r in runs]
    lo = min(lsl_a, min(m - 4.5 * s for m, s in zip(mus, sds)))
    hi = max(usl_a, max(m + 4.5 * s for m, s in zip(mus, sds)))
    pad = 0.06 * (hi - lo)
    lo, hi = lo - pad, hi + pad
    bins = np.linspace(lo, hi, 80)
    letters = "abcdefghij"

    fig, axes = plt.subplots(len(runs), 1, figsize=(8.2, 7.2), sharex=True)
    for k, (ax, (name, s_a, cap), mu, sd) in enumerate(
            zip(axes, runs, mus, sds)):
        ax.hist(s_a, bins=bins, color="#9ecae1", ec="white", lw=0.3)
        xs = np.linspace(lo, hi, 400)
        ax.plot(xs, s_a.size * (bins[1] - bins[0]) * norm.pdf(xs, mu, sd),
                color="#08519c", lw=1.6)
        ax.axvline(lsl_a, color="#d62728", ls="--", lw=1.2)
        ax.axvline(usl_a, color="#d62728", ls="--", lw=1.2)
        ax.axvline(target_a, color="0.2", ls=":", lw=1.0)
        ppm = cap["ppm_normal"]
        ppm_txt = f"{ppm:,.0f} ppm OOS" if ppm >= 1.0 else "<1 ppm OOS"
        ax.text(0.985, 0.90,
                f"$\\sigma$ = {sd:.0f} \u00c5\n"
                f"Cp {cap['cp']:.2f}   Cpk {cap['cpk']:.2f}\n{ppm_txt}",
                transform=ax.transAxes, ha="right", va="top", fontsize=8.5,
                bbox=dict(boxstyle="round", fc="white", alpha=0.85))
        ax.set_title(f"({letters[k]})  {name}", loc="left", fontsize=10.5)
        ax.set_ylabel("Count")
        ax.tick_params(axis="x", which="minor", bottom=True)
    axes[0].legend(handles=[
        Line2D([], [], color="#d62728", ls="--", label="Spec limits (\u00b12%)"),
        Line2D([], [], color="0.2", ls=":", label="Target")],
        loc="upper left")
    axes[-1].set_xlabel("Final Oxide Thickness  (\u00c5)")
    fig.suptitle("Process Capability: 20,000 Samples per Scenario, "
                 "Spec = Target \u00b1 2%", fontsize=13.5, y=0.99)
    fig.tight_layout()
    _save(fig, path)

def fig_tornado(path, deltas):
    """
    Fig 06 -- Tornado chart of the one-at-a-time sensitivities (Section 6).

    Each bar is the shift in final thickness when one input moves by +1
    sigma with the others held at nominal. The ranking says where control
    effort pays off. The two longest bars are exactly the knobs upgraded in
    the Fig 05 scenarios: pressure first (feed-forward compensation is
    cheap software), then temperature (controller hardware).

    The chart is also a variance budget rather than only a ranking: self-test 11
    requires the root-sum-square of these bars to match the Monte Carlo
    sigma, which holds to better than 1 percent and is what says the
    response is locally linear. The two shortest bars, native oxide and ramp
    duration, are the useful negative result: neither is worth controlling.
    """
    import re

    def _pretty(lbl):
        lbl = lbl.replace("degC", "\u00b0C")
        lbl = re.sub(r"(\d)\s*A\b", "\\1 \u00c5", lbl)   
        for w in ("Soak time", "Native oxide"):
            lbl = lbl.replace(w, w.title())
        return lbl

    items = sorted(deltas.items(), key=lambda kv: abs(kv[1]))
    labels = [_pretty(k) for k, _ in items]
    vals = np.array([v for _, v in items])
    span = float(np.max(np.abs(vals))) or 1.0

    fig, ax = plt.subplots(figsize=(7.8, 3.6))
    ax.barh(labels, vals, height=0.62,
            color=["#1f77b4" if v >= 0 else "#d62728" for v in vals])
    for y, v in enumerate(vals):
        sgn = 1.0 if v >= 0 else -1.0
        ax.text(v + sgn * 0.02 * span, y, f"{v:+.1f} \u00c5", va="center",
                ha="left" if v >= 0 else "right", fontsize=8.5)
    ax.axvline(0.0, color="0.2", lw=0.8)
    ax.tick_params(axis="y", which="minor", left=False)
    ax.set_xlim(min(0.0, float(vals.min())) - 0.24 * span,
                max(0.0, float(vals.max())) + 0.24 * span)
    ax.set_xlabel("Shift in Final Oxide Thickness (\u00c5) per +1\u03c3 "
                  "Input Move")
    ax.set_title("Sensitivity of Final Oxide Thickness to Tool-Level "
                 "Variation")
    fig.tight_layout()
    _save(fig, path)

def fig_design_chart(path):
    """
    Fig 07 -- Oxidation design chart: thickness vs time for a family of
    temperatures, dry (solid, Massoud-corrected) and wet (dashed), (100) Si.

    This is the figure a process engineer actually uses: pick the target
    thickness on the y-axis, choose the ambient and temperature that fit
    the thermal budget, read the soak time off the x-axis. On log-log axes
    the linear and parabolic regimes appear as slope-1 and slope-1/2
    sections. Dry curves come from the numerical integrator, so the thin
    region includes the Massoud enhancement.
    """
    temps = [800.0, 900.0, 1000.0, 1100.0, 1200.0]
    colors = matplotlib.colormaps["plasma"](
        np.linspace(0.08, 0.78, len(temps)))
    t_wet = np.logspace(0.0, 3.0, 200)
    t_dry = np.logspace(0.0, 3.0, 25)        

    fig, ax = plt.subplots(figsize=(7.8, 5.8))
    for c, T in zip(colors, temps):
        B, _, A = rate_constants(T, "wet")
        ax.loglog(t_wet, dg_thickness_analytic(t_wet, B, A), "--",
                  color=c, lw=1.7)
        x_dry = np.array([final_thickness(tt, T, "dry") for tt in t_dry])
        ax.loglog(t_dry, x_dry, "-", color=c, lw=1.7)

    temp_handles = [Line2D([], [], color=c, lw=2, label=f"{T:.0f} \u00b0C")
                    for c, T in zip(colors, temps)]
    leg1 = ax.legend(handles=temp_handles, loc="upper left",
                     title="Temperature")
    ax.add_artist(leg1)
    ax.legend(handles=[
        Line2D([], [], color="0.3", lw=1.8, ls="-",
               label=r"Dry $\mathrm{O_2}$ (with Massoud)"),
        Line2D([], [], color="0.3", lw=1.8, ls="--", label="Wet (steam)")],
        loc="lower right")
    ax.set_xlim(1.0, 1.0e3)
    ax.set_ylim(1.0e-3, 5.0)
    ax.grid(True, which="major", alpha=0.30)
    ax.grid(True, which="minor", color="0.92", linewidth=0.4)
    ax.set_xlabel("Oxidation Time  (min)")
    ax.set_ylabel("Oxide Thickness  (\u00b5m)")
    ax.set_title("Oxidation Design Chart \u2014 (100) Si, 1 atm")
    fig.tight_layout()
    _save(fig, path)

def fig_recipe_design_map(path):
    """
    Fig 08 -- Recipe design map: final thickness of the default furnace
    recipe as a function of wet-soak time and soak temperature.

    For each temperature the pre-soak segments (push + dry ramp-up) are
    integrated once to get the base oxide, then the wet soak is evaluated
    with the closed form, which is exact for the isothermal soak; the
    post-soak segments are inert and add no growth, so the map is the
    full-recipe result. Each white contour is an iso-thickness line: every
    point on it is a valid recipe for that target, trading soak time
    against thermal budget. The star marks the nominal recipe of the
    report.
    """
    t_soak = np.logspace(np.log10(5.0), np.log10(600.0), 160)
    T_soak = np.linspace(800.0, 1200.0, 90)

    Z = np.empty((T_soak.size, t_soak.size))
    for i, T in enumerate(T_soak):
        pre = default_recipe(soak_temp_c=T)[:2]      
        x0 = simulate_recipe(pre)["final_um"]
        B, _, A = rate_constants(T, "wet")
        Z[i] = dg_thickness_analytic(t_soak, B, A, x_init_um=x0)

    fig, ax = plt.subplots(figsize=(8.1, 5.7))
    pm = ax.pcolormesh(t_soak, T_soak, Z, cmap="viridis", shading="auto",
                       norm=LogNorm(vmin=Z.min(), vmax=Z.max()),
                       rasterized=True)
    cs = ax.contour(t_soak, T_soak, Z, colors="white", linewidths=0.9,
                    levels=[0.01, 0.02, 0.05, 0.10, 0.20, 0.50, 1.00, 2.00])
    ax.clabel(cs, fmt=_fmt_um, fontsize=8)
    ax.set_xscale("log")
    cb = fig.colorbar(pm, ax=ax, pad=0.02)
    cb.set_label("Final Oxide Thickness  (\u00b5m)")
    cb.ax.minorticks_off()

    T0, t0 = 1000.0, 150.0
    x00 = simulate_recipe(default_recipe(soak_temp_c=T0)[:2])["final_um"]
    B0, _, A0 = rate_constants(T0, "wet")
    x_nom = float(dg_thickness_analytic(t0, B0, A0, x_init_um=x00))
    ax.plot(t0, T0, "o", ms=9, mfc="white", mec="0.1", mew=1.6, zorder=5)
    ax.annotate(f"Nominal: {t0:.0f} min @ {T0:.0f} \u00b0C "
                f"\u2192 {_fmt_um(x_nom)}", xy=(t0, T0), xytext=(-11, -14),
                textcoords="offset points", ha="right", fontsize=8.5,
                color="white")
    ax.grid(False)
    ax.minorticks_off()
    ax.set_xlabel("Wet Soak Time  (min)")
    ax.set_ylabel("Soak Temperature  (\u00b0C)")
    ax.set_title("Recipe Design Map \u2014 Default Recipe, Wet Soak, "
                 "(100) Si")
    fig.tight_layout()
    _save(fig, path)

def fig_cpk_vs_control(path, soak_min, temp_c, environment, target_um):
    """
    Fig 09 -- What temperature control is worth: Cpk (left) and predicted
    out-of-spec rate (right) vs furnace temperature sigma, with and without
    pressure feed-forward compensation.

    Each point is a fresh 20,000-sample Monte Carlo through the closed form
    against the +/-2% spec. The message for the fab: with barometric swings
    uncompensated, no realistic temperature controller reaches Cpk 1.33;
    with compensation, sub-degree control (~0.8 degC) reaches capable and
    ~0.5 degC clears the critical-process bar. Open markers are the three report
    scenarios of item [5].
    """
    sigmas = np.linspace(0.1, 3.0, 30)
    cases = [(r"$\sigma_P$ = 1% (uncompensated)", 0.010, "#d62728"),
             (r"$\sigma_P$ = 0.1% (feed-forward comp.)", 0.001, "#1f77b4")]

    fig, (axc, axp) = plt.subplots(1, 2, figsize=(9.6, 4.3), sharex=True)
    curves = {}
    for label, sig_p, color in cases:
        cpk = np.empty_like(sigmas)
        ppm = np.empty_like(sigmas)
        for i, s_t in enumerate(sigmas):
            var = VariationModel(sigma_temp_c=float(s_t),
                                 sigma_pressure_frac=sig_p)
            samples = monte_carlo(20000, soak_min, temp_c, environment,
                                  variation=var, seed=1000 + i)
            cap = capability(samples, target_um)
            cpk[i] = cap["cpk"]
            ppm[i] = max(cap["ppm_normal"], 1e-2)  
        curves[sig_p] = cpk
        axc.plot(sigmas, cpk, color=color, lw=2, label=label)
        axp.semilogy(sigmas, ppm, color=color, lw=2, label=label)

    for y, txt in ((1.33, "Capable (1.33)"),
                   (1.67, "Critical process (1.67)")):
        axc.axhline(y, color="0.45", ls="--", lw=0.9)
        axc.text(2.95, y + 0.03, txt, ha="right", fontsize=8, color="0.35")
    ann_off = {"Baseline tool": (8, -12),
               "+ Pressure feed-forward": (8, 7),
               "+ Tight T control": (8, 7)}
    for s_t, sig_p, name in ((1.5, 0.010, "Baseline tool"),
                             (1.5, 0.001, "+ Pressure feed-forward"),
                             (0.5, 0.001, "+ Tight T control")):
        i = int(np.argmin(np.abs(sigmas - s_t)))
        axc.plot(sigmas[i], curves[sig_p][i], "o", ms=6.5, mfc="white",
                 mec="0.1", zorder=5)
        axc.annotate(name, (sigmas[i], curves[sig_p][i]),
                     textcoords="offset points", xytext=ann_off[name],
                     fontsize=8)
    axp.axhline(3.4, color="0.45", ls="--", lw=0.9)
    axp.text(2.95, 4.5, "3.4 ppm (6\u03c3)", ha="right", fontsize=8,
             color="0.35")
    axp.grid(which="minor", color="0.92", linewidth=0.4)
    axc.set_xlabel("Furnace Temperature $\\sigma$  (\u00b0C)")
    axc.set_ylabel("Cpk vs \u00b12% Spec")
    axc.legend(loc="upper right")
    axp.set_xlabel("Furnace Temperature $\\sigma$  (\u00b0C)")
    axp.set_ylabel("Predicted Out-of-Spec  (ppm)")
    _panel_tag(axc, "(a)")
    _panel_tag(axp, "(b)")
    fig.suptitle("Value of Furnace Temperature Control \u2014 "
                 f"{environment.capitalize()}, {temp_c:.0f} \u00b0C, "
                 f"{soak_min:.0f} min Soak",
                 fontsize=13.5, y=1.01)
    fig.tight_layout()
    _save(fig, path)

def fig_oed(path):
    """
    Fig 10 -- What the growing oxide does to dopants underneath it.

    Left: the interstitial supersaturation a growing oxide injects, against
    oxidation time, with Antoniadis and Moskowitz Table I overlaid. The
    dashed curve is the same calculation with the Massoud thin-oxide term
    switched off, which is what shows that the correction of Fig 03 is
    load-bearing here: eq 15 takes the square root of the growth rate, so
    underpredicting thin-oxide growth carries straight into the point defect
    physics.

    Right: the consequence for four dopants. Phosphorus, boron and arsenic
    diffuse by interstitials and are swept up by the injection; antimony
    diffuses by vacancies, which the excess interstitials consume, so it is
    retarded instead. The sign flip at unity is the whole point.
    """
    import oed

    fig, (axl, axr) = plt.subplots(1, 2, figsize=(9.9, 4.3))

    t_line = np.linspace(2.0, 60.0, 40)
    T = 1000.0
    s_m = [oed.average_supersaturation(t, T, use_massoud=True)
           for t in t_line]
    s_d = [oed.average_supersaturation(t, T, use_massoud=False)
           for t in t_line]
    axl.plot(t_line, s_m, color=ENV_COLOR["dry"], lw=2,
             label="This model, with Massoud term")
    axl.plot(t_line, s_d, "--", color="0.45", lw=1.6,
             label="Deal–Grove growth rate only")
    pts = [(t, ci) for t, _, ci in oed.TABLE_I[("phosphorus", 1000.0)]]
    axl.plot([p[0] for p in pts], [p[1] for p in pts], "o", ms=6.5,
             mfc="white", mec="0.1", mew=1.4, ls="none", zorder=5,
             label="Antoniadis & Moskowitz, Table I")
    axl.set_xlabel("Oxidation Time  (min)")
    axl.set_ylabel(r"$\langle C_I \rangle / C_I^*$")
    axl.set_title("Interstitial Supersaturation, Dry 1000 °C")
    axl.set_ylim(0.0, 18.0)
    axl.legend(loc="lower left")
    axl.text(0.97, 0.94,
             "eq 15:  $C_I/C_I^*$ = 1 + $(K_I/C_I^*)(dX/dt)^{1/2}$",
             transform=axl.transAxes, ha="right", va="top", fontsize=8.2,
             bbox=dict(boxstyle="round", fc="white", alpha=0.85))

    order = [("phosphorus", 1000.0, "#1f77b4"),
             ("boron", 1000.0, "#d95f02"),
             ("arsenic", 1090.0, "#7b3294"),
             ("antimony", 1100.0, "#2ca02c")]
    tt = np.linspace(5.0, 60.0, 20)
    for sp, T_sp, col in order:
        vals = [oed.average_enhancement(sp, t, T_sp) for t in tt]
        axr.plot(tt, vals, color=col, lw=2,
                 label=f"{sp.capitalize()} ({T_sp:.0f} °C, "
                       f"$f_I$ = {oed.F_I_AM82[sp]:.3f})")
        meas = [(t, d) for t, d, _ in oed.TABLE_I[(sp, T_sp)]]
        axr.plot([m[0] for m in meas], [m[1] for m in meas], "o", ms=5.0,
                 mfc="white", mec=col, mew=1.2, ls="none", zorder=5)
    axr.axhline(1.0, color="0.35", lw=1.1, ls="-.")
    axr.text(58.0, 1.06, "no effect", ha="right", fontsize=8.2,
             color="0.35")
    axr.text(58.0, 0.62, "retarded", ha="right", fontsize=8.2,
             color="0.35")
    axr.set_xlabel("Oxidation Time  (min)")
    axr.set_ylabel(r"$\langle D_A \rangle / D_A^*$")
    axr.set_title("Dopant Diffusivity Under a Growing Oxide")
    axr.set_yscale("log")
    axr.set_ylim(0.3, 12.0)
    axr.legend(loc="upper right", fontsize=8.0)
    _panel_tag(axl, "(a)")
    _panel_tag(axr, "(b)")
    fig.suptitle("Oxidation-Enhanced and Oxidation-Retarded Diffusion",
                 fontsize=13.5, y=1.01)
    fig.tight_layout()
    _save(fig, path)


def fig_orientation_and_consumption(path):
    """
    Fig 11 -- Two consequences of the interface being a reaction site rather
    than a coating.

    Left: growth on the three orientations eq 6.20 covers. The spread is
    largest early, while the interface reaction is rate limiting, and closes
    as the oxide thickens and diffusion through it takes over, because only
    B/A carries the orientation.

    Right: where the silicon goes. Oxidation consumes substrate, so 44
    percent of the final film sits below the original surface. The shaded
    band is the silicon eaten, which is what sets step height at a mask edge
    and how much of a doped layer is swallowed.
    """
    fig, (axl, axr) = plt.subplots(1, 2, figsize=(9.9, 4.3))

    t = np.linspace(0.0, 300.0, 400)
    for orient, shade, ls in (("111", "#08519c", "-"),
                              ("110", "#7b3294", "--"),
                              ("100", "#d95f02", "-")):
        B, BA, A = rate_constants(1000.0, "dry", orientation=orient)
        axl.plot(t, dg_thickness_analytic(t, B, A) / A_TO_UM, color=shade,
                 lw=2, ls=ls, label=f"({orient})   B/A = {BA:.4g} µm/min")
    axl.set_xlabel("Oxidation Time  (min)")
    axl.set_ylabel("Oxide Thickness  (Å)")
    axl.set_title("Crystal Orientation, Dry 1000 °C")
    axl.legend(loc="upper left")
    B1, BA1, _ = rate_constants(1000.0, "dry", orientation="111")
    _, BA0, _ = rate_constants(1000.0, "dry", orientation="100")
    axl.text(0.97, 0.06,
             f"eq 6.20:  $(B/A)_{{111}}$ = 1.68 $(B/A)_{{100}}$\n"
             f"ratio here {BA1 / BA0:.2f}",
             transform=axl.transAxes, ha="right", va="bottom", fontsize=8.2,
             bbox=dict(boxstyle="round", fc="white", alpha=0.85))

    x_ox = np.linspace(0.0, 1.0, 200)
    eaten, above = silicon_consumed_um(x_ox)
    axr.fill_between(x_ox * 1e3, 0.0, -eaten * 1e3, color="#cfe3f5",
                     label="Silicon consumed")
    axr.fill_between(x_ox * 1e3, 0.0, above * 1e3, color="#f5dfc9",
                     label="Oxide above original surface")
    axr.plot(x_ox * 1e3, -eaten * 1e3, color="#08519c", lw=1.6)
    axr.plot(x_ox * 1e3, above * 1e3, color="#d95f02", lw=1.6)
    axr.axhline(0.0, color="0.2", lw=1.2)
    axr.text(0.97, 0.93,
             f"{SI_CONSUMED_FRACTION:.0%} below, "
             f"{1 - SI_CONSUMED_FRACTION:.0%} above\n"
             "(2.2× volume expansion, ICF chapter 6)",
             transform=axr.transAxes, ha="right", va="top", fontsize=8.2,
             bbox=dict(boxstyle="round", fc="white", alpha=0.85))
    axr.text(0.30, 0.50, "Original silicon surface",
             transform=axr.transAxes, fontsize=8.2, color="0.25",
             va="bottom",
             bbox=dict(boxstyle="round,pad=0.22", fc="white", alpha=0.8,
                       ec="none"))
    axr.set_xlabel("Oxide Grown  (nm)")
    axr.set_ylabel("Position vs Original Surface  (nm)")
    axr.set_title("Where the Silicon Goes")
    axr.legend(loc="lower left", fontsize=8.5)
    _panel_tag(axl, "(a)")
    _panel_tag(axr, "(b)")
    fig.suptitle("Orientation Dependence and Substrate Consumption",
                 fontsize=13.5, y=1.01)
    fig.tight_layout()
    _save(fig, path)


# ----------------------------------------------------------------------------
# Section 9 -- Main Report
# ----------------------------------------------------------------------------

def main(outdir="."):
    line = "-" * 72                    
    print(line)
    print("EXTENDED DEAL-GROVE THERMAL OXIDATION MODEL -- ANALYSIS REPORT")
    print(line)

    # Define one nominal process and reuse it throughout the report.
    # Nominal process: wet, 1000 C, (100), 1 atm, 150 min soak
    temp_c, env, soak = 1000.0, "wet", 150.0
    B, BA, A = rate_constants(temp_c, env)
    print(f"\n[1] Nominal conditions: {env} O2/H2O, {temp_c:.0f} degC, "
          f"(100), 1 atm, {soak:.0f} min soak")
    print(f"    B = {B:.4g} um^2/min | B/A = {BA:.4g} um/min | "
          f"A = {A:.3f} um | transition time A^2/4B = {A**2/4/B:.1f} min")
    x_nom = dg_thickness_analytic(soak, B, A)
    print(f"    Closed-form final thickness: {x_nom:.4f} um "
          f"({x_nom / A_TO_UM:.0f} A)")

    print("\n[2] Self-tests (numerics + physics sanity):")
    run_self_tests()

    print("[3] Inverse (recipe) solver:")
    t_req = dg_time_for_thickness(0.300, B, A)
    print(f"    Wet {temp_c:.0f} degC, target 3000 A  ->  soak "
          f"{t_req:.1f} min (analytic)")
    t_thin = time_for_thickness_numeric(150.0 * A_TO_UM, 900.0, "dry")
    t_thin_dg = dg_time_for_thickness(150.0 * A_TO_UM,
                                      *rate_constants(900.0, "dry")[::2])
    print(f"    Dry 900 degC, target 150 A   ->  {t_thin:.1f} min with "
          f"Massoud vs {t_thin_dg:.1f} min pure DG "
          f"(DG overestimates time {t_thin_dg / t_thin:.1f}x)")

    print("\n[4] Full furnace recipe (push/ramp/soak/anneal/ramp-down/pull):")
    res = simulate_recipe(default_recipe(soak_min=soak, soak_temp_c=temp_c))
    for seg, g, d in zip(res["segments"], res["seg_growth_um"],
                         res["seg_dt_cm2"]):
        print(f"    {seg.name:<10s} {seg.duration_min:6.0f} min  "
              f"{seg.temp_start_c:5.0f}->{seg.temp_end_c:<5.0f} degC  "
              f"{seg.ambient:<6s}  growth {g * 1e3:7.2f} nm   "
              f"Dt {d:.2e} cm^2")
    print(f"    Recipe final thickness: {res['final_um']:.4f} um vs "
          f"soak-only {x_nom:.4f} um "
          f"(ramp steps add {(res['final_um'] - x_nom) * 1e4:+.0f} A)")
    eaten, proud = silicon_consumed_um(res["final_um"])
    print(f"    Silicon consumed: {eaten * 1e3:.0f} nm eaten, "
          f"{proud * 1e3:.0f} nm standing above the original surface "
          f"({SI_CONSUMED_FRACTION:.0%} / {1 - SI_CONSUMED_FRACTION:.0%} "
          f"split, ICF chapter 6)")
    dt = res["dt_total_cm2"]
    soak_dt = res["seg_dt_cm2"][2]
    print(f"    Boron thermal budget: Dt = {dt:.3e} cm^2, "
          f"sqrt(Dt) = {np.sqrt(dt) * 1e7:.0f} nm "
          f"(soak alone: {100 * soak_dt / dt:.0f}%; ramps/anneal add "
          f"{100 * (1 - soak_dt / dt):.0f}% with little growth)")

    print("\n[5] Monte Carlo process capability (n = 20,000, spec +/-2%):")
    # Three thicknesses appear above and they answer different questions.
    # The capability analysis uses the recipe one, because that is the wafer
    # that leaves the furnace.
    x_soak_only = float(dg_thickness_analytic(soak, B, A))
    x_soak_native = float(dg_thickness_analytic(
        soak, B, A, x_init_um=VariationModel().native_mean_a * A_TO_UM))
    print(f"    Nominal thickness depends on what is counted: "
          f"{x_soak_only / A_TO_UM:.0f} A for the bare-wafer soak alone, "
          f"{x_soak_native / A_TO_UM:.0f} A adding a "
          f"{VariationModel().native_mean_a:.0f} A native oxide, "
          f"{res['final_um'] / A_TO_UM:.0f} A for the full recipe. The spec "
          f"is set on the last of these.")
    scenarios = [
        ("Baseline tool", VariationModel(), 1),
        ("+ Pressure feed-forward", VariationModel(sigma_pressure_frac=0.001), 2),
        ("+ Tight T control (0.5 degC)", VariationModel(sigma_temp_c=0.5,
                                                    sigma_pressure_frac=0.001), 3),
    ]
    target = res["final_um"]
    mc_runs = []
    for name, var, seed in scenarios:
        s = recipe_monte_carlo(20000, soak, temp_c, variation=var, seed=seed)
        cap = capability(s, target)
        mc_runs.append((name, s / A_TO_UM, cap))
        print(f"    {name:<30s} mean {cap['mean'] / A_TO_UM:7.0f} A  "
              f"sigma {cap['sigma'] / A_TO_UM:5.1f} A  "
              f"Cp {cap['cp']:.2f}  Cpk {cap['cpk']:.2f}  "
              f"est. {cap['ppm_normal']:7.0f} ppm OOS")

    print("\n[6] Sensitivity (thickness shift per +1-sigma input move):")
    _, deltas = sensitivity_tornado(soak, temp_c, env,
                                    variation=scenarios[0][1])
    for k, v in sorted(deltas.items(), key=lambda kv: -abs(kv[1])):
        print(f"    {k:<24s} {v:+7.1f} A")

    print("\n[7] Writing figures...")
    os.makedirs(outdir, exist_ok=True)
    fig_arrhenius(f"{outdir}/fig01_arrhenius_rate_constants.png")
    fig_kinetics_validation(f"{outdir}/fig02_kinetics_and_validation.png")
    fig_thin_oxide(f"{outdir}/fig03_thin_oxide_massoud.png")
    fig_recipe(f"{outdir}/fig04_furnace_recipe.png", res)
    fig_monte_carlo(f"{outdir}/fig05_monte_carlo_cpk.png",
                    mc_runs, target / A_TO_UM)
    fig_tornado(f"{outdir}/fig06_sensitivity_tornado.png", deltas)
    fig_design_chart(f"{outdir}/fig07_design_chart.png")
    fig_recipe_design_map(f"{outdir}/fig08_recipe_design_map.png")
    fig_cpk_vs_control(f"{outdir}/fig09_cpk_vs_temperature_control.png",
                       soak, temp_c, env, target)
    fig_oed(f"{outdir}/fig10_oxidation_enhanced_diffusion.png")
    fig_orientation_and_consumption(
        f"{outdir}/fig11_orientation_and_consumption.png")
    print("    11 figures saved.")
    print(line)

if __name__ == "__main__":
    main(outdir=str(HERE / "figures"))