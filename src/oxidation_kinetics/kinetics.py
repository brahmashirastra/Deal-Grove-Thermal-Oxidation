"""Deal-Grove rate constants (ICF Table 6-1), orientation and pressure scaling, closed forms. Moved from the v1
module `deal_grove_oxidation.py` in O1 without changes to any number (see PROVENANCE.md). Since O3 the numbers live in
`data/oxidation_dg.yaml` and `data/massoud.yaml`; the v1 dicts below are built from those files, and `rate_constants`
selects a named set (`dg_set`)."""
from __future__ import annotations

import numpy as np

from . import paramdata
from .constants import C_TO_K, K_B
from .errors import ExtrapolationWarning, RefusalError  # noqa: F401  (re-exported)

#
#----------------------------------------------------------------------------
# Section 1 - Constants and Rate-Constant Model
#----------------------------------------------------------------------------

A_TO_UM = 1.0e-4            # Angstrom to micrometer

# Arrhenius parameters for (111) Si at 1 atm.
# Source: Plummer and Griffin, Integrated Circuit Fabrication, Table 6-1
#, transcribed. The table prints, verbatim:
#     Dry O2 : B/A = 1.04e5 exp(-2.0 eV / kT),  B = 12.87 exp(-1.23 eV / kT)
#     H2O    : B/A = 2.95e6 exp(-2.05 eV / kT), B = 7.0 exp(-0.78 eV / kT)
# with the caption "Deal-Grove (111) oxidation kinetics at 1 atmosphere.
# For (100) silicon, the B/A values should be divided by 1.68."
# B is in um^2/min; B/A is in um/min; activation energy is in eV.
ARRHENIUS = {env: {k: paramdata.dg_set(env, "icf")[k] for k in ("B0", "EaB", "BA0", "EaBA")}
             for env in ("dry", "wet")}   # data/oxidation_dg.yaml, set icf

# Table 6-1 carries a limitation that this model inherits: for wet
# oxidation below about 900 C the linear constant is roughly twice, and the
# parabolic constant roughly half, what the table gives, reaching a factor of
# two by 750 C. The book ignores the break for simplicity and notes that
# modern simulators do not. Growth below this temperature in a wet ambient is
# therefore extrapolation, and simulate_recipe warns once when a recipe
# crosses it.
WET_TABLE_VALID_MIN_C = paramdata.dg_set("wet", "icf")["valid_min_c"]

# Why wet >> dry: the oxidant's equilibrium solubility C* in SiO2 at 1000 C
# is ~3e19 cm^-3 for H2O vs ~5.2e16 cm^-3 for O2 (Deal & Grove 1965);
# this is a ~600x ratio. B scales with C*, and the wet Ea is lower as well.

# Orientation dependence of the linear rate constant, ICF eq 6.20:
#     (B/A)_111 = 1.4 (B/A)_110 = 1.68 (B/A)_100
# so the factors below are B/A relative to (111). Only B/A carries the
# orientation, because it is the interface reaction that sees the available
# bond density; B is diffusion through existing oxide and does not.
_OR = paramdata.load("oxidation_dg")["orientation"]
ORIENTATION_FACTOR = {"111": 1.0, "110": 1.0 / _OR["ratio_111_over_110"], "100": 1.0 / _OR["ratio_111_over_100"]}

# Pressure dependence, ICF eqs 6.18 and 6.19:
#     H2O : B/A = (B/A)_1atm * P,      B = B_1atm * P
#     O2  : B/A = (B/A)_1atm * P^n,    B = B_1atm * P,   n = 0.7 to 0.8
# Both are Henry's law on the oxidant solubility, with the dry linear term
# empirically sublinear. Lie, Razouk and Deal (1982) measured about 0.7.
DRY_PRESSURE_EXPONENT = paramdata.load("oxidation_dg")["pressure"]["dry_BA_exponent"]   # D-7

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
_C2 = paramdata.load("massoud")["table_I_C2"]
MASSOUD = {o: {"C2_0_A_min": _C2[o]["C2_0"], "Ea_C2": _C2[o]["EaC2"], "L2_um": _C2[o]["L2"] * 1.0e-4}
           for o in ("100", "111")}   # data/massoud.yaml; (110) is stored there but refused until tested (O4)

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

def rate_constants(temp_c, environment: str, orientation: str = "100", pressure_atm = 1.0, dg_set: str = "icf",
                   params: dict | None = None):
    """
    Return B, B/A, A for the given conditions.
    B     : parabolic rate constant, um^2/min (oxidant diffusion through oxide)
    B/A   : linear rate constant, um/min (Si/SiO2 interface reaction)
    A     : B / (B/A), um; ~2x the linear->parabolic transition thickness

    Vectorized: temp_c and pressure_atm may be numpy arrays for Monte Carlo.

    dg_set (O3) names the parameter set: dry `icf` (default) | `pdg2000` | `massoud_1985` | `massoud_1985_fit`;
    wet `icf` (default) | `pdg2000_h2o` | `pdg2000_wet_o2`. The Massoud sets are dry, 1 atm, 800-1000 C, and carry
    their own orientation data; outside that they refuse (no extrapolation).

    params (R1 uncertainty only): {B0, EaB, BA0, EaBA} in um^2/min, um/min and eV replacing the named Deal-Grove set's
    values, so uncertainty.py can perturb one parameter at a time; the set name is still checked.
    """
    env = environment.lower()
    if env not in ARRHENIUS:
         raise ValueError(f"Environment must be 'dry' or 'wet', got {environment!r}")
    if dg_set in MASSOUD_DG_SETS:
        if env != "dry":
            raise RefusalError(f"{dg_set!r} is a dry O2 set; wet steps use a wet set (icf, pdg2000_h2o, pdg2000_wet_o2)")
        if not np.all(np.isclose(pressure_atm, 1.0)):
            raise RefusalError(f"{dg_set!r} B, B/A are 1 atm measurements (C-23); use a Deal-Grove set away from 1 atm")
        B, BA = massoud_B_BA(temp_c, orientation, dg_set)
        B, BA = np.asarray(B, float), np.asarray(BA, float)
        return B, BA, B / BA
    if orientation not in ORIENTATION_FACTOR:
        raise ValueError(f"Orientation must be one of {sorted(ORIENTATION_FACTOR)}, "
                         f"got {orientation!r}. Eq 6.20 gives the (111), (110) "
                         f"and (100) chain and nothing further.")
    p = ARRHENIUS[env] if dg_set == "icf" else paramdata.dg_set(env, dg_set)
    if params is not None:
        p = {**p, **params}
    tc = np.asarray(temp_c, dtype=float)
    if np.any(tc < DG_RANGE_C[0] - 1e-9) or np.any(tc > DG_RANGE_C[1] + 1e-9):
        raise RefusalError(f"Deal-Grove sets are measured over {DG_RANGE_C[0]:g}-{DG_RANGE_C[1]:g} C only; "
                           f"got {temp_c} C (no extrapolation; silicon melts at 1414 C)")
    temp_k = tc + C_TO_K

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

# Temperature range the Deal-Grove sets may be used over: dealgrove1965 grew its dry and wet
# oxides over 700-1200 C (p.3773, text). Wet below 900 C stays an allowed, flagged
# extrapolation (WET_TABLE_VALID_MIN_C, C-04); outside 700-1200 C every set refuses.
DG_RANGE_C = (700.0, 1200.0)

MASSOUD_DG_SETS = ("massoud_1985", "massoud_1985_fit")


def massoud_B_BA(temp_c, orientation="100", dg_set="massoud_1985"):
    """Massoud's own dry B (um^2/min) and B/A (um/min), (O3; data/massoud.yaml).

    massoud_1985: Table III nodes (massoud1985a_kinetics p.1750), ln B and ln(B/A) linear in 1/T between nodes
    (Vol I's interpolation rule, decision D-4). massoud_1985_fit: the printed Arrhenius fits (p.1751), the
    T <= 1000 C branch inside the valid range. Both refuse outside 800-1000 C and orientations without data.
    """
    data = paramdata.load("massoud")
    lo, hi = data["range_c"]
    tc = np.asarray(temp_c, dtype=float)
    if np.any(tc < lo - 1e-9) or np.any(tc > hi + 1e-9):
        raise RefusalError(f"{dg_set!r} is measured over {lo:g}-{hi:g} C only; got {temp_c} C (no extrapolation)")
    if orientation == "110":
        raise RefusalError(f"orientation (110) is refused for {dg_set!r} until tested (spec O4); supported: 100, 111")
    temp_k = tc + C_TO_K
    if dg_set == "massoud_1985":
        nodes = data["table_III"]["nodes"].get(orientation)
        if nodes is None:
            raise RefusalError(f"no Table III nodes for orientation {orientation!r}; supported: 100, 111")
        ts = sorted(nodes)
        inv = [1.0 / (float(t) + C_TO_K) for t in ts][::-1]           # increasing 1/T
        lnB = [np.log(nodes[t][0]) for t in ts][::-1]
        lnBA = [np.log(nodes[t][1]) for t in ts][::-1]
        B_A2 = np.exp(np.interp(1.0 / temp_k, inv, lnB))
        BA_A = np.exp(np.interp(1.0 / temp_k, inv, lnBA))
    elif dg_set == "massoud_1985_fit":
        fit = data["fit_1985"].get(orientation)
        if fit is None:
            raise RefusalError(f"massoud_1985_fit is printed for (100) only in the registry; got {orientation!r}")
        lo_b, hi_b = fit["lt1000"], fit["gt1000"]
        use_hi = tc > 1000.0
        B_A2 = np.where(use_hi, arrhenius(hi_b["B0"], hi_b["EaB"], temp_k), arrhenius(lo_b["B0"], lo_b["EaB"], temp_k))
        BA_A = np.where(use_hi, arrhenius(hi_b["BA0"], hi_b["EaBA"], temp_k),
                        arrhenius(lo_b["BA0"], lo_b["EaBA"], temp_k))
    else:
        raise ValueError(f"unknown Massoud set {dg_set!r}; registered: {', '.join(MASSOUD_DG_SETS)}")
    return B_A2 * A_TO_UM ** 2, BA_A * A_TO_UM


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
