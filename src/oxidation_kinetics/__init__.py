"""
oxidation_kinetics
==================
(The v1 module docstring of `deal_grove_oxidation.py`, kept as the package overview in O1.)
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

__version__ = "2.0.0.dev0"

from . import paramdata  # noqa: F401,E402
from .constants import DEFAULT_MODE, MODES, get_mode  # noqa: F401,E402
from .errors import ExtrapolationWarning, RecipeSchemaError, RecipeValidationError, RefusalError  # noqa: F401,E402
from .recipe_io import load_recipe, recipe_hash, recipe_segments, run_recipe, validate_recipe  # noqa: F401,E402
