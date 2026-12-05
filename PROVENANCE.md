# Provenance

Traces every constant and equation in the package `src/oxidation_kinetics/` (v1: `deal_grove_oxidation.py`; module map in specs/O1) to its
source. Where the model needs a value that no source supplies, that is said
here and no code uses it.

Unqualified equation, table and figure numbers cite Plummer and Griffin,
*Integrated Circuit Fabrication: Science and Technology* (ICF).

This file follows the one in the ion implantation project, and the two share
sources. Where a quantity appears in both, they are required to agree; see
Cross-project alignment.

## Sources

1. ICF chapters 6 and 7. Chapter 6 is the oxidation source; chapter 7
   supplies the boron diffusivity used for the thermal budget.
2. B. E. Deal and A. S. Grove, "General Relationship for the Thermal
   Oxidation of Silicon," J. Appl. Phys. 36, 3770 (1965). The original
   linear-parabolic derivation. ICF section 6.2 reproduces it as eqs 6.3 to
   6.11, which is the form implemented.
3. H. Z. Massoud, J. D. Plummer and E. A. Irene, "Thermal Oxidation of
   Silicon in Dry Oxygen: Growth-Rate Enhancement in the Thin Regime, I,"
   J. Electrochem. Soc. 132, 2685 (1985). Table I coefficients.
4. L. N. Lie, R. R. Razouk and B. E. Deal, "High Pressure Oxidation of
   Silicon in Dry Oxygen," J. Electrochem. Soc. 129, 2828 (1982). The dry
   pressure exponent, also given as a range by ICF eq 6.19.
5. D. A. Antoniadis and I. Moskowitz, "Diffusion of substitutional
   impurities in silicon at short oxidation times: an insight into point
   defect kinetics," J. Appl. Phys. 53, 6788 (1982). Source of the
   interstitial supersaturation against growth rate, the
   vacancy recombination kinetics, the fractional interstitialcy per
   element, and the Table I validation data. Consumed by `oed.py`.
6. ICF chapter 3, for the charged point defect populations, eqs 3.8 to 3.13.
   See the doping-effect entry under Known limits for why no code uses it.

## Ledger

| Item | Source | Verified against |
| --- | --- | --- |
| Deal-Grove linear-parabolic form, x^2 + Ax = B(t + tau) | Eqs 6.9 and 6.10 | The closed form implemented is eq 6.11 exactly, and tau = (x_i^2 + A x_i)/B is eq 6.10 rearranged |
| Closed-form solution x(t) | Eq 6.11 | Confirmed as the positive root of eq 6.9; numerical integration matches it to 2.6e-15 um dry and 2.8e-10 um wet |
| Rate constants B and B/A, wet and dry | Table 6-1, transcribed | All eight numbers match: dry B/A = 1.04e5 exp(-2.0/kT), B = 12.87 exp(-1.23/kT); wet B/A = 2.95e6 exp(-2.05/kT), B = 7.0 exp(-0.78/kT). The table states (111) at 1 atmosphere |
| Orientation factor | Eq 6.20: (B/A)_111 = 1.4 (B/A)_110 = 1.68 (B/A)_100 | Both ratios reproduced exactly (self-test 9). The Table 6-1 caption prints the 1.68 figure independently |
| Pressure scaling | Eqs 6.18 and 6.19. Wet: B and B/A both linear in P. Dry: B linear, B/A as P^n with n about 0.7 to 0.8 | Implemented with n = 0.75. Lie, Razouk and Deal measured about 0.7 |
| Thin-oxide enhancement, dX/dt += C2 exp(-X/L2) | Massoud Table I, transcribed. ICF prints the same model as eqs 6.15 and 6.16 with its own coefficients | Two independent printings agree: the (100) prefactor 6.57e10 A/min is 6.57e6 um/min against ICF's 6.5e6, about 1 percent, at the same 2.37 eV, with decay lengths 69 A and 70 A |
| Dropping the Massoud C1 term | Massoud section III states the initial-phase term costs under 5 percent in the fit | ICF eq 6.15 also carries a single exponential |
| Ramp duration as a variance source | Construction, not a source | Included so the variance budget is complete. It is the smallest term in the tornado at 0.8 A per minute of ramp jitter, against 60 A for 1.5 C of furnace error, which answers whether ramp rate needs controlling |
| Silicon consumed per unit oxide, 0.44 | N(SiO2)/N(Si) = 2.2e22/5.0e22. ICF chapter 6 states the same as a 2.2 times volume expansion, drawn in figure 6.4 | The 44/56 split about the original surface, reported per recipe and checked in self-test 11 |
| Oxidant solubilities, about 3e19 for H2O and 5e16 for O2 | ICF chapter 6 | Carried as commentary on why wet exceeds dry; no code consumes them |
| Boron intrinsic diffusivity, D0 = 1.0 cm^2/s, Ea = 3.5 eV | Table 7.2. Table 7.3 resolves the same value into 0.05 neutral plus 0.95 singly positive, both at 3.5 eV | Sums to the Table 7.2 fit exactly. See Cross-project alignment |
| Boltzmann constant 8.617333e-5 eV/K, kelvin as Celsius plus 273.15 | Exact values | This model reproduces no printed arithmetic, so it does not adopt the rounded convention the implantation project inherits from ICF's worked examples |

## Cross-project alignment

The ion implantation project and this one share ICF as their primary source
and are coupled through oxidation-enhanced diffusion. Any
quantity appearing in both must therefore agree.

**Boron intrinsic diffusivity, resolved.** This model previously used
D0 = 0.037 + 0.76 = 0.797 cm^2/s at 3.46 eV, from an older printing of the
Fair-derived table. The implantation project uses D0 = 1.0 at 3.5 eV, taken
from ICF Table 7.2 and verified against the page. The two differ by 10
percent in D at 1200 C rising to 24 percent at 800 C. This model now uses the
ICF pair. Nothing in the oxidation physics depends on it; the change moves
the reported thermal budget by a few percent and makes the two projects
consistent.

## Known limits

Each follows from what the sources print rather than from an oversight.

**Wet oxidation below about 900 C is extrapolation.** ICF notes a break in
the Table 6-1 slopes: below roughly 900 C the wet linear constant is about
twice, and the parabolic constant about half, what the table gives, reaching
a factor of two by 750 C. ICF ignores it for simplicity and notes that modern
simulators do not. `WET_TABLE_VALID_MIN_C` holds the boundary.

**The thin-oxide term is fixed at 1 atmosphere.** Massoud's coefficients are
1 atm measurements, and eq 6.19 notes the thin regime has its own nonlinear
pressure dependence that none of the sources quantifies. Rather than mix a
pressure-scaled Deal-Grove term with an unscaled thin-oxide one, the model
refuses `use_massoud` away from 1 atm.

**No substrate doping effect.** Eq 6.21 prints the correction,

    (B/A)_doping = (B/A)_intrinsic (1 + 2.6e3 exp(-1.1 eV / kT)(V*/V*_i - 1))

and it needs V*/V*_i, the ratio of total vacancy concentration in the doped
region to the intrinsic value.

Chapter 3 supplies the form but not the numbers. Eqs 3.11 to 3.13 give each charged vacancy population
against carrier concentration,

    C_V-  = (n/n_i)   C_V0 exp(-(E_V- - E_i)/kT)
    C_V+  = (p/n_i)   C_V0 exp(-(E_i - E_V+)/kT)
    C_V=  = (n/n_i)^2 C_V0 exp(-(E_V- - E_i)/kT) exp(-(E_V= - E_i)/kT)

so summing them over charge states gives V*/V*_i directly, with the same
(n/n_i) structure the diffusivity model already uses. What is missing is the
three vacancy energy levels E_V-, E_V+ and E_V= relative to E_i. Figure 3.11
shows them, but as an unlabelled schematic band diagram with no values, and
Sze section 3.2 explains why: the equilibrium point defect concentrations have never
been measured directly at process temperature, and the usual estimates come
from fitting diffusion data. ICF itself uses eq 6.21 only qualitatively, saying the model "would predict a significantly larger B/A value"
without evaluating it.

So what is missing is three numbers rather than an equation, and they may
not exist in a form the book intends to be read off.

**No stress or two-dimensional growth.** Section 6.8 prints
stress-dependent reaction and diffusion rates as eqs 6.23 to 6.25, but
applying them means solving a two-dimensional viscoelastic problem on a
shaped structure. That is a finite-element undertaking, not a parameter.

**Oxidation-enhanced diffusion**, in `oed.py`. ICF supplies every part of it
except one:

    D_A_eff = D_A* (f_I C_I/C_I* + f_V C_V/C_V*)        eq 7.52
    C_I C_V = C_I* C_V*                                 eq 7.60, chapter 7
    f_I and f_V per species                             Table 7.4

Eq 7.60 states that interstitials and vacancies hold their equilibrium
product whenever either is perturbed, so a vacancy undersaturation is exactly
the inverse of the interstitial supersaturation. Writing S for C_I/C_I*, eq
7.52 collapses to

    D_A_eff = D_A* (f_I S + f_V / S)

which needs only S. Every other quantity is printed and the implantation
project already carries Table 7.4.

S itself is the missing part: the interstitial supersaturation a growing
oxide injects, as a function of how fast it is growing. Chapter 7 states that
a surface oxidation raises C_I and section 6.7 describes the injection, but
neither gives a magnitude.

## Oxidation-enhanced diffusion

Antoniadis and Moskowitz, J. Appl. Phys. 53, 6788 (1982), supplies it and
more. `oed.py` implements it.

| Item | Source | Verified against |
| --- | --- | --- |
| Dual interstitialcy-vacancy mechanism, D_A/D*_A = f_I (C_I/C*_I) + (1 - f_I)(C_V/C*_V) | AM82 eqs 1 and 3 | The same relation ICF prints as eq 7.52 |
| Interstitial supersaturation from growth rate, C_I/C*_I = 1 + (K_I/C*_I)(dX/dt)^0.5 | AM82 eq 15, with the exponent fitted in appendix A | Returns exactly 1 at zero growth (self-test 1) |
| K_I/C*_I = 301.1, 56.3 and 45.8 (min/um)^0.5 at 1000, 1090 and 1100 C | AM82 eq 5a | Printed at three temperatures with no temperature dependence given, so `oed.py` refuses any other temperature rather than interpolating |
| Time-averaged supersaturation | AM82 eq 5a | Reproduces AM82 Table I to 13 percent worst case across four elements and 5 to 60 minutes (self-test 2) |
| Vacancy response, d(C_V/C*_V)/dt = (1/tau_V)[1 - (C_I/C*_I)(C_V/C*_V)] | AM82 eq 14 with tau_V from Table III | Starts at equilibrium, falls under the interstitial excess, and stays above the ICF eq 7.60 steady state, which is the lag the paper's section III B argues for (self-test 3) |
| Fractional interstitialcy f_I | AM82 Table III | Enhancement for phosphorus, boron and arsenic, retardation for antimony, which is the paper's central result (self-test 4). Table I diffusivities reproduced to 28 percent worst case (self-test 5) |

**The thin-oxide correction is load-bearing here.** AM82 took its growth rates
from measured curves for oxidations under 60 minutes, exactly the regime where
Deal-Grove alone underpredicts. Since eq 15 takes the square root of the rate,
that error carries through: reproducing Table I lands within 13 percent with
the Massoud term and 40 percent without it. Two independently sourced parts of
this project check each other there.

**f_I disagrees between sources and they are not mixed.** AM82 Table III gives
0.30 for boron and 0.38 for phosphorus; ICF Table 7.4 gives 1.0 for both.
Arsenic and antimony broadly agree, 0.35 against 0.4 and 0.015 against 0.02.
ICF is the later assessment and modern work does treat boron and phosphorus as
nearly pure interstitial diffusers. But AM82's f_I and its K_I/C*_I were
extracted together from one set of experiments, so `oed.py` uses AM82
throughout rather than combining one source's f_I with another's
supersaturation. Self-test 6 asserts the disagreement, so a later edit cannot
silently reconcile them.

**Where this leaves the coupling.** `oed.py` turns an oxide growth rate into a
dopant diffusivity ratio. The ion implantation project's solvers take a
diffusivity. Joining them is now a matter of passing one number between two
projects, with no unsourced physics in between.

**No electrical interface characterization.** Section 6.9 and Table 6-2
cover fixed, mobile, trapped and interface charge. Sourced but not
implemented, being a different kind of model from growth kinetics.

**No chlorine chemistry, no LOCOS geometry, no deposited oxides.**

## Statistics

The Monte Carlo and capability analysis are standard methods rather than
sourced physics, and are documented in the module. Two properties bound how the numbers
should be read.

The tornado and the Monte Carlo are independent analyses of the same
variance, and self-test 10 requires their root-sum-square to agree within 3
percent; it currently agrees to better than 1. That is also the check that
the response is locally linear, which is what makes the tornado readable as a
variance budget.

Cp and Cpk separate only when the tool is off-centre. With every input drawn
on its nominal the process is centred by construction and they differ by
0.003 or less, which is why the three headline scenarios all show Cpk tracking Cp.
`VariationModel.bias_temp_c` adds a systematic offset, zero by default, and
self-test 13 requires that a 2 C bias drop Cpk from 0.64 to 0.29 while
leaving Cp at 0.64. That is the distinction the two numbers exist to carry:
Cp measures spread against the spec, Cpk measures spread and centring
together, so a difference between them diagnoses aim rather than
variability.

## Recipes as data (O2)

The example recipe `examples/example_wet_1000C.yaml` carries the segment times of the
former built-in recipe (v1 `default_recipe`; Vol I ch01 example, "illustrative, not a
process-of-record"): a design choice, not a measured process. Its regression values
(0.7406 um final, 10.80 / 729.77 nm per step, 326 / 415 nm consumed / above, boron
(Dt) 1.436e-10 cm^2) are earlier runs of this code, quoted in Vol I ch02 and
reproduced in `tests/test_recipe.py` at tolerance class T2 (D-3). The parameter-set
registry (`src/oxidation_kinetics/parameter_sets.py`) names the source of every set
a recipe can select, and every `run_recipe` result repeats the set names, their
sources, the constants mode and the recipe hash in its provenance block.

## Parameter sets and thin oxide (O3-O5)

Every Deal-Grove and Massoud number the engine uses is in `src/oxidation_kinetics/data/`, one named set per source,
each with its source key and locator, its tcad-plan registry row and a status word: ICF Table 6-1 (plummer2023icf,
PDF p.264), PDG Table 6.2 (plummer2000vlsi, PDF p.300, per hour), Massoud Part I Table III and the p.1751 fits
(massoud1985a_kinetics), Massoud Part I Table I C2 and L2 (massoud1985b_part1), and the 1987 time-form constants
(massoud1987 Table I). The orientation ratios 1.68 / 1.4 are ICF eq. 6.20; the dry pressure exponent 0.75 is a design
choice inside ICF's 0.7-0.8 (D-7). The O4 thickness rows (59.6 / 69.6 / 59.2 / 49.1 A, 4.915 / 2.475 nm and the F4 table)
are own calculations of tcad-plan `figures/src/massoud_pairing.py` and `F4_massoud.py`, labelled regression. The O5
points are eye-read from massoud1987 Fig. 5 (p.3420), +/-5 A, in `tests/data/massoud1987_fig5_eyeread.yaml`.

## OED and capability (O6-O7)

OED constants are in `src/oxidation_kinetics/data/oed.yaml`: AM82 (antoniadis1982) K_I/C_I* 301.1 / 56.3 / 45.8 (eq 5a,
p.6790, verified in print), f_I (Table III, p.6793, verified in print), tau_V 9.0e3 / 3.0e3 / 2.0e3 s (second-hand, via Vol I
ch02), growth-rate exponent 0.5 (Appendix A, second-hand); ICF Table 7.4 f_I as the comparison set `icf`. The legacy
Table I rows (worst 13 % supersaturation, 28 % diffusivity) are regressions under `icf_massoud`. Rerun under the
`massoud_1985` thin set (reported, not asserted; D-15): phosphorus 1000 C supersaturation column -3.9 / -8.5 / -9.8 /
-8.1 / -1.9 % at 5 / 10 / 20 / 30 / 60 min; 1090 and 1100 C are outside the Massoud range and refused. Capability numbers
are own calculations of tcad-plan `figures/src/F6_cpk.py` reproduced with its seeds; every sigma and spec limit is a
design choice (D-11).

## Export files (O8)

`structure.h5` follows Vol I ch01 tab:suite:h5 (schema 1.0, a design choice of the plan). The silicon consumed
fraction 0.44 is the ratio of molecular densities 2.2e22 / 5.0e22 that ICF chapter 6 states as a 2.2-times expansion
(plummer2023icf; second-hand in the constants registry). The substrate concentration and the export mesh are inputs and
design choices (D-16). The `oed_supersaturation` value uses the AM82 constants listed under O6. The example
`examples/example_dry_1000C_export.yaml` is illustrative, not a process-of-record.

## Machine-checked records (R1)

Every number above also has a record in `src/oxidation_kinetics/data/provenance.yaml` (source, page, table cell,
printed text and units, who read it on which page image, and the uncertainty the source states). Run
`python scripts/check_provenance.py --list` for the current pass and fail list; spec `specs/R1_rigor_layer.md`,
decision D-25. Where this file and a record disagree, the checker's failure list names the site.
