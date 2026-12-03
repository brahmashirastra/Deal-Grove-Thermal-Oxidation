# Model notes

These notes go deeper than the README. Every number here traces to `PROVENANCE.md`, a spec in `specs/`, a test, or
the report printed by `scripts/make_figures.py` (V5) or `scripts/legacy/deal_grove_oxidation.py` (v1 report). Unqualified
equation and table numbers cite Plummer and Griffin, *Integrated Circuit Fabrication* (ICF), Cambridge University
Press 2023.

## What the model does

The Deal-Grove part gives linear-parabolic growth from ICF eqs 6.9 to 6.11, with the Table 6-1 Arrhenius rate
constants for wet and dry ambients (set `icf`) or the PDG Table 6.2 rows (`pdg2000`, `pdg2000_h2o`,
`pdg2000_wet_o2`). Orientation follows eq 6.20, the full (111):(110):(100) chain. Pressure follows eqs 6.18 and 6.19:
both constants scale linearly with pressure in wet oxidation, and the dry linear constant scales sublinearly. The
package has the closed form x(t) and its exact inverse t(x), which recipe targeting uses.

Deal-Grove underpredicts dry growth in the first few tens of nanometres. The package adds the dominant Massoud term,
C2 exp(-x/L2), and integrates the rate with `scipy.integrate.solve_ivp`. To grow 150 Å of dry oxide at 900 °C, pure
Deal-Grove needs 98.0 min and the model with the term (thin set `icf_massoud`) needs 50.4 min, a factor of 1.9 (v1
report item 3). ICF prints the same model as eqs 6.15 and 6.16, with coefficients that agree with Massoud's Table I
to about 1 percent. There are four thin sets (`docs/parameter_sets.md`), and the isothermal API also has the 1987
time form.

A furnace recipe is a list of YAML steps; the example has a push, a dry ramp, a wet soak, an N₂ anneal, a ramp-down
and a pull. T(t) is piecewise linear and each step has its own ambient. The oxide thickness is the state of the ODE,
so it carries across changes of ambient.

Of the final film, 44 percent sits below the original surface and 56 percent above, from the 2.2× volume ratio of ICF
chapter 6. The thermal budget integrates the intrinsic boron diffusivity (ICF Table 7.2) over the recipe. In the
example recipe the ramps and the anneal add about 12 percent to the budget while they grow almost no oxide (v1 report
item 4).

The Monte Carlo varies furnace temperature, soak time, barometric pressure, native oxide and ramp duration over
20 000 runs. It has two scenarios, and every result names its scenario. Scenario A (whole recipe, ±2 percent of
0.7406 µm) gives a baseline Cpk of 0.64, 0.78 with pressure feed-forward and 1.90 when the temperature sigma is also
cut to 0.5 °C. Scenario B (isothermal soak, ±2.5 percent of 0.7381 µm) gives 0.47 at a 3 °C temperature sigma.
Every sigma and spec limit is an assumption (DECISIONS D-11).

A growing oxide injects silicon interstitials (Antoniadis and Moskowitz 1982, AM82). Phosphorus, boron and arsenic
diffuse faster as a result. Antimony diffuses more slowly, because the excess interstitials consume the vacancies it
moves by.

## Validation

The 14 v1 self-test blocks run in pytest (`tests/test_selftests_converted.py`) and in the v1 report. Three further
checks hold independent parts of the model against each other. The root-sum-square of the one-at-a-time
sensitivities equals the Monte Carlo sigma to better than 1 percent (test tolerance 3 percent), so the tornado reads
as a variance budget. The vectorised recipe sampler tracks the fully integrated recipe to about 3 Å. And the OED
model reproduces AM82 Table I within 13 percent with the thin term (`icf_massoud`) and within 40 percent without it.

The thin-regime benchmark compares `massoud_1985` with points read by eye from Massoud and Plummer 1987 Fig. 5 (±5 Å
reading). The model is within 4 percent at every point, with the worst case 3.2 percent at 900 °C (figure report).

## Scope

The model covers oxide growth: how thick a film gets and how fast, under which conditions, with what variability,
and what the growth does to the dopants underneath. Interface and oxide charge (ICF section 6.9), interface
characterisation (6.10), and oxide flow and stress in two dimensions (6.8) are left out by choice.

Three effects are left out for want of a source:

- Substrate doping. ICF eq 6.21 prints the correction, but the vacancy energy levels it needs appear only as an
  unlabelled schematic in ICF figure 3.11.
- Wet oxidation below 900 °C. ICF chapter 6 notes a break in the Table 6-1 slopes there and ignores it. Razouk et
  al. give the direction of the break but no low-temperature pre-exponentials (register C-04). The package runs it,
  warns once per recipe (`ExtrapolationWarning`), and the figures shade it.
- Thin-oxide growth away from 1 atm. Massoud's coefficients are 1 atm measurements, so the package refuses.

Chlorine chemistry, LOCOS geometry and deposited oxides are not modelled either.

## References

- B. E. Deal and A. S. Grove, "General Relationship for the Thermal Oxidation of Silicon," *J. Appl. Phys.* **36**,
  3770 (1965).
- J. D. Plummer and P. B. Griffin, *Integrated Circuit Fabrication: Science and Technology*, Cambridge University
  Press, 2023 (online December 2023, hardback January 2024), doi:10.1017/9781009303606. Chapter 6 oxidation,
  chapter 7 diffusion and point defects, chapter 3 point-defect statistics.
- plummer2000vlsi: Plummer, Deal and Griffin, *Silicon VLSI Technology*, Table 6.2 (web draft, PDF p.300; register
  C-05).
- H. Z. Massoud, J. D. Plummer, E. A. Irene, "Thermal Oxidation of Silicon in Dry Oxygen: Growth-Rate Enhancement in
  the Thin Regime, I," *J. Electrochem. Soc.* **132**, 2685 (1985) (massoud1985b_part1): C2 and L2 from Table I.
- massoud1985a_kinetics: Massoud, Plummer and Irene, the dry-oxidation kinetics paper of 1985, Table III (p.1750) and
  the Arrhenius fits (p.1751).
- massoud1987: Massoud and Plummer, *J. Appl. Phys.* **62** (1987), time form eqs 5 and 9 with Table I; Fig. 5 on
  p.3420.
- D. A. Antoniadis and I. Moskowitz, "Diffusion of substitutional impurities in silicon at short oxidation times,"
  *J. Appl. Phys.* **53**, 6788 (1982).
- L. N. Lie, R. R. Razouk, B. E. Deal, "High Pressure Oxidation of Silicon in Dry Oxygen," *J. Electrochem. Soc.*
  **129**, 2828 (1982).
