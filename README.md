# Extended Deal–Grove Thermal Oxidation Model

A physics-based process model for thermal oxidation of silicon, in Python. It
extends the classic Deal–Grove formulation with Massoud thin-oxide
corrections, crystal-orientation and pressure effects, non-isothermal furnace
recipes, substrate consumption, a 20,000-run Monte Carlo process-capability
analysis over the whole recipe, and oxidation-enhanced diffusion.

Every physical constant traces to a specific equation, table or figure in a
named source. `PROVENANCE.md` gives that trace for each one, and says where a
value the model needs has no source behind it.

```bash
pip install -r requirements.txt
pip install -e ".[dev]"            # package oxidation_kinetics from src/, plus pytest, ruff, matplotlib
pytest -q                          # 24 legacy tests, 14 converted self-tests, layout, recipe and validation tests
python -c "from oxidation_kinetics import run_recipe; print(run_recipe('examples/example_wet_1000C.yaml')['final_um'])"
python deal_grove_oxidation.py     # analysis report, 14 self-test blocks, 11 figures into ./figures
python oed.py                      # oxidation-enhanced diffusion checks
```

## What the model does

1. **Deal–Grove kinetics** — linear-parabolic growth from ICF eqs 6.9 to
   6.11, with the Table 6-1 Arrhenius rate constants for wet and dry
   ambients. Orientation follows eq 6.20, which gives the full
   (111):(110):(100) chain; pressure follows eqs 6.18 and 6.19, linear in
   both constants for wet and sublinear in the dry linear constant. Closed
   form x(t) and exact inverse t(x) for recipe targeting.
2. **Thin-oxide (Massoud) correction** — Deal–Grove underpredicts dry growth
   below about 30 nm. The dominant Massoud term is integrated with
   `scipy.solve_ivp`. Targeting 150 Å of dry oxide at 900 °C, pure
   Deal–Grove overpredicts the soak time by 1.9×. ICF prints the same model
   as eqs 6.15 and 6.16 with independently fitted coefficients that agree
   with Massoud's Table I to about 1 percent.
3. **Furnace recipes** — growth integrated through push, dry ramp, wet soak,
   N₂ anneal, ramp-down and pull, with piecewise-linear T(t) and per-segment
   ambient. Oxide thickness is the ODE state variable, so it carries across
   ambient changes.
4. **Substrate consumption** — oxidation eats silicon. 44 percent of the
   final film sits below the original surface and 56 percent above, from the
   2.2× volume expansion of ICF chapter 6.
5. **Thermal budget** — boron intrinsic diffusivity integrated over the
   recipe. Ramps and the anneal add about 12 percent to the budget while
   growing almost no oxide, which is the standard argument for why thermal
   budget is not growth time.
6. **Monte Carlo and capability** — tool variation in furnace temperature,
   soak time, barometric pressure, native oxide and ramp duration propagated
   through 20,000 runs of the *whole recipe* against a ±2 percent spec
   (scenario A, whole recipe). Scenario A: baseline Cpk 0.64; pressure
   feed-forward raises it to 0.78; tightening temperature control to ±0.5 °C
   reaches 1.90. The uncompensated process cannot reach 1.33 at any
   temperature stability. A second, isothermal-soak scenario (B, ±2.5 percent
   of a bare 150 min soak) gives 0.47 at a 3 °C temperature sigma; every Cpk
   the code returns carries its scenario label. All sigmas and spec limits are
   assumptions (DECISIONS D-11).
7. **Oxidation-enhanced diffusion** (`oed.py`) — a growing oxide injects
   silicon interstitials. Phosphorus, boron and arsenic speed up; antimony
   slows down, because the excess interstitials consume the vacancies it
   diffuses by. Reproduces Antoniadis and Moskowitz Table I for all four.

## Selected figures

**Oxidation-enhanced and retarded diffusion** — the interstitial
supersaturation against measured data, and the sign flip between
interstitial and vacancy diffusers.

![OED](figures/fig10_oxidation_enhanced_diffusion.png)

**The Massoud thin-oxide enhancement** — where pure Deal–Grove fails.

![Thin-oxide regime](figures/fig03_thin_oxide_massoud.png)

**Full furnace recipe** — temperature and growth through the recipe, with
each segment's share of growth against its share of the boron thermal
budget.

![Furnace recipe](figures/fig04_furnace_recipe.png)

**Process capability** — 20,000-sample distributions for three control
scenarios against the ±2 percent spec.

![Monte Carlo capability](figures/fig05_monte_carlo_cpk.png)

<details>
<summary>All eleven figures</summary>

| File | Content |
|---|---|
| `fig01_arrhenius_rate_constants.png` | Arrhenius plots of B and B/A, wet vs dry |
| `fig02_kinetics_and_validation.png` | Growth curves, ODE vs analytic, linear/parabolic asymptotes |
| `fig03_thin_oxide_massoud.png` | Thin-regime growth and growth-rate anatomy |
| `fig04_furnace_recipe.png` | Recipe profile, growth vs thermal-budget shares |
| `fig05_monte_carlo_cpk.png` | Capability histograms with fitted normals |
| `fig06_sensitivity_tornado.png` | Thickness shift per 1σ of each tool input |
| `fig07_design_chart.png` | Thickness vs time for a temperature family |
| `fig08_recipe_design_map.png` | Iso-thickness contours over (soak time, temperature) |
| `fig09_cpk_vs_temperature_control.png` | Cpk and ppm vs temperature stability |
| `fig10_oxidation_enhanced_diffusion.png` | Interstitial supersaturation and dopant response |
| `fig11_orientation_and_consumption.png` | Orientation family and where the silicon goes |

</details>

Every curve comes from the model itself. None is copied from a printed plot.

## Validation

`run_self_tests()` runs on every execution: 15 checks covering numerics,
physical orderings, source transcriptions and input guards. `pytest -q` adds
24, which check the printed constants against their sources, reproduce
Antoniadis Table I, and exercise every guard.

Three checks are worth naming because they hold independent parts of the
model against each other.

- **Tornado against Monte Carlo.** The root-sum-square of the four
  one-at-a-time sensitivities equals the Monte Carlo sigma to better than 1
  percent, which is what makes the tornado readable as a variance budget
  rather than a ranking.
- **Recipe Monte Carlo against the recipe.** The vectorized sampler tracks
  the fully ODE-integrated recipe to about 3 Å.
- **Massoud against OED.** Reproducing Antoniadis Table I lands within 13
  percent with the thin-oxide term and 40 percent without it. A 1985
  thin-oxide paper and a 1982 point-defect paper agree with no tuning.

End to end, the nominal process (wet, 1000 °C, (100), 150 min soak) gives
0.7406 µm through the full recipe.

## Scope

The model covers oxide **growth**: how thick a film gets, how fast, under
what conditions, with what variability, and what it does to the dopants
underneath. For now, the model stops where ICF chapter 6 turns from growth to what the oxide
is like once grown.

Outside that boundary by choice: interface and oxide charge (ICF section
6.9), interface characterization (6.10), and oxide flow and stress in two
dimensions (6.8). Each is a different kind of model from growth kinetics.

Outside it for want of a source:

- **Substrate doping effects.** ICF eq 6.21 prints the correction, and
  chapter 3 eqs 3.11 to 3.13 give the charged vacancy populations it needs,
  but the three vacancy energy levels appear only as an unlabelled schematic
  in figure 3.11. ICF itself uses eq 6.21 qualitatively without evaluating
  it.
- **Wet oxidation below 900 °C.** ICF chapter 6 notes a break in the Table
  6-1 slopes there, reaching a factor of two by 750 °C, and ignores it. So
  does this model, which makes growth below that temperature an
  extrapolation.
- **Thin-oxide growth away from 1 atm.** Massoud's coefficients are 1 atm
  measurements, and ICF chapter 6 notes the thin regime has its own
  nonlinear pressure dependence. Rather than mix a scaled Deal–Grove term
  with an unscaled thin-oxide one, the model refuses.

Also not modelled: chlorine chemistry, LOCOS geometry, deposited oxides.

## References

- B. E. Deal and A. S. Grove, "General Relationship for the Thermal Oxidation
  of Silicon," *J. Appl. Phys.* **36**, 3770 (1965).
- J. D. Plummer and P. B. Griffin, *Integrated Circuit Fabrication: Science
  and Technology*, Cambridge University Press, 2023 (online 1 Dec 2023, hardback 2024),
  doi:10.1017/9781009303606. Chapter 6 for oxidation, chapter 7 for
  dopant diffusion and point defects, chapter 3 for point defect statistics.
- H. Z. Massoud, J. D. Plummer, E. A. Irene, "Thermal Oxidation of Silicon in
  Dry Oxygen: Growth-Rate Enhancement in the Thin Regime, I,"
  *J. Electrochem. Soc.* **132**, 2685 (1985). Thin-oxide C₂/L₂ from Table I.
- D. A. Antoniadis and I. Moskowitz, "Diffusion of substitutional impurities
  in silicon at short oxidation times: an insight into point defect
  kinetics," *J. Appl. Phys.* **53**, 6788 (1982). Interstitial injection,
  vacancy kinetics, and the Table I validation data.
- L. N. Lie, R. R. Razouk, B. E. Deal, "High Pressure Oxidation of Silicon in
  Dry Oxygen," *J. Electrochem. Soc.* **129**, 2828 (1982).

## Repository contents

- `src/oxidation_kinetics/` — the library: `kinetics.py` (Deal-Grove sets), `thin.py` (Massoud sets and the 1987 time form), `recipe.py`, `recipe_io.py` (YAML recipes, schema, provenance), `parameter_sets.py` (registry), `paramdata.py` and `data/*.yaml` (every parameter with its source), `capability.py`, `sensitivity.py`, `oed.py`, `io.py` (`structure.h5` + sidecar, `thermal_history.json`), `adapters.py` (cm, s, K), `constants.py` (modes), `errors.py`.
- `examples/` — recipe files: `example_wet_1000C.yaml` (the former built-in recipe) and `example_dry_1000C_export.yaml` (export example with a substrate block).
- `deal_grove_oxidation.py`, `oed.py` — legacy adapters: the v1 import names and command lines still work.
- `figures/make_figures.py` — figures and the text report.
- `tests/` — pytest suite (`test_oxidation.py` legacy cases, `test_selftests_converted.py`, `test_layout.py`, `test_recipe*.py`, `test_no_hardcoded_recipe.py`).
- `examples/` — recipes as data (YAML, schema `src/oxidation_kinetics/schemas/recipe_v1.json`); `examples/example_wet_1000C.yaml` is the former built-in recipe.
- `PROVENANCE.md` — constant-by-constant sourcing, and what is still open.
- `figures/` — the eleven figures, regenerated by the script.
- `requirements.txt`.
