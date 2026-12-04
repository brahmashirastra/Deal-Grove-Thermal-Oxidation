# Deal-Grove thermal oxidation of silicon (`oxidation-kinetics-sim`)

This Python package computes how thick a thermal oxide grows on silicon and what the growth does to the wafer. It has
the Deal-Grove model with named, sourced parameter sets, the Massoud thin-oxide term, furnace recipes written as YAML
files, substrate consumption, the boron thermal budget, Monte Carlo process capability and oxidation-enhanced
diffusion. It is written for students and engineers who want to know where each number comes from. `PROVENANCE.md`
traces every constant to a table or equation, and the code refuses inputs outside the range its sources cover rather
than extrapolate. The package is the oxidation part of a simulation suite of three repositories for silicon processing
and devices.

![Oxide growing through the example furnace recipe](docs/figures/demo_recipe_growth.gif)

The example recipe `examples/example_wet_1000C.yaml`, step by step: furnace temperature, oxide thickness and a
cross-section of the wafer, with each step shaded by its ambient (sets: dry `icf`, wet `icf`, thin `icf_massoud`). By
the end, 44 % of the oxide lies below the original silicon surface (ICF ch. 6).

## Try it in your browser

**[Open the live demo](https://brahmashirastra.github.io/deal-grove-thermal-oxidation/)** and move the sliders. The page runs this package itself in your browser, so there is
nothing to install. The first visit takes a moment while Python loads; after that it comes from the cache. The
[ion implantation and TED simulator](https://github.com/brahmashirastra/ion-implantation-ted-simulator) has [its own live page](https://brahmashirastra.github.io/ion-implantation-ted-simulator/).

## Install

```bash
pip install git+https://github.com/brahmashirastra/deal-grove-thermal-oxidation
```

That installs the library with numpy, scipy, PyYAML and jsonschema. Figures also need `matplotlib`, the slider
notebook in `examples/notebooks/` needs `matplotlib` and `ipywidgets`, and writing `structure.h5` needs `h5py`. From a
checkout, `pip install -e ".[dev]"` installs all of them plus pytest and ruff. The package supports Python 3.10 to
3.13.

## Quick start

The package ships an example recipe. Once installed, run it like this:

```python
from oxidation_kinetics import examples, run_recipe

r = run_recipe(examples.path("example_wet_1000C.yaml"))
print(round(r["final_um"], 4), r["provenance"]["parameter_sets"]["oxidation.thin"]["name"])
for s in r["segments"]:
    print(f'{s["name"]:<10} {s["ambient"]:<6} {s["growth_um"] * 1e3:7.2f} nm')
```

```text
0.7406 icf_massoud
push       inert     0.00 nm
ramp up    dry      10.80 nm
wet soak   wet     729.77 nm
N2 anneal  inert     0.00 nm
ramp down  inert     0.00 nm
pull       inert     0.00 nm
```

Every model takes a named parameter set. A set used outside its range raises an error and is never extrapolated:

```python
from oxidation_kinetics import RefusalError
from oxidation_kinetics.thin import simulate_isothermal

for s in ("none", "icf_massoud", "massoud_1985"):           # dry 900 C, 100 min, from 20 A
    t, x = simulate_isothermal(100.0, 900.0, "dry", x_init_um=0.002, thin_set=s)
    print(f"{s:<13} {x[-1] * 1e4:.1f} A")

try:
    simulate_isothermal(60.0, 1100.0, "dry", thin_set="massoud_1985")
except RefusalError as e:
    print("refused:", e)
```

```text
none          171.6 A
icf_massoud   241.6 A
massoud_1985  270.8 A
refused: 'massoud_1985' is measured over 800-1000 C only; got 1100.0 C (no extrapolation)
```

The next snippet writes the hand-off files that the other repositories of the suite read, and draws one figure:

```python
from oxidation_kinetics import examples, interactive, run_recipe
from oxidation_kinetics.io import write_structure, write_thermal_history

r = run_recipe(examples.path("example_dry_1000C_export.yaml"))
write_thermal_history(r, "thermal_history.json")     # growth rate and OED supersaturation for the implant repo
write_structure(r, "structure.h5")                    # needs the [export] extra (h5py); also writes structure.json
interactive.growth_curve(temp_c=900.0, ambient="dry", thin_set="massoud_1985").savefig("growth.png")  # [plot]
```

## Models

[`docs/models.md`](docs/models.md) has longer notes, the validation and the references, and
[`docs/parameter_sets.md`](docs/parameter_sets.md) lists every named set with its source and range.
`scripts/make_figures.py` makes all the figures, each as a PNG and a PDF. The caption under each figure names the
source and the parameter sets plotted.

### Deal-Grove kinetics

Growth follows dx/dt = B/(2x + A), with Arrhenius B and B/A (ICF eqs 6.9 to 6.11, Table 6-1). Orientation enters by
eq 6.20 and pressure by eqs 6.18 and 6.19. The package has the closed form x(t) and its inverse t(x).

| set | source | range | default? |
|---|---|---|---|
| `icf` (dry and wet) | Plummer and Griffin, ICF Table 6-1 | wet warns below 900 °C (extrapolation, C-04) | yes |
| `pdg2000` (dry) | Plummer, Deal and Griffin, Table 6.2 (web draft) | none enforced | |
| `pdg2000_h2o`, `pdg2000_wet_o2` (wet) | same table, H₂O and wet-O₂ rows | none enforced | |
| `massoud_1985`, `massoud_1985_fit` (dry) | Massoud et al. 1985, Table III nodes and Arrhenius fits | 800 to 1000 °C, 1 atm | |

![Rate constants of every named set](docs/figures/fig01_arrhenius_rate_constants.png)

**Figure 1.** (a) Parabolic constant B and (b) linear constant B/A against 1000/T for every named Deal-Grove set, on
(100) silicon at 1 atm. The sets are `icf` (ICF Table 6-1), the `pdg2000` rows (PDG Table 6.2, web draft),
`massoud_1985` (Massoud 1985 Table III nodes) and `massoud_1985_fit` (its Arrhenius fits), the last two over 800 to
1000 °C only. Each set has its own colour; solid lines are dry and dashed lines wet. The dry ICF and PDG rows
coincide and the PDG wet rows lie below ICF; the grey band marks where the wet table is an extrapolation. [PDF](docs/figures/pdf/fig01_arrhenius_rate_constants.pdf)

![ODE against closed form](docs/figures/fig02_kinetics_and_validation.png)

**Figure 2.** (a) Oxide thickness at 1000 °C from the ODE integrator (RK45, rtol 1e-8, crosses) and from the closed
form (lines), wet and dry, with set `icf` (ICF Table 6-1), thin set `none`, (100), 1 atm and a bare start. (b) The dry
curve on log axes with its linear (slope 1) and parabolic (slope 1/2) limits, which cross at A²/4B = 77 min.
[PDF](docs/figures/pdf/fig02_kinetics_and_validation.pdf)

![Parameter-set deltas](docs/figures/fig03_parameter_set_deltas.png)

**Figure 3.** (a) Oxide thickness after 60 min against temperature for `icf` (ICF Table 6-1) and the PDG sets
`pdg2000`, `pdg2000_h2o` and `pdg2000_wet_o2` (PDG Table 6.2, web draft), from the closed form with no thin term,
(100), 1 atm and a bare start. (b) Each PDG set's difference from `icf`. Colour marks the set, solid lines are dry and dashed lines wet. The dry sets agree to 0.16 % or better,
`pdg2000_h2o` is 4 to 8 % thinner, and `pdg2000_wet_o2` (95 °C bubbler) is 10 to 49 % thinner, most at low
temperature. [PDF](docs/figures/pdf/fig03_parameter_set_deltas.pdf)

![Orientation and consumption](docs/figures/fig04_orientation_and_consumption.png)

**Figure 4.** (a) Dry oxide at 1000 °C on (111), (110) and (100) silicon, set `icf` with the eq 6.20 orientation
chain, 1 atm. Only B/A depends on orientation, and (B/A)₁₁₁/(B/A)₁₀₀ = 1.68. (b) Where the film sits relative to the
original surface: from the ICF ch. 6 volume ratio, 44 % of the oxide lies below it and 56 % above.
[PDF](docs/figures/pdf/fig04_orientation_and_consumption.pdf)

### Thin-oxide regime (Massoud)

In dry O₂ the growth rate gains a term, dx/dt = B/(2x + A) + C2 exp(-x/L2) (Massoud et al. 1985, Part I Table I;
ICF eqs 6.15 and 6.16). Each thin set fixes which B and B/A go with C2:

| set | B, B/A from | range | default? |
|---|---|---|---|
| `massoud_1985` | Massoud 1985 Table III | 800 to 1000 °C, 1 atm, (100) (111) | yes, in recipes |
| `massoud_1985_fit` | Massoud 1985 Arrhenius fits | 800 to 1000 °C, 1 atm, (100) | |
| `icf_massoud` | ICF Table 6-1 (labelled cross-source) | 1 atm | v1 functions, example recipe |
| `none` | no thin term | | |

The isothermal functions also offer the 1987 time form (`thin_form="time_1987"`, Massoud and Plummer 1987).

![Thin oxide against Massoud 1987 Fig. 5](docs/figures/fig05_thin_oxide_massoud.png)

**Figure 5.** Dry growth on (100) silicon at 1 atm from a 20 Å start at (a) 800, (b) 900 and (c) 1000 °C, for the
thin sets `none`, `icf_massoud`, `massoud_1985` and `massoud_1985_fit` (C2 form) and for the 1987 time form. The
circles are points read by eye from Massoud and Plummer 1987 Fig. 5 (±5 Å). `massoud_1985` stays within 3.2 % of
every point, and Deal-Grove alone (`none`) falls well below them. [PDF](docs/figures/pdf/fig05_thin_oxide_massoud.pdf)

![The thin-regime term fading](docs/figures/demo_massoud_switch.gif)

Dry growth at 900 °C on (100) silicon from a bare start, with and without C2 on the same B and B/A (thin sets `none`
and `icf_massoud`, both on ICF Table 6-1; C2 and L2 from Massoud 1985 Part I Table I). The right panel shows the two
rate terms against the current thickness. The C2 term dominates the first few tens of ångström and fades over L2 =
69 Å (dash-dot line).

### Furnace recipes

A recipe is a YAML file in `examples/`, checked against the schema `src/oxidation_kinetics/schemas/recipe_v1.json`.
It lists steps, each with a duration, a temperature or linear ramp, and an ambient (inert, dry or wet), and it names
the parameter sets. `run_recipe` validates the file, integrates the growth step by step, sums the boron thermal budget
(ICF Table 7.2) and returns a provenance block.

![Example furnace recipe](docs/figures/fig06_furnace_recipe.png)

**Figure 6.** (a) Temperature and (b) oxide thickness through `examples/example_wet_1000C.yaml`, an illustrative
recipe, with each step shaded by its ambient and named at the top of its band. The sets are dry `icf`, wet `icf` and thin `icf_massoud` (cross-source,
D-4), on (100) silicon at 1 atm. The dry ramp grows 10.8 nm and the wet soak 729.8 nm, for 740.6 nm in total.
[PDF](docs/figures/pdf/fig06_furnace_recipe.pdf)

![Design chart](docs/figures/fig07_design_chart.png)

**Figure 7.** Oxide thickness against time from 800 to 1200 °C on (100) silicon at 1 atm from a bare start, (a) dry
with `icf_massoud` (ICF B and B/A with the Massoud 1985 C2 term) and (b) wet with `icf` (ICF Table 6-1). Each
temperature is written at the end of its line. Wet growth at 800 °C is an extrapolation and is drawn dotted.
[PDF](docs/figures/pdf/fig07_design_chart.pdf)

![Recipe design map](docs/figures/fig08_recipe_design_map.png)

**Figure 8.** Final oxide of `examples/example_wet_1000C.yaml` with the wet-soak time and temperature varied, wet set
`icf` and thin set `icf_massoud` in the dry ramp, (100), 1 atm. Dark lines are contours of equal thickness, the open
circle is the recipe as written, and the faded band below 900 °C marks the wet extrapolation.
[PDF](docs/figures/pdf/fig08_recipe_design_map.pdf)

### Monte Carlo and process capability

The Monte Carlo varies the furnace temperature, soak time, pressure, native oxide and ramp duration, sampled with a
seeded `numpy.random.Generator`. Every Cpk carries its scenario: `A_whole_recipe` (whole recipe, ±2 % of 0.7406 µm)
or `B_isothermal_soak` (soak alone from native oxide, ±2.5 % of 0.7381 µm). All sigmas and spec limits are
assumptions (DECISIONS D-11).

![Scenario A histograms](docs/figures/fig09_monte_carlo_cpk.png)

**Figure 9.** Final thickness distributions for scenario `A_whole_recipe` on `examples/example_wet_1000C.yaml`, wet set
`icf`, 20 000 runs per panel with seeds 1 to 3, against spec limits of ±2 %. The thin vertical lines are the spec limits (LSL, USL), the curves are fitted normal distributions, and each
panel gives its Cpk. Panel (a) is the baseline tool (Cpk
0.64), (b) adds pressure feed-forward (0.78) and (c) also tightens the temperature sigma to 0.5 °C (1.90). The
sigmas and the spec are assumptions (D-11). [PDF](docs/figures/pdf/fig09_monte_carlo_cpk.pdf)

![Cpk against temperature sigma](docs/figures/fig10_cpk_vs_temperature_sigma.png)

**Figure 10.** Cpk of scenario A (whole recipe, blue) and scenario B (isothermal soak, red) against the furnace
temperature sigma, at 1 % (solid) and 0.1 % (dashed) pressure sigma, for a wet 150 min soak at 1000 °C on (100) silicon with set `icf`; 20 000 runs per point with fixed
seeds. The dotted lines mark 1.33 and 1.67, common industry thresholds. Without feed-forward neither scenario reaches
1.33, and scenario B gives 0.47 at 3 °C. All sigmas and specs are assumptions (D-11).
[PDF](docs/figures/pdf/fig10_cpk_vs_temperature_sigma.pdf)

![Cpk demo](docs/figures/demo_cpk_vs_sigma.gif)

The deviation from target of both scenarios as the temperature sigma grows, with the Cpk of each scenario on the
right (wet 1000 °C, 150 min, set `icf`, 1 % pressure sigma, fixed seeds; sigmas and specs are assumptions, D-11).

![Sensitivity tornado](docs/figures/fig11_sensitivity_tornado.png)

**Figure 11.** Shift in final thickness for a +1 sigma move of each input during the wet soak (1000 °C, 150 min, set
`icf`, sigmas from the default `VariationModel`, which are assumptions, D-11). Temperature (60 Å) and pressure (45 Å)
dominate; native oxide and ramp duration move the result by about 1 Å.
[PDF](docs/figures/pdf/fig11_sensitivity_tornado.pdf)

### Oxidation-enhanced diffusion

The growth rate sets the interstitial supersaturation and through it the dopant diffusivity ratio (Antoniadis and
Moskowitz 1982, eqs 5a, 14, 15, 17). Their K_I/C_I*, f_I and tau_V exist at 1000, 1090 and 1100 °C only, and the
package uses them at those temperatures alone.

![Oxidation-enhanced diffusion](docs/figures/fig12_oxidation_enhanced_diffusion.png)

**Figure 12.** (a) Mean interstitial supersaturation under a growing dry oxide at 1000 °C for three thin sets, with
the values of AM82 Table I (phosphorus, 1000 °C). (b) Mean diffusivity ratio of P and B at 1000 °C with
`massoud_1985`, and of As at 1090 °C and Sb at 1100 °C with `icf_massoud`, since `massoud_1985` refuses above
1000 °C; circles are the measured ratios of AM82 Table I, and antimony is the one dopant retarded (ratio below 1).
The model uses AM82 eqs 5a, 14, 15 and 17 with f_I set `am82`. [PDF](docs/figures/pdf/fig12_oxidation_enhanced_diffusion.pdf)

## Refusals and limits

- Massoud sets outside 800 to 1000 °C, away from 1 atm, or on an orientation without data: `RefusalError`.
- Any thin-regime set at a pressure other than 1 atm, because its coefficients are 1 atm measurements.
- A recipe that names a `massoud_1985*` thin set and also `oxidation.dg.dry`, which would mix sources.
- The 1987 time form in a recipe, because it needs the time from the onset at one temperature.
- OED at a temperature AM82 did not tabulate, a species away from its AM82 temperature, or `f_I` set `icf` (no
  matching supersaturation set).
- A Cpk without a scenario label.
- Unknown set names, units that differ from the engine's, and recipe versions the schema cannot read.
- Wet oxidation below 900 °C runs with a warning (`ExtrapolationWarning`), and the figures shade it.
- The package does not model the effect of substrate doping on growth, chlorine, LOCOS, deposited oxides or oxide
  charge.

## Repository layout

```text
src/oxidation_kinetics/      the library (no printing, no plotting at import); data/ holds every parameter and the example recipes
src/oxidation_kinetics/interactive.py   plot functions for the notebooks (matplotlib imported inside them)
src/oxidation_kinetics/paperstyle.py    figure settings (sizes, fonts, colours) shared with the implant package
examples/                    YAML recipes; notebooks/explore_oxidation.ipynb
scripts/make_figures.py      every figure in docs/figures/ (PNG, with the PDFs in docs/figures/pdf/) and the V5 text report
scripts/make_demos.py        the three GIFs in docs/figures/
scripts/make_site.py         settings of the live slider page (site/panels.json)
site/                        the live slider page, published to GitHub Pages by .github/workflows/pages.yml
scripts/legacy/              the standalone scripts deal_grove_oxidation.py and oed.py
docs/                        models.md, parameter_sets.md, figures/ (PNG and GIF; PDFs in figures/pdf/)
tests/                       pytest suite; tests/data/ holds the Fig. 5 points and the expected reports
specs/                       one spec per milestone (O1-O8)
.agent/                      notes and tools for coding agents
PROVENANCE.md, DECISIONS.md, CHANGELOG.md, CITATION.cff, LICENSE
```

## Testing

```bash
pip install -e ".[dev]"
ruff check .
pytest -q
```

CI runs ruff and pytest on Python 3.10 to 3.13 and runs the example recipe. It also runs the v1 scripts and diffs
their report (`python scripts/legacy/deal_grove_oxidation.py`, `python scripts/legacy/oed.py`). It regenerates every
figure and diffs the figure report against `tests/data/figures_report_expected.txt` (gate V5; pixels are not
compared), and it rebuilds the demos. Figures use LaTeX when it is installed (`PAPERSTYLE_USETEX=0` turns it off); the
report is the same either way. The three HDF5 tests skip when h5py is missing.

## Checked numbers, units and uncertainty

Every constant the model uses has a record saying where it was printed: the paper or book, the page, the table cell,
the text exactly as printed and its units. `python scripts/check_provenance.py --list` rebuilds each chain from that
text to the value the code uses, converting units with pint, and lists every number that is untraced, mismatched,
unverified or disputed. The test suite fails if a new problem appears.

The functions in `oxidation_kinetics.typed` take and return quantities with units, so `Q_(1273.15, "K")` and
`Q_(1000, "degC")` give the same oxide and a bare number or a length in place of a time is refused:

```python
from oxidation_kinetics.typed import thickness
from oxidation_kinetics.units import Q_
thickness(Q_(1, "h"), Q_(1000, "degC"), "dry").to("nm")     # 38.6 nm
```

`oxidation_kinetics.uncertainty.dg_thickness` carries the uncertainty each source prints into the result and names
the inputs whose source prints none. The model equations and their limits are re-derived with SymPy in
`tests/derivations/`, without importing the package, and compared with it in `tests/test_derivations_vs_code.py`.

## Provenance, decisions and the suite

[`PROVENANCE.md`](PROVENANCE.md) gives the source of every constant with its status word.
[`DECISIONS.md`](DECISIONS.md) records, append-only, every choice a source left open, and [`specs/`](specs/) holds
the milestone specs that the code implements.

The suite has three repositories: this one, [one for ion implantation and diffusion](https://github.com/brahmashirastra/ion-implantation-ted-simulator), and one for devices, all planned
in the suite's plan (Vol I). They never import each other. This repository hands over `thermal_history.json` (oxide
growth rate and OED supersaturation) and `structure.h5` with its JSON sidecar, which the device repository reads.

To cite the package, use [`CITATION.cff`](CITATION.cff), and cite the physics sources listed in `PROVENANCE.md`. The
licence is MIT ([`LICENSE`](LICENSE)).
