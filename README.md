# Deal-Grove thermal oxidation of silicon (`oxidation-kinetics-sim`)

A Python package that computes how thick a thermal oxide grows on silicon, and what that growth does to the wafer: the
Deal-Grove model with named, sourced parameter sets, the Massoud thin-oxide term, furnace recipes written as YAML
files, substrate consumption, the boron thermal budget, Monte Carlo process capability, and oxidation-enhanced
diffusion. It is meant for students and engineers who want to see where each number comes from: every constant is
traced to a table or equation in `PROVENANCE.md`, and the code refuses inputs outside the range its sources cover
instead of extrapolating. It is the oxidation part of a three-repository process and device simulation suite.

![Oxide growing through the example furnace recipe](docs/figures/demo_recipe_growth.gif)

*The example recipe (`examples/example_wet_1000C.yaml`): temperature, oxide thickness and a cross-section, with the
ambient of each step. 44 % of the oxide ends up below the original silicon surface.*

## Install

```bash
pip install "git+https://github.com/brahmashirastra/Deal-Grove-Thermal-Oxidation.git"
```

That is the whole install: numpy, scipy, PyYAML and jsonschema come with it. For figures add the `plot` extra, for
the slider notebooks `interactive`, for writing `structure.h5` `export`
(`pip install "oxidation-kinetics-sim[plot,interactive] @ git+https://github.com/brahmashirastra/Deal-Grove-Thermal-Oxidation.git"`).
From a checkout: `pip install -e .`, or `pip install -e ".[dev]"` for everything plus pytest and ruff.
Python 3.10 to 3.13.

## Try it without installing

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brahmashirastra/Deal-Grove-Thermal-Oxidation/blob/main/examples/notebooks/explore_oxidation.ipynb)
[![Launch Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/brahmashirastra/Deal-Grove-Thermal-Oxidation/main?labpath=examples%2Fnotebooks%2Fexplore_oxidation.ipynb)

`examples/notebooks/explore_oxidation.ipynb` has sliders for growth at one temperature, every parameter set side by
side, the thin-regime term, the example recipe and process capability. The links work once this branch is merged to
`main`.

## Quick start

```bash
pip install "git+https://github.com/brahmashirastra/Deal-Grove-Thermal-Oxidation.git"
```

Run the example recipe that ships with the package:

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

Pick a named parameter set; a set used outside its range is refused, not extrapolated:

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

Write the hand-off files the other suite repositories read, and draw a figure:

```python
from oxidation_kinetics import examples, interactive, run_recipe
from oxidation_kinetics.io import write_structure, write_thermal_history

r = run_recipe(examples.path("example_dry_1000C_export.yaml"))
write_thermal_history(r, "thermal_history.json")     # growth rate and OED supersaturation for the implant repo
write_structure(r, "structure.h5")                    # needs the [export] extra (h5py); also writes structure.json
interactive.growth_curve(temp_c=900.0, ambient="dry", thin_set="massoud_1985").savefig("growth.png")  # [plot]
```

## Models

Longer notes, validation and references: [`docs/models.md`](docs/models.md). Every named set with its source and
range: [`docs/parameter_sets.md`](docs/parameter_sets.md). All figures are made by `scripts/make_figures.py`; the
footnote under each names the source and the sets plotted.

### Deal-Grove kinetics

dx/dt = B/(2x + A) with Arrhenius B and B/A (ICF eqs 6.9 to 6.11, Table 6-1), orientation by eq 6.20, pressure by
eqs 6.18 and 6.19. Closed form x(t) and inverse t(x).

| set | source | range | default? |
|---|---|---|---|
| `icf` (dry and wet) | Plummer and Griffin, ICF Table 6-1 | wet warns below 900 °C (extrapolation, C-04) | yes |
| `pdg2000` (dry) | Plummer, Deal and Griffin, Table 6.2 (web draft) | none enforced | |
| `pdg2000_h2o`, `pdg2000_wet_o2` (wet) | same table, H₂O and wet-O₂ rows | none enforced | |
| `massoud_1985`, `massoud_1985_fit` (dry) | Massoud et al. 1985, Table III nodes and Arrhenius fits | 800-1000 °C, 1 atm | |

![Rate constants of every named set](docs/figures/fig01_arrhenius_rate_constants.png)
*B and B/A against 1000/T for every set. The dry ICF and PDG rows coincide; the PDG wet rows sit below ICF; the
Massoud sets exist only over 800-1000 °C. Grey: where the wet table is an extrapolation.*

![ODE against closed form](docs/figures/fig02_kinetics_and_validation.png)
*Left: the ODE integrator (crosses) on the closed form at 1000 °C, set `icf`. Right: the dry curve on log axes, with
the linear (slope 1) and parabolic (slope 1/2) limits crossing at A²/4B = 77 min.*

![Parameter-set deltas](docs/figures/fig03_parameter_set_deltas.png)
*Oxide after 60 min, each PDG set against `icf`. Dry sets agree to 0.16 % or better; `pdg2000_h2o` is 4-8 % thinner;
`pdg2000_wet_o2` (95 °C bubbler) is 10-49 % thinner, most at low temperature.*

![Orientation and consumption](docs/figures/fig04_orientation_and_consumption.png)
*Left: (111), (110), (100) at dry 1000 °C; only B/A carries orientation, (B/A)₁₁₁/(B/A)₁₀₀ = 1.68. Right: 44 % of
the oxide lies below the original surface.*

### Thin-oxide regime (Massoud)

dx/dt = B/(2x + A) + C2 exp(-x/L2) in dry O₂ (Massoud et al. 1985, Part I Table I; ICF eqs 6.15 and 6.16). The thin
set fixes which B and B/A go with C2:

| set | B, B/A from | range | default? |
|---|---|---|---|
| `massoud_1985` | Massoud 1985 Table III | 800-1000 °C, 1 atm, (100) (111) | yes, in recipes |
| `massoud_1985_fit` | Massoud 1985 Arrhenius fits | 800-1000 °C, 1 atm, (100) | |
| `icf_massoud` | ICF Table 6-1 (labelled cross-source) | 1 atm | v1 functions, example recipe |
| `none` | no thin term | | |

The 1987 time form (`thin_form="time_1987"`, Massoud and Plummer 1987) is available in the isothermal functions.

![Thin oxide against Massoud 1987 Fig. 5](docs/figures/fig05_thin_oxide_massoud.png)
*Dry (100) growth from 20 Å at 800, 900, 1000 °C for each thin set, with the eye-read points of Massoud and Plummer
1987 Fig. 5 (±5 Å). `massoud_1985` stays within 3.2 % of every point; Deal-Grove alone (`none`) is far below.*

![The thin-regime term fading](docs/figures/demo_massoud_switch.gif)
*Dry 900 °C with and without C2 on the same B and B/A (`none` against `icf_massoud`). The C2 term dominates the first
few tens of ångström and fades over L2 = 69 Å.*

### Furnace recipes

A recipe is a YAML file (`examples/`, schema `src/oxidation_kinetics/schemas/recipe_v1.json`): steps with duration,
temperature or a linear ramp, and ambient (inert, dry, wet), plus the parameter sets. `run_recipe` validates it,
integrates growth step by step, sums the boron thermal budget (ICF Table 7.2) and returns a provenance block.

![Example furnace recipe](docs/figures/fig06_furnace_recipe.png)
*Temperature and thickness through `examples/example_wet_1000C.yaml`: 10.8 nm in the dry ramp, 729.8 nm in the wet
soak, 740.6 nm in total.*

![Design chart](docs/figures/fig07_design_chart.png)
*Thickness against time from 800 to 1200 °C, dry (`icf_massoud`) solid and wet (`icf`) dashed; wet at 800 °C is an
extrapolation (dotted).*

![Recipe design map](docs/figures/fig08_recipe_design_map.png)
*Final oxide of the example recipe for any wet-soak time and temperature; white lines are iso-thickness contours,
hatching marks the wet extrapolation below 900 °C.*

### Monte Carlo and process capability

Tool variation in temperature, soak time, pressure, native oxide and ramp duration, sampled with a seeded
`numpy.random.Generator`. Every Cpk carries its scenario: `A_whole_recipe` (whole recipe, ±2 % of 0.7406 µm) or
`B_isothermal_soak` (soak alone from native oxide, ±2.5 % of 0.7381 µm). All sigmas and spec limits are assumptions
(DECISIONS D-11).

![Scenario A histograms](docs/figures/fig09_monte_carlo_cpk.png)
*Scenario A, 20 000 runs each: baseline Cpk 0.64; 0.78 with pressure feed-forward; 1.90 with a 0.5 °C temperature
sigma as well.*

![Cpk against temperature sigma](docs/figures/fig10_cpk_vs_temperature_sigma.png)
*Cpk of both scenarios against furnace temperature sigma, at 1 % and 0.1 % pressure sigma. Without feed-forward
neither scenario reaches 1.33; scenario B gives 0.47 at 3 °C.*

![Cpk demo](docs/figures/demo_cpk_vs_sigma.gif)
*The two scenario distributions widening as the temperature sigma grows.*

![Sensitivity tornado](docs/figures/fig11_sensitivity_tornado.png)
*Thickness shift per +1 sigma of each input for the wet soak: temperature 60 Å and pressure 45 Å dominate; native
oxide and ramp duration are about 1 Å.*

### Oxidation-enhanced diffusion

The growth rate sets the interstitial supersaturation and the dopant diffusivity ratio (Antoniadis and Moskowitz
1982, eqs 5a, 14, 15, 17, with their K_I/C_I*, f_I and tau_V at 1000, 1090 and 1100 °C only).

![Oxidation-enhanced diffusion](docs/figures/fig12_oxidation_enhanced_diffusion.png)
*Left: mean supersaturation at dry 1000 °C for three thin sets against AM82 Table I. Right: P and B (1000 °C,
`massoud_1985`) and As, Sb (1090, 1100 °C, `icf_massoud`, since `massoud_1985` refuses above 1000 °C) with the
measured ratios; antimony is retarded.*

## Refusals and limits

- Massoud sets outside 800-1000 °C, away from 1 atm, or on an orientation without data: `RefusalError`.
- Any thin-regime set at a pressure other than 1 atm (its coefficients are 1 atm measurements).
- A recipe that names a `massoud_1985*` thin set and also `oxidation.dg.dry` (that would mix sources).
- The 1987 time form in a recipe (it needs time from the onset at one temperature).
- OED at a temperature AM82 did not tabulate, a species away from its AM82 temperature, or `f_I` set `icf` (no
  matching supersaturation set).
- A Cpk without a scenario label.
- Unknown set names, units that differ from the engine's, recipe versions the schema cannot read.
- Wet below 900 °C is run but warned (`ExtrapolationWarning`) and shaded in the figures.
- Not modelled: substrate-doping effect on growth, chlorine, LOCOS, deposited oxides, oxide charge.

## Repository layout

```text
src/oxidation_kinetics/      the library (no printing, no plotting at import); data/ holds every parameter and the example recipes
src/oxidation_kinetics/interactive.py   plot functions for the notebooks (matplotlib imported inside them)
examples/                    YAML recipes; notebooks/explore_oxidation.ipynb
scripts/make_figures.py      every figure in docs/figures/ and the V5 text report
scripts/make_demos.py        the three GIFs in docs/figures/
scripts/legacy/              the v1 scripts deal_grove_oxidation.py and oed.py, same output as before
docs/                        models.md, parameter_sets.md, figures/
tests/                       pytest suite; tests/data/ holds the Fig. 5 points and the expected reports
specs/                       one spec per milestone (O1-O8)
.binder/                     Binder setup (installs the interactive extra)
.agent/                      notes and tools for coding agents
PROVENANCE.md, DECISIONS.md, CHANGELOG.md, CITATION.cff, LICENSE
```

## Testing

```bash
pip install -e ".[dev]"
ruff check .
pytest -q
```

CI runs ruff and pytest on Python 3.10 to 3.13, runs the example recipe, runs the v1 scripts and diffs their report
(`python scripts/legacy/deal_grove_oxidation.py`, `python scripts/legacy/oed.py`), regenerates every figure and
diffs the figure report against `tests/data/figures_report_expected.txt` (gate V5; pixels are not compared), and
rebuilds the demos. The three HDF5 tests skip when h5py is missing.

## Provenance, decisions and the suite

- [`PROVENANCE.md`](PROVENANCE.md): the source of every constant, with status words; [`DECISIONS.md`](DECISIONS.md):
  every choice a source left open (append-only); [`specs/`](specs/): the milestone specs the code implements.
- The suite: this repository, an ion implantation and diffusion repository and a device repository, planned in the
  suite's plan (Vol I). The repositories never import each other. This one hands over `thermal_history.json` (oxide
  growth rate and OED supersaturation) and `structure.h5` with its JSON sidecar, which the device repository reads.
- Cite with [`CITATION.cff`](CITATION.cff), and cite the physics sources in `PROVENANCE.md`. Licence: MIT
  ([`LICENSE`](LICENSE)).
