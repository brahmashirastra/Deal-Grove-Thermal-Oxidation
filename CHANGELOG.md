# Changelog

All notable changes to this project. Versions follow MAJOR.MINOR.PATCH; 2.0.0 is the first tagged release.

## [Unreleased]

### Added
- Provenance records for every constant and a checker that rebuilds each chain from the printed text (`scripts/check_provenance.py`); unit-typed functions in `typed.py` (pint); SymPy re-derivations in `tests/derivations/`; source uncertainties carried into results (`uncertainty.py`). D-25.

### Fixed
- AM82 Table I: third boron time is 15 min (was 20); arsenic 60-min supersaturation is 3.36 (was 3.16). D-27.

### Changed
- Deal-Grove sets refuse temperatures outside 700-1200 C; time must be positive and the start thickness not negative. The Fig. 5 comparison starts at the printed native oxide (10-15 A) and is labelled a consistency check. D-27.
- `CLAUDE.md` and `.agent/` (notes for coding agents) removed.
- PDF copies of the figures moved to `docs/figures/pdf/`; the unused `.binder/` setup removed; README, docstrings and comments trimmed to describe what each part does.

## [2.0.0] - 2026-12-03

### Added
- A live slider page on GitHub Pages (https://brahmashirastra.github.io/deal-grove-thermal-oxidation/): `site/` runs the package in the browser with Pyodide, built by `scripts/make_site.py` and `.github/workflows/pages.yml`; README links to it in place of the Colab and Binder buttons.
- Package `oxidation_kinetics` in `src/` with ruff, pytest and CI; the v1 scripts `deal_grove_oxidation.py` and `oed.py` remain as thin adapters (O1).
- Recipes as YAML data in `examples/`, validated by a JSON schema; `run_recipe` returns a provenance block with set names, sources, constants mode and recipe hash (O2). Recipe schema 1.1 adds the optional `conditions.substrate` (O8).
- Named Deal-Grove parameter sets (`icf`, `pdg2000`, `pdg2000_h2o`, `pdg2000_wet_o2`) and thin-regime sets (`massoud_1985`, `massoud_1985_fit`, `icf_massoud`, `none`), with every value in `src/oxidation_kinetics/data/` beside its source (O3, O4).
- Massoud-Plummer 1987 time form (`thin_form: time_1987`) for the isothermal API (O4).
- Thin-regime benchmark against eye-read Massoud 1987 Fig. 5 points (O5).
- OED takes a thin set; named f_I sets `am82` and `icf` (O6).
- Monte Carlo samples and Cpk results carry their scenario (`A_whole_recipe`, `B_isothermal_soak`); samplers take a `numpy.random.Generator` (O7).
- Suite export: `structure.h5` + `structure.json` sidecar and `thermal_history.json` (`oxidation_kinetics.io`), unit adapters (O8).
- `CITATION.cff`, this changelog.
- `oxidation_kinetics.interactive` (plot functions that return a Figure), the slider notebook `examples/notebooks/explore_oxidation.ipynb`, Colab and Binder setup; README rewritten, longer notes in `docs/models.md` and `docs/parameter_sets.md` (D-19).
- One regenerated figure set (`scripts/make_figures.py`, twelve figures in `docs/figures/`, shared style with the implant repo, V5 text report) and three animated demos (`scripts/make_demos.py`, GIF) (D-18).

### Changed
- Layout (D-17): v1 adapters and the v1 report code in `scripts/legacy/` (same printed output; legacy figures go to `build/legacy_figures/`), figures in `docs/figures/`; `requirements.txt` removed, `pyproject.toml` is the one dependency list with extras `plot`, `export`, `interactive`, `all`, `dev`; example recipes ship in the wheel (`oxidation_kinetics.examples`).
- Constants mode `exact` (CODATA 2022 k_B, T + 273.15) is the default (D-5).
- A recipe that names no thin set uses `massoud_1985` (D-4); v1 calls (`use_massoud=True`) keep `icf_massoud`, so the v1 text report and `python oed.py` output are unchanged.
- Out-of-range inputs raise `RefusalError` (a `ValueError`).
- Figures and demos in a paper style set in Computer Modern (LaTeX when installed), written as PDF and PNG through the shared `oxidation_kinetics.paperstyle`; captions and sources moved from inside the figures to the README; the V5 report has caption and source lines instead of titles (D-20).
- README cites plummer2023icf (Cambridge University Press, 2023), not 2022 (C-09); every Cpk quote names its scenario (C-24).

### Removed
- The built-in recipe function in `src/`; the recipe lives in `examples/example_wet_1000C.yaml`.

See `DECISIONS.md` (D-1 to D-19) for every choice and `PROVENANCE.md` for the source of every number.
