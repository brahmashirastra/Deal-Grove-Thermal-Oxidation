# DECISIONS

Append-only log of choices. An entry is written whenever the assistant chooses between options a spec leaves open, or finds a result that differs from a source. Entries are never edited after the fact: when a register item is settled or a choice changes, a later entry supersedes the old one and names it. A change to an accepted spec is a new entry plus the spec edit, in the same commit as the code that depends on it.

A Chosen line containing "pending" means the decision is waiting on the maintainer; code must not depend on it as final.

Number entries D-1, D-2, ... in order within this repository.

## Entry template

```
## D-<n> <repo>: <title>
Context: what was being built and what forced a choice.
Options: A ... ; B ... (each with its source or "none").
Chosen: which, and the design reason (or "pending: <who decides>").
Consequence: tests, defaults and outputs that change.
Register: C-xx (or "new, proposed C-yy: <text>").
```

## Entries

## D-1 oxidation: where the Cpk 0.279 (2 C bias) case belongs
Context: drafting O7. Vol I ch05 and appB put Cpk 0.279 on the isothermal 150 min wet scenario; ch02, VERIFY_REPORT row 28 and `figures/src/F6_cpk.py` put it on the whole recipe.
Options: A the isothermal scenario (ch05, appB); B the whole recipe (ch02, VERIFY_REPORT, script).
Chosen: pending: maintainer decides. O7 keeps the case as an open item and skips the test that names it.
Consequence: O7 benchmark row for the bias case stays skipped until settled.
Register: new, proposed C-yy: Cpk 0.279 scenario label differs between ch05/appB and ch02/VERIFY_REPORT.


## D-2 oxidation: Cpk 0.279 (2 C bias) belongs to the whole recipe (supersedes D-1)
Context: D-1 left the scenario of the bias case open. The maintainer delegated the choice (2026-12-01: "whichever you deem best").
Options: A isothermal scenario (ch05, appB wording); B whole recipe (ch02, VERIFY_REPORT row 28, tcad-plan `figures/src/F6_cpk.py`).
Chosen: B. The only computation that produced 0.279 is `F6_cpk.py` line 42, which applies `bias_temp_c=2` through `recipe_monte_carlo` (whole recipe); it is the seed-1 rerun of the repo's 0.29. Decided by Claude under the maintainer's delegation, 2026-12-02.
Consequence: O7 bias row asserted on scenario A_whole_recipe (Cpk 0.279, T4); no bias row for scenario B. tcad-plan ch05 and appB wording corrected.
Register: C-44 (settled).

## D-3 oxidation: tolerance classes for rows Vol I leaves open
Context: most benchmark rows in O1-O7 say TBD or "not stated"; specs cannot be accepted without a tolerance.
Options: A ask per row (blocks everything); B one class table applied by row type (design choice).
Chosen: B, the classes T1-T8 of `specs/README.md` (copied from tcad-plan `notes/TOLERANCES.md`). A tolerance Vol I or a legacy test states always wins. Design choice by Claude under the maintainer's delegation, 2026-12-02.
Consequence: every TBD row in O1-O7 gets a class in the spec's Acceptance section.
Register: none.

## D-4 oxidation: thin-regime default set is massoud_1985 (Table III nodes)
Context: O3-O5 need a thin default. Massoud fitted C2 together with his own B, B/A (C-26); the repo pairs C2 with ICF B, B/A.
Options: A `icf_massoud` (current repo); B `massoud_1985` with Table III nodes; C `massoud_1985_fit` (Arrhenius fit, p.1751).
Chosen: B. Own calculation (tcad-plan `figures/src/massoud_pairing.py`, 2026-12-02): B is within 3.2 % of every eye-read point of Massoud 1987 Fig 5 at 800/900/1000 C; A is 5.1-19.6 % low. C stays a named set. Decided by Claude under the maintainer's delegation.
Consequence: new default changes thin-oxide outputs; `icf_massoud` stays selectable and labelled; the O2 example pins `icf_massoud` so 0.7406 um is unchanged. Outside 800-1000 C the Massoud sets refuse.
Register: C-40, C-26 (settled 2026-12-02).

## D-5 oxidation: constants module with an exact default, introduced in O1
Context: C-10 and the O1 spec; ch05 does not say which milestone adds `constants.py`.
Options: A keep 8.617333e-5 in place; B `constants.py` with `exact` (8.617333262e-5 eV/K, T + 273.15; CODATA 2022 card, codata2022 p1) and `book_examples` modes, added in O1.
Chosen: B. The change is 3e-8 relative; the 24 legacy tests must still pass unchanged.
Consequence: every output prints the constants mode.
Register: C-10 (settled 2026-12-02).

## D-6 oxidation: CI matrix
Context: O1 needs a CI Python matrix; Vol I gives none.
Options: A one version; B 3.10-3.13.
Chosen: B (numpy >= 2.0 supports 3.10+). Design choice.
Consequence: `.github/workflows/ci.yml` runs ruff and pytest on four versions.
Register: none.

## D-7 oxidation: dry pressure exponent n = 0.75
Context: O3 parameter table; ICF eq 6.19 gives a range 0.7-0.8 for dry B/A.
Options: A 0.7 (lie1982, unverified); B 0.75 (repo, middle of ICF range); C 0.8.
Chosen: B, the repo's existing value, kept as a design choice so legacy outputs do not move.
Consequence: none (no change); labelled design choice in PROVENANCE.
Register: none.

## D-8 oxidation: PDG set names
Context: ch05 says `pdg2000`; ch01/ch02 split dry and the two wet rows.
Options: A one name; B `pdg2000` (dry), `pdg2000_h2o`, `pdg2000_wet_o2`.
Chosen: B (ch02), so the two wet rows of PDG Table 6.2 can never be mixed.
Consequence: O3 selector names.
Register: C-03 (default `icf` unchanged).

## D-9 oxidation: thin-form selector names
Context: ch02 uses `oxidation.thin_form: time_1987`, ch01 `oxidation.thin_time: massoud_1987`.
Options: A ch02; B ch01.
Chosen: A: `oxidation.thin_form: c2 | time_1987` plus `oxidation.thin: massoud_1985 | massoud_1985_fit | icf_massoud`.
Consequence: O2 schema and O4 interface.
Register: none.

## D-10 oxidation: what counts as a recipe literal in src/
Context: O2 `test_no_recipe_literals_in_src` has no definition of a literal.
Options: A a fixed list of numbers; B patterns built from `examples/` at test time.
Chosen: B: the name `default_recipe` anywhere in `src/`, and any example segment's temperature and duration appearing together on one source line.
Consequence: the guard follows the example file.
Register: none.

## D-11 oxidation: Monte Carlo sigmas and spec limits are design choices
Context: O7 parameter table; none of these numbers is sourced physics.
Options: none to choose; this entry records them.
Chosen: sigma_T 1.5 C (A) and 3 C (B), sigma_t 0.5 min, sigma_P 1 % / 0.1 %, native oxide 15 +/- 5 A, ramp jitter 1 min, spec +/-2 % (A) and +/-2.5 % (B), N 20 000, seed 1, Cpk reference lines 1.33 / 1.67: all `design choice`.
Consequence: labelled so in outputs and PROVENANCE.
Register: C-24.

## D-12 oxidation: O1 conversion notes (self-test count, lint scope)
Context: implementing O1. The spec and README say 15 inline self-tests; the code has 14 blocks (each with one PASS line), counted 2026-12-02. Block 7 used B and A left over from block 4. ruff format would rewrite most of the physics code.
Options: A invent a 15th test; B convert the 14 blocks one for one and record the count. For block 7: A re-derive B, A inside the test with block 4's own line; B share state between tests. For format: A apply ruff format; B lint only (ruff check), format later.
Chosen: B; A (block 4's line, marked in a comment); B, so the O1 diff stays a move with no reformatting of numbers or physics.
Consequence: `tests/test_selftests_converted.py` holds 14 tests plus a count test (14); README now says 14. CI runs `ruff check`, not `ruff format --check`. Report differences: none in the text report (lines 1-55 identical to v1 apart from the figure step) and `python oed.py` output identical.
Register: none.

## D-13 oxidation: O2 recipe engine choices
Context: implementing O2 (recipes as data). Vol I disagrees on the folder (ch01 `recipes/`, ch05 and the coding contract `examples/`) and leaves some engine behaviour open.
Options and choices (each a design choice unless a source is named):
- Folder: A `recipes/` (ch01); B `examples/` (ch05 O2 row, coding contract "shipped examples are files in examples/"). Chosen B; the gate "example files exist and are exercised by tests" holds either way.
- Literal guard (refines D-10): temperature and duration on one line also matched a data table in `oed.py` (AM82 entries at 1000 C with a 10 min point). The guard now also needs the step's ambient as a string literal on the line, which is how v1 wrote a segment. Checked: a v1 segment line added to `src/` fails the test.
- Constants mode: the oxidation engine runs `exact` only; `book_examples` (printed examples, D-5) and `devsim_parity` (device repo) are refused with a RefusalError rather than run with mixed constants.
- Thin default: until O4 registers `massoud_1985` (D-4), the registry's default thin set is `icf_massoud`, the only thin set with data in the engine; O4 switches it.
- Errors: schema errors are `RecipeSchemaError` (message has every JSON path); other validation errors `RecipeValidationError`; both are ValueError. Refusals (units, pressure with a thin set, constants mode) are `RefusalError`.
- The v1 code comment said `simulate_recipe` warns once for wet below 900 C, but no warning existed; `run_recipe` now emits one `ExtrapolationWarning` per recipe and lists it in the result.
- Silicon consumed is computed on the oxide grown by the recipe (final minus initial), equal to v1 for the example.
- Legacy API: the pre-soak helpers in `capability.py` and `sensitivity_tornado` now take the recipe's segments; called without them they raise. The root adapter `deal_grove_oxidation.py` keeps v1 calls working: its `default_recipe(soak_min, soak_temp_c)` reads the example file, and its wrappers pass those segments. Text report and `python oed.py` output unchanged from O1 (diffed). The adapter's module `__getattr__` no longer loads the figures module for dunder probes (an import cycle found here).
Consequence: pyproject adds `pyyaml>=6.0` and `jsonschema>=4.18` and ships the schema as package data; 23 new tests (66 total).
Register: C-04, C-23 (unchanged defaults), C-40 via D-4.

## D-14 oxidation: O3-O5 parameter sets, thin oxide and Fig. 5 benchmark choices
Context: implementing O3 (named sets), O4 (thin-oxide sets and forms) and O5 (thin benchmark). The specs leave storage, a few refusals and one Vol I sentence open.
Options and choices (each a design choice unless a source is named):
- Storage: parameter values live in `src/oxidation_kinetics/data/oxidation_dg.yaml` and `massoud.yaml` (package data), each set with its source, registry row and status; `kinetics.py` builds its tables from them. PyYAML (YAML 1.1) reads `1.04e5` as a string, so `paramdata.load` converts exponent strings to floats; values are unchanged.
- Legacy flag: `use_massoud=True` (v1) maps to the labelled cross-source set `icf_massoud`, so v1 calls, the text report and `python oed.py` stay byte-identical. A recipe that names no thin set gets the registry default `massoud_1985` (D-4); the example recipe pins `icf_massoud` and is unchanged.
- Pairing rule (ch02): a `massoud_1985*` thin set supplies the dry B and B/A as well as C2. Naming such a thin set together with an explicit `oxidation.dg.dry` is rejected; provenance records the dry entry as "via oxidation.thin pairing rule".
- Fit branch: `massoud_1985_fit` uses the p.1751 low-temperature fit for T <= 1000 C (the whole 800-1000 C range); the high-temperature branch is stored, never selected inside the range.
- Refusals: Massoud sets outside 800-1000 C (Part I range), at P != 1 atm (C-23) and for (110) (stored, not used: no (110) B, B/A in Table III), and for wet ambient. The 800-1000 C refusal also applies to dry steps of a recipe using a Massoud set.
- Time form (`thin_form: time_1987`, massoud1987 Table I): pairs only with Massoud's own B, B/A sets; refused with `icf_massoud`, and refused in recipes, because the closed form needs time from the start of oxidation at constant temperature. `two_exponential` is not implemented (L1 range only, C1 unverified; O4 open item).
- F4 table: the "ICF-literal eqs 6.15-6.16" column is not a registered set, so `test_f4_table_900_1000C` asserts the other five columns only.
- Vol I ch02 says the ICF dry row equals the PDG dry row "to 0.1 %". B agrees to 0.03 %, B/A differs by 0.16 % (1.04e5 x 60 = 6.24e6 against 6.23e6). The test asserts B within 0.1 % and records the B/A ratio exactly; the stated tolerance is not loosened. Proposed register entry C-48: ch02 text should say 0.2 % (or "B to 0.1 %").
- Fig. 5 (O5): eye-read points live in `tests/data/massoud1987_fig5_eyeread.yaml` (status eye-read, +/-5 A), X0 = 20 A as in tcad-plan `figures/src/massoud_pairing.py`; tolerance class T5 (4 % per point), `icf_massoud` recorded as low by 4-25 %. Tests run (not skipped) under the `eyeread` marker, since T5 is now a stated design tolerance (C-01 stays partly open until a digitised set exists).
- Hygiene: `tests/test_docs_hygiene.py` greps for the withdrawn 3.20 nm figure and records the documented non-benchmark: the ICF + C2 pairing reaches 3.20 nm from 0.6 nm after 42.01 min at 800 C.
Consequence: 34 new tests (100 total); O3-O5 specs implemented.
Register: C-01, C-03, C-23, C-26, C-40 (via D-4), C-43; proposed C-48.

## D-15 oxidation: O6-O7 OED selectors, scenario labels and generators
Context: implementing O6 (OED) and O7 (capability). The specs fix the defaults; a few interface details are open.
Options and choices (each a design choice unless a source is named):
- OED data: AM82 K_I/C_I*, f_I, tau_V and ICF Table 7.4 f_I move to `data/oed.yaml` with source and status; values unchanged. Untabulated temperatures now raise `RefusalError` (a ValueError, so v1 guards still catch it).
- Thin set in OED: `growth_history`, `average_supersaturation`, `vacancy_response` and `average_enhancement` take `thin_set`; without it the v1 `use_massoud` meaning applies (`icf_massoud`), so `python oed.py` output is unchanged. `massoud_1985*` sets refuse 1090 and 1100 C (outside 800-1000 C), so the Table I rerun under `massoud_1985` covers the 1000 C columns only.
- Table I under `massoud_1985` (C-40): reported, not asserted (no second script yet). Phosphorus 1000 C column: -3.9, -8.5, -9.8, -8.1, -1.9 % at 5, 10, 20, 30, 60 min, worst 9.8 %, against 13.1 % worst for `icf_massoud` on the same column. Recorded in PROVENANCE.
- f_I sets: `oed.f_I` is `am82` (default) or `icf`; an enhancement with `icf` is refused (C-20: no supersaturation set fitted with it). The v1 `f_i=` numeric override stays for legacy callers; it is an explicit user value, not a named set.
- Species-temperature pairing (AM82 Table III): `average_enhancement` refuses P or B away from 1000 C, As away from 1090 C, Sb away from 1100 C.
- Scenario labels (C-24): `monte_carlo` returns samples labelled `B_isothermal_soak`, `recipe_monte_carlo` `A_whole_recipe` (an ndarray subclass); `capability` copies the label into its result and refuses unlabelled samples or a mismatched explicit label.
- Generators: both samplers take `rng` (a `numpy.random.Generator`); the v1 `seed` argument builds a local Generator, never the global one, so seeded results are identical to v1.
- Inputs: n < 1, negative sigmas and `tol_frac` <= 0 raise ValueError.
Consequence: 18 new tests (118 total); text report and `python oed.py` output unchanged (diffed). All F6_cpk.py numbers reproduce with the same seeds: 0.637, 0.777, 1.896, 0.279 (Cp 0.646), isothermal 0.467 (0.462-0.473), nominal 0.7381 um.
Register: C-20, C-24, C-35, C-40, C-44.

## D-16 oxidation: O8 export contents, OED block and docs
Context: implementing O8. The spec was draft because Vol I does not say what mesh and species the oxidation writer emits, gives no dose tolerance and no `method` vocabulary. Accepted under the maintainer's delegation with the choices below (each a design choice unless a source is named).
Options and choices:
- Structure contents: A layers-only file (breaks the schema, which requires `/mesh/x` and a field); B invent a dopant model here (out of scope: segregation and OED profiles are the implant repo's); C the wafer after oxidation: a uniform substrate doping from the recipe on a depth mesh, plus the layers. Chosen C. The recipe declares `conditions.substrate {species, concentration_cm3}` (recipe schema 1.1, an optional key, so MINOR; 1.0 recipes stay valid and a 1.0 recipe with the key is refused). Without a substrate the structure writer refuses; `thermal_history.json` needs none. Mesh 0-2 um, 201 nodes (a uniform field is exact on any mesh). The sidecar warns that no redistribution is modelled.
- `x_original_surface` = -(0.44 x final oxide thickness), the spec equation; with a bare start it equals the recipe's silicon consumed (326 nm for the example).
- Dose tolerance (ch01 invariant 4): class T6, relative 1e-10 (the trapezoid integral of a uniform field is exact). net_doping: relative 1e-12 (ch01).
- OED block: AM82 measured K_I/C_I* in dry O2, so the block is computed only for a dry step held at 1000, 1090 or 1100 C, as the eq 5a time average of eq 15 over that step using the recipe's own growth rate (method `am82_eq5a_dry_step_average`); otherwise null with a reason that names the steps. The wet 1000 C example therefore gets null ("AM82 K_I/C_I* was measured in dry O2"). For a 60 min dry 1000 C recipe the block gives 9.2668, within 4e-5 of the O6 module's 9.2664.
- `thermal_history.json` also carries `growth_rate_um_min` (np.gradient of x), the growth rate ch01 says the implant repo's segregation solver takes.
- HDF5: h5py is an optional extra `export` (also in `dev`, so CI runs the HDF5 tests). It could not be installed in the container that wrote this entry, so the three HDF5 tests (hash, round trip, reader refusals) ran first in CI; the payload, version and units rules are tested without h5py.
- V_bi integration row: owned by the device repo (ch05 places the integration test there); not tested here.
- Docs: README cites plummer2023icf (CUP 2023; online Dec 2023, hardback Jan 2024; C-09); every Cpk paragraph names its scenario (C-24), and the fig05 / fig09 titles now name scenario A / B (fig09 samples the isothermal soak against the recipe's +/-2 % target, as in v1). Figures regenerated. CI regenerates them and diffs the text report against `tests/data/text_report_expected.txt` (V5); PNG pixels are not diffed (they differ across matplotlib versions).
- The O2 test that pinned the recipe schema version moves from 1.0 to 1.1 with this entry.
Consequence: `io.py`, `adapters.py`, `examples/example_dry_1000C_export.yaml`, CHANGELOG.md, CITATION.cff; 17 new tests (135 total, 3 need h5py).
Register: C-09, C-11, C-22, C-24, C-31, C-35.

## D-17 oxidation: repository layout and one-command install
Context: the maintainer asked for a tidier tree and an install that needs no separate requirements file. The implant repo gets the same layout from the same written layout note, so the two process repos read alike.
Options: A keep the flat root (v1 adapters, `figures/`, `requirements.txt` beside the package); B the shared layout: library in `src/`, tests in `tests/`, recipes in `examples/`, scripts in `scripts/` with the v1 scripts in `scripts/legacy/`, generated figures in `docs/figures/`, specs and the agent files where the plan's tools read them (none of these options has a source; layout is a design choice).
Chosen: B.
- Moved: `deal_grove_oxidation.py`, `oed.py` -> `scripts/legacy/` (same names); their helpers `tests/_legacy_selftests.py`, `tests/_legacy_oed_report.py` -> `scripts/legacy/`; `figures/make_figures.py` -> `scripts/legacy/_legacy_figures.py` (the v1 report and the eleven v1 figures, code unchanged); the PNGs -> `docs/figures/`; `tests/data/text_report_expected.txt` -> `tests/data/legacy_report_expected.txt`. Removed: `requirements.txt` (pyproject is the one dependency list) and the untracked root `__pycache__`.
- The legacy commands print byte-identical text from the new paths (`python scripts/legacy/deal_grove_oxidation.py`, `python scripts/legacy/oed.py`, compared with `cmp` against the output captured before the move). One output change: the legacy script writes its eleven figures to `build/legacy_figures/` (git-ignored) instead of the root `figures/` folder, which no longer exists; the report text does not print the path.
- Tests reach the v1 adapters through `scripts/legacy` on the test path (conftest); nothing in `src/` imports them. Ruff's isort is told the adapter names are first-party so import order did not change.
- Extras: `plot`, `export`, `interactive` (matplotlib, ipywidgets), `all`, `dev` (= all + pytest + ruff). The example recipes ship inside the wheel as `src/oxidation_kinetics/data/examples/*.yaml`, reached with `oxidation_kinetics.examples.path(name)`; `examples/` stays the human-facing copy and a test keeps the two byte-identical.
- No console entry point is added: the package must not print (O1 layout test), and the recipe runner is three lines of Python.
Consequence: CI paths change (legacy step runs and diffs the v1 report; V5 step checks the figures folder). `.agent/config.json` now indexes `src/`, `scripts/`, `tests/` and `docs/` for ctx.py. 138 tests (3 need h5py).
Register: none.

## D-18 oxidation: one regenerated figure set and three animated demos
Context: the eleven v1 figures mixed styles, and several showed v1 pairings only. Vol I ch02 (figure and demo plan, table of the v1 figures) says which to keep, replace and add. The implant repo uses the same written style (one STYLE dict, palette, data-marker style, footnote), so the two repos look alike.
Options and choices (each a design choice unless a source is named):
- One generator, `scripts/make_figures.py`, writes twelve figures `docs/figures/fig01..fig12_*.png` in README order and prints the V5 report (file, title, key numbers at 6 significant digits). CI diffs that report against `tests/data/figures_report_expected.txt`; PNG pixels are not diffed. The v1 report keeps its own diff (`tests/data/legacy_report_expected.txt`, D-17).
- Disposition of the v1 figures (Vol I table): fig01 Arrhenius kept, now with every named set (pdg2000, pdg2000_h2o, pdg2000_wet_o2, massoud_1985, massoud_1985_fit over their 800-1000 C range); fig02 kept; new fig03 parameter-set deltas (60 min thickness and percent difference from icf); fig04 orientation and consumption kept; fig05 thin oxide replaced (below); fig06 furnace recipe regenerated from `examples/example_wet_1000C.yaml` through `run_recipe` (temperature and thickness, ambient shaded; the v1 growth-vs-Dt share panel is dropped, the shares stay in the v1 report); fig07 design chart and fig08 recipe design map kept; fig09 Monte Carlo histograms kept, labelled scenario A; fig10 replaces the v1 Cpk-vs-temperature-control figure with both scenarios (A: whole recipe, +/-2 % of 0.7406 um; B: isothermal soak, +/-2.5 % of 0.7381 um, as in the Vol I table of the two scenarios), each at sigma_P 1 % and 0.1 %, 20 values of sigma_T from 0.1 to 3.0 C, N = 20 000, seeds 2000+i (A) and 3000+i (B); the v1 ppm panel is dropped; fig11 tornado kept; fig12 OED rerun with the set named per curve.
- Thin-oxide figure: Vol I draws 0.6 nm starts to 75 min; to overlay the eye-read Massoud 1987 Fig. 5 points (tests/data, +/-5 A) the figure uses the conditions of that data file instead (20 A start, the Fig. 5 time spans at 800, 900, 1000 C). Curves: the plan's four (none, icf_massoud, massoud_1985_fit, the 1987 time form on massoud_1985) plus the default massoud_1985, which the O5 benchmark tests; markers in the massoud_1985 colour. Worst massoud_1985 deviation from the points: 2.2, 3.2, -2.0 % (report).
- OED figure: left, the supersaturation under massoud_1985, icf_massoud and none against AM82 Table I (P, 1000 C); right, P and B at 1000 C under massoud_1985 and As (1090 C), Sb (1100 C) under icf_massoud, because massoud_1985 refuses above 1000 C; a refused combination is not plotted.
- Wet below 900 C (C-04): shaded in fig01 and fig03, dotted and faded in fig07, hatched in fig08, using `WET_TABLE_VALID_MIN_C` from the package.
- fig07 dry curves use icf_massoud (it covers 800-1200 C; massoud_1985 refuses above 1000 C); named in the legend.
- Colours follow the parameter-set name in every figure and demo (icf blue, pdg2000* red/amber, massoud_1985 teal, massoud_1985_fit purple, none grey dashed); a reference or alternative curve is dashed; measured points are open markers.
- Demos (`scripts/make_demos.py`, PillowWriter, fixed seeds): `demo_recipe_growth.gif` (example recipe with an ambient banner and a cross-section showing 44 % below the original surface), `demo_cpk_vs_sigma.gif` (both scenarios, sigma_P 1 %, 60 frames, seeds 4000+i and 5000+i), `demo_massoud_switch.gif` (dry 900 C, thin sets none and icf_massoud, which share the ICF B and B/A so that only the C2 term differs, with the rate components against thickness). Vol I says demo renders should not live in git history; they are committed because the README shows them (departure noted here). Each must stay under 2 MB (test); today 0.2-0.5 MB.
Consequence: `figures/` content replaced by `docs/figures/` (12 PNG, 3 GIF); new CI steps "Figures regenerate (V5)" (report diff) and "Demos regenerate" (one Python version); `tests/test_figures_report.py` keeps the report, the generator and the committed files in step. Every plotted number comes from the package or a sourced data file.
Register: C-04, C-24, C-40, C-43.

## D-19 oxidation: README rewrite, notebook plot functions, Colab and Binder
Context: the maintainer asked for more visuals and interactivity and for a README that reads like the implant repo's. The shared layout note fixes the README skeleton and the try-out route (notebook, Colab, Binder); a few points it leaves open.
Options and choices (each a design choice):
- `src/oxidation_kinetics/interactive.py` holds five plot functions (`growth_curve`, `compare_sets`, `thin_regime`, `recipe_profile`, `cpk_vs_sigma`) that take slider values and return a matplotlib Figure built with `matplotlib.figure.Figure` (no pyplot state). matplotlib is imported inside the functions, so importing the package never loads it. The O1 layout test that bans "matplotlib" in `src/` now exempts this one file and a new test checks it has no module-level matplotlib or ipywidgets import and that `import oxidation_kinetics.interactive` leaves matplotlib unloaded; the ban on `print(` still covers it. Options were A keep the ban and put the functions in `scripts/` (then a Colab install could not import them) or B this narrow exemption; chosen B.
- A refused combination returns a figure that states the package's own refusal message instead of raising, so a slider can be dragged anywhere; `compare_sets` lists refused sets under the plot. Wet below 900 C is drawn with the extrapolation note.
- `recipe_profile` varies the shipped example recipe (soak temperature: every temperature equal to the wet step's, as the v1 design map did; wet duration; thin set) and runs it through `run_recipe`, so validation and refusals are the recipe engine's. `thin_regime` draws the chosen thin set against the same set's B, B/A without C2 (`rate_constants(dg_set=...)` closed form).
- Slider start values: `compare_sets` starts at 120 min because 60 min at 1000 C dry is a step of the export example, which the O2 recipe-literal guard rejects in `src/` (D-10, D-13).
- Notebook `examples/notebooks/explore_oxidation.ipynb` (nbformat 4, no outputs): a guarded first cell installs the package on Colab with the PEP 508 direct-reference form `oxidation-kinetics-sim[interactive] @ git+https://...` (the `#egg=name[extra]` form is deprecated by current pip); `.binder/postBuild` installs `.[interactive]`, `.binder/runtime.txt` pins python-3.12. Tests check the JSON, that no outputs are stored and that every `ox.<name>` the notebook calls exists. ipywidgets is not installed in the container that wrote this entry; the notebook's code cells were run with a stand-in for `interact` that calls each function with the slider start values (all five returned figures).
- README rewritten to the shared skeleton (description and hero GIF, install, try without installing, quick start, one section per model with a set table and captioned figures, refusals, layout, testing, provenance and suite). The longer v1 README text moved to `docs/models.md`; `docs/parameter_sets.md` lists every registered set (a test keeps it equal to the registry). The quick-start output blocks were produced by running the snippets from a directory outside the repository against an installed copy of the package (see the report of this change for how it was installed); the `structure.h5` line needs h5py and was not run.
- The v1 README's "15 checks" is corrected to the 14 self-test blocks counted in D-12.
Consequence: new tests `test_interactive.py`, `test_notebooks.py`, `test_docs_sets.py`, one new layout test; `interactive` and `all` extras used by Binder and Colab.
Register: C-04, C-24.

## D-20 oxidation: paper-style figures in Computer Modern, captions moved to the README
Context: the maintainer asked for figures that look like figures in a printed research paper, set in Computer Modern as LaTeX output is, and for captions that read as written by a person. The implant repository makes the same change from the same instructions, so both repos share one style module.
Options and choices (each a design choice):
- `src/oxidation_kinetics/paperstyle.py` (identical copy in both process repos; do not edit one copy alone) replaces the STYLE, PALETTE and DATA_MARKER definitions of D-18 in `scripts/make_figures.py`, `scripts/make_demos.py` and `interactive.py`. With LaTeX and cm-super installed, `apply()` turns on `text.usetex`; without them (CI, Colab, Binder) it falls back to matplotlib's own Computer Modern (`mathtext.fontset = "cm"`, `cmr10`). `PAPERSTYLE_USETEX=0` forces the fallback. matplotlib is imported only inside its functions; the O1 layout test exempts it as it exempts `interactive.py` (D-19) and checks both for module-level matplotlib imports.
- Journal conventions: no title and no source footnote inside a figure, no explanatory text boxes (a short label on a curve or region stays where it replaces a legend), inward ticks on the full box, no grid, legends in a thin black frame placed off the data, axis labels as words with a symbol and the unit in parentheses, symbols and units written as LaTeX math, set names in typewriter type through `setname()`. Widths: 3.4 in (one panel), 5.0 in (larger single figures and stacked panels), 7.0 in (side-by-side panels, labelled (a), (b), (c)). Same twelve figures, stems and plotted data as D-18.
- Each figure is written as `docs/figures/<stem>.pdf` (vector, no creation date) and `<stem>.png` (300 dpi). The README embeds the PNG and links the PDF. The text that sat in each figure's title and footnote moved to the README caption under the figure.
- The V5 report keeps every number line and the file line (`<stem>.png`); each figure's title line is replaced by a `caption:` line (a short plain caption) and a `source:` line (the former footnote), and the header line names them. The report is identical with LaTeX and with the fallback (checked with diff). `tests/data/figures_report_expected.txt` was regenerated after checking that only those lines changed.
- Demos: 5.0 in wide at 120 dpi, no titles or footnotes (an in-axes label gives the step and temperature, the temperature sigma, or the time); the GIF budget per file is tightened from 2 MB (D-18) to 1 MB; today 0.20 to 0.42 MB.
- `interactive.py` calls `paperstyle.apply(usetex=False)` at the start of each plot function, so notebooks get the same look without LaTeX and stay fast when a slider moves; the numbers that sat in titles now sit in legend entries or a small in-axes label.
- Overlap of legends, labels and data was checked with a script over every figure in both text modes (legend and text boxes against line points and bars, text against text); the committed PNGs were looked at only in part.
Consequence: new `tests/test_paperstyle.py`; `tests/test_figures_report.py` checks the caption and source lines, a PDF per PNG, README figure links and the 1 MB demo budget; `tests/test_interactive.py` checks the shared style instead of a copied STYLE dict. Figures regenerate with `python scripts/make_figures.py` (LaTeX used when installed).
Register: none.

## D-21 oxidation: Okabe-Ito palette, thinner lines and six redrawn figures
Context: the maintainer compared four palette mockups and picked Okabe-Ito, asked for vivid colours and thinner lines, and found several figures weak (a long legend in Figs. 1 and 3, a tall clumsy Fig. 6, ten curves in one panel in Fig. 7, heavy histogram fills in Fig. 9). The implant repository takes the same `paperstyle.py`.
Options: (1) Ink (black and greys with one accent); (2) Okabe-Ito (blue, vermillion, bluish green, orange, reddish purple, grey); (3) Tol muted; (4) a blue ramp with one accent colour.
Chosen: Okabe-Ito, with viridis for sequential maps, data lines at 0.8 pt (`ps.LW`), reference lines at 0.5 pt (`ps.LW_THIN`), nothing thicker than 1.0, legends without a frame, and tints made from the palette with `ps.tint` instead of hard-coded greys.
Consequence: in `scripts/make_figures.py` and `scripts/make_demos.py`: Figs. 1 and 3 give each parameter set its own colour, with ambient by line style (dry solid, wet dashed) and two compact legends in free space; Fig. 6 is 5.0 in wide with a short temperature panel over the oxide panel, ambient names inside the bands and the final thickness annotated in the axes; Fig. 7 is two panels (dry, wet) sharing the y axis, temperatures on a viridis ramp and written at the line ends, the extrapolated wet curve dotted; Fig. 9 has tinted fills with a thin step outline, the fitted curve, LSL and USL labelled once and Cpk as text in each panel; Fig. 10 labels its four lines directly; Fig. 11 has thinner bars in one colour with the values at the bar ends; Fig. 12 and Fig. 1 to 3 legends sit in free space chosen by a script (`clear_legend`); Fig. 8 keeps its map with thinner contours. New `scripts/check_figure_overlap.py` checks legends and labels against line points, bars and each other in memory (0 overlaps). The V5 report is regenerated; only the Fig. 10 caption line changed, every number is identical. README captions of Figs. 1, 3, 6, 7, 9 and 10 updated.
Register: none.

## D-22 oxidation: palette without orange, Fig. 8 redrawn
Context: after D-21 the maintainer found the orange and blue pairs unpleasant (first GIF, Fig. 6) and Fig. 8 the weakest figure.
Options: (1) keep Okabe-Ito and avoid the orange slots by hand; (2) replace vermillion and orange in the shared palette.
Chosen: (2). `PALETTE` is blue and bluish green from Okabe-Ito, magenta and violet from the IBM design palette, sky blue and grey; `ps.ramp_cmap()` (white, sky, blue, violet, magenta) replaces viridis and plasma in Figs. 7 and 8. Design choice.
Consequence: Fig. 8 uses banded fill at the contour levels, dark labelled contours, a colour bar ticked in nm and µm, a faded band with a dashed edge for the wet extrapolation below 900 °C, and the recipe point labelled with its thickness. Fig. 7 temperatures follow the ramp. Ambient tints in Fig. 6 and the GIFs come from magenta and blue. `paperstyle.py` stays identical with the implant repo. The V5 report is unchanged.
Register: none.

## D-23 oxidation: live slider page, lowercase repo name, 2.0.0 release
Context: the maintainer found the Colab and Binder buttons broken, disliked the long install lines, and asked for a lowercase repo name, a page with sliders that needs no install, front-page polish, a citable release and links between the two process repos (2026-12-03).
Options: page A precomputed curves drawn in JavaScript; B the package itself running in the browser with Pyodide, calling the `interactive` plot functions of D-19. Buttons A repair Colab and Binder; B replace them with the live page.
Chosen: B and B. Design choice. `site/` (index.html, app.js, worker.js, style.css; identical in both process repos) loads Pyodide 0.29.5 in a web worker, installs the wheel built by `.github/workflows/pages.yml`, and redraws a panel as PNG when a control is released; `scripts/make_site.py` holds the panels (same functions and ranges as the notebooks) and writes `site/panels.json`. The README leads with the live page and installs with one plain `pip install git+...` line; extras are named as packages. Repo links use the lowercase name. Version 2.0.0 (was 2.0.0.dev0), with `date-released` and the page URL in `CITATION.cff`. `docs/social_preview.png` is the 1280x640 card for the repository settings. Twin entry: D-33 in the implant repo.
Consequence: new `tests/test_site.py` (every panel draws with its starting values, controls start inside their ranges, the page and front matter name no private repository). The `.binder/` setup and the Colab cell in the notebooks stay for anyone who opens a notebook there, without README buttons. Turning Pages on (Source: GitHub Actions), the rename itself, the description, topics and preview image are repository settings the maintainer sets.
Register: none.

## D-24 oxidation: PDFs in docs/figures/pdf/, Binder setup removed, plainer prose
Context: the maintainer found the folders messy and asked to drop text that describes how the repository was made rather than what it holds (2026-12-03).
Options: (1) leave the layout and wording; (2) move the PDF copies of the figures into a subfolder, drop the unused `.binder/` setup and cut the styling and history remarks from the README, docstrings and comments.
Chosen: (2). `paperstyle.save` writes the PNG to the output folder and the PDF to its `pdf/` subfolder (the file stays identical in both process repos). Specs, `DECISIONS.md` and `PROVENANCE.md` stay at the top level, where the suite's tooling reads them. Twin entry: D-34 in the implant repo.
Consequence: README PDF links point to `docs/figures/pdf/`; the figure tests look there; the notebook intro no longer mentions Binder. The V5 report is unchanged.
Register: none.

## D-25 oxidation: rigor layer R1 (provenance chains, pint units, SymPy re-derivations, source uncertainty)
Context: the maintainer picked four checks for the code (2026-12-04): machine-checked provenance for every constant, units as types, independent symbolic re-derivations, and published uncertainties carried into results. Spec `specs/R1_rigor_layer.md` (draft).
Options: records A in PROVENANCE.md prose, B one machine-readable record per number or table in `data/provenance.yaml`; units A a hand-written quantity class, B pint (pure Python, one dependency, offset-aware Celsius); CI A fail on every open failure, B a ratchet: the checker lists every failure by name and the test fails on any new one or any listed one that now passes; uncertainty A Monte Carlo only, B first-order propagation, checked against Monte Carlo in a test.
Chosen: B, B, B, B. Design choices. Records hold the printed text and units, and the checker converts with pint, so a per-hour value read as per minute, a miscopied digit or a wrong loader factor breaks the chain. Records backed by the tcad-plan constants table get their source fields from its `tools/provenance_sync.py`. A record reads "verified in print" only with a page-image verification (registry VR/VP row, or this pass: ICF p.264, Massoud 1985 Table III and Part I Table I, AM82 p.6790 viewed 2026-12-04). Values a page does not show an uncertainty for read `not_stated` only where that page was viewed; the rest read `not_read` and fail. Disputed values keep their code value and fail as DISPUTED until the register decides. Tolerances in the R1 tests are design choices (spec benchmark table). The checker, `units.py` and the ratchet test are kept identical in both process repos. Twin entry: D-35 in the implant repo.
Consequence: new dependency pint (sympy in dev only); 13 + 10 + 13 + 4 new tests; CI prints the provenance report. Today 79 of 207 numbers pass; 74 named failures are listed in `tests/data/provenance_known_failures.txt`. `rate_constants` gains an optional `params` override. No model output changes.
Register: proposed entries for AM82 Table I (two cells) and the Si consumed fraction (A1 audit); none edited here.

## D-26 oxidation: agent notes removed from the public repository
Context: the maintainer asked to remove `CLAUDE.md` and `.agent/` (2026-12-04).
Options: (1) keep them; (2) remove both.
Chosen: (2), the maintainer's choice. The working rules for coding agents stay with the suite's plan, outside this repository. Twin entry: D-36 in the implant repo.
Consequence: README layout and the ruff exclude no longer list `.agent/`; specs that cited `CLAUDE.md` now cite the README or Vol I ch01. Earlier DECISIONS and CHANGELOG entries that name those files are left as written.
Register: none.

## D-27 oxidation: AM82 Table I corrections, input refusals, Fig. 5 start thickness
Context: a source re-check (tcad-plan research/1203/R1-oxidation.md, 2026-12-04) opened the page images. AM82 Table I (antoniadis1982 PDF p.4) prints the third boron row at 15 min (code had 20) and the arsenic 60-min supersaturation as 3.36 (code had 3.16). massoud1987 p.3416 gives the native oxide as "typically 10-15 A"; the Fig. 5 test started at 20 A, the only range where it passed the 4 % bound. The README promises refusal outside the sources' range, but 1500 C, a negative start thickness and a negative time were accepted.
Options: Fig. 5 start: A keep 20 A (outside the print); B 12.5 A with the printed 10-15 A run at both ends (source: massoud1987 p.3416). Range: A per-set ranges (no printed range for ICF/PDG); B one Deal-Grove range from dealgrove1965 (700-1200 C, p.3773, text).
Chosen: B and B. Fig. 5 points must lie within the model band over 10-15 A widened by the T5 4 % and the +/-5 A reading uncertainty in quadrature; the comparison is labelled a consistency check, since Massoud fitted his B, B/A on these runs. Deal-Grove sets refuse outside 700-1200 C; wet 700-900 C stays the flagged extrapolation (C-04). Time must be positive and the start thickness non-negative.
Consequence: AM82 boron is no longer skipped in test_am82_table_i_supersaturation (worst icf_massoud error 13.1 %, inside rel 0.15); new test_inputs_outside_the_sources_are_refused; figures report Fig. 5 block regenerated (start 12.5 A; massoud_1985 worst -7.8 % at 800 C, 100 min, within the widened band); fig05 and fig12 redrawn.
Register: C-01, C-43 (proposed updates in the R1 report). Si consumed fraction (0.44 vs 0.455) and the wet ICF/PDG gap (C-03) are left as documented disputes, not changed here.
