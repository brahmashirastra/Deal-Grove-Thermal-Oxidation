Milestone: O2
Status: implemented
# recipe engine: recipes as YAML data, schema, validator; `default_recipe()` removed

## Purpose
Move the furnace recipe out of code: `default_recipe()` becomes `recipes/example_wet_1000C.yaml`, loaded with `yaml.safe_load`, checked against a JSON Schema plus semantic checks, then run by the engine. The function is deleted once an equivalence test passes. Serves milestone O2, gate V1 (Vol I ch05 tab:ms-ox; ch01 §Recipes as data; ch02 §Recipe engine).

## Equations
1. Segment growth, wet or dry: dx/dt = B(T(t)) / (2x + A(T(t))), state carried between steps (ICF eqs 6.9-6.11, plummer2023icf; ch02 eq:ox:dg).
2. Dry steps add the thin-regime term of the selected `oxidation.thin` set (see O4).
3. Boron thermal budget: (Dt)_total = sum over segments of the integral of D(T(t)) dt, D = D0 exp(-Ea/kT), over inert steps too (ch02 eq:ox:budget).
4. Silicon consumed = 0.44 x (N_SiO2/N_Si = 2.2e22/5.0e22; ICF ch 6, Fig 6.4; ch02 §Substrate consumption).
5. Inverse targeting: closed form t(x) = (x^2 + Ax)/B - tau with the thin term off; bracketed root find on the ODE with it on (ch02 §Targeting).

## Interface
- `load_recipe(path)`, `validate_recipe(dict)`, `run_recipe(recipe) -> result` with `final_um`, `segments`, `thermal_budget`, `provenance` (ch02 §Public API).
- Envelope keys (ch01 tab:suite:envelope): `recipe_version`, `name`, `description`, `units`, `constants_mode`, `parameter_sets`, `conditions` (orientation, `pressure_atm`, `initial_oxide_um`), `steps`, `outputs`.
- Step (ch02 §Step schema): `kind: furnace`, `duration` (min), `temp` or `temp_from` + `temp_to` (C, linear in a step), `ambient` in {inert, dry, wet}. Pressure is recipe-level only.
- Errors (ch01 tab:suite:validation): schema error with JSON path; non-positive duration or non-finite temperature -> `ValueError` naming the step; unknown ambient lists allowed values; unsupported orientation names supported ones; P != 1 atm with a thin set -> refusal; unregistered set name lists registered names; units block mismatch -> refusal. Wet below 900 C is a recorded `ExtrapolationWarning`, once per recipe. Whole-recipe rejection, never a partial run.
- Accepted set names: those of O3 and O4; the example file names `icf` (dry, wet), `icf_massoud` (thin), `icf` (boron).
- Output: every result carries the recipe hash (ch01 gate (e)).

## Parameters
| symbol | value | unit | source key + locator | status |
| --- | --- | --- | --- | --- |
| example recipe segments (push 10 min 800 C inert; ramp 20 min 800->1000 C dry; soak 150 min 1000 C wet; N2 10 min 1000 C inert; ramp 40 min 1000->800 C inert; pull 10 min 800 C inert) | - | min, C | repo `default_recipe`; ch01 §Example ("illustrative, not a process-of-record") | design choice |
| ODE rtol, atol, max step | 1e-8, 1e-12, duration/100 | - | repo `simulate_recipe`; ch02 §Algorithm | design choice |
| Si consumed fraction | 0.44 | 1 | plummer2023icf ch 6; registry `mat.Nsio2.molecular`, `mat.Nsi.diffusion` (unverified) | second-hand |
| boron D0 | 1.0 | cm^2/s | plummer2023icf Table 7.2, PDF p.321; registry `diff.icf.t72.B.D0_pre` (VR#2) | verified in print |
| boron Ea | 3.5 | eV | plummer2023icf Table 7.2, PDF p.321; registry `diff.icf.t72.B.D0_Ea` (VR#2) | verified in print |
| wet table lower bound | 900 | C | repo `WET_TABLE_VALID_MIN_C`; ICF ch 6 text (ch02 §Wet oxidation below 900 C) | second-hand |

## Benchmarks
| quantity | expected | tolerance | source or own-calculation script |
| --- | --- | --- | --- |
| example YAML final thickness | 0.7406 um | four digits (ch02 tab:ox:newtests) | repo `default_recipe` run; ch05 O2; `figures/src/F5_recipe.py` |
| inert segments grow | 0.00 nm each | exact | ch02 tab:ox:segments; `F5_recipe.py` |
| dry ramp growth / wet soak growth | 10.80 nm / 729.77 nm | not stated | own run, `F5_recipe.py` (ch02 tab:ox:segments) |
| Si consumed / above original surface, example recipe | 326 nm / 415 nm | not stated | `F5_recipe.py` (ch02 fig:ox:recipe caption) |
| boron (Dt)_total, example recipe | 1.436e-10 cm^2 (soak 88 %) | not stated | `F5_recipe.py` (ch02 §Thermal budget) |
| 0.5 um oxide: Si consumed / above | 0.220 / 0.280 um | not stated | `figures/src/ch02_ch03_checks.py` |
| isothermal wet: closed form vs ODE | agree | v1 self-test 1 tolerance | repo self-test 1; ch02 §Algorithm |
| target 0.300 um, wet 1000 C (100), bare | 37.99 min, round trip | not stated | `ch02_ch03_checks.py` |
| target 150 A, dry 900 C: thin on / off | 50.4 / 98.0 min | not stated | `ch02_ch03_checks.py`; repo README item 2 |
| recipe literal in `src/` | none found | exact | ch01 gate (a); ch05 O2 |
| each validation row of ch01 tab:suite:validation | rejected with the listed error | exact | ch01 tab:suite:validation |

## Tests
- `tests/test_recipe.py`: `test_example_recipe_final_thickness`, `test_recipe_inert_segments_grow_nothing`, `test_example_recipe_segment_growth`, `test_example_recipe_silicon_consumed`, `test_example_recipe_thermal_budget`, `test_isothermal_wet_closed_form_matches_ode`, `test_target_round_trip_wet_1000C`, `test_target_dry_900C_150A_thin_on_off`, `test_recipe_hash_in_provenance`.
- `tests/test_recipe_validation.py`: `test_recipe_rejects_unknown_key`, `test_recipe_rejects_nonpositive_duration`, `test_recipe_rejects_bad_ambient`, `test_recipe_rejects_unsupported_orientation`, `test_recipe_rejects_thin_set_off_1atm`, `test_recipe_rejects_unregistered_set`, `test_recipe_rejects_units_mismatch`, `test_wet_below_900C_warns_once`.
- `tests/test_no_hardcoded_recipe.py`: `test_no_recipe_literals_in_src`, `test_default_recipe_removed`.

## Open items
- Tolerances are not stated in Vol I for the segment, consumption, budget and targeting rows. The maintainer sets them (design choice, DECISIONS.md entry) before this spec can be accepted.
- C-04 (partly settled): wet below 900 C. Default: ICF wet set with an `ExtrapolationWarning`; no low-temperature wet set.
- C-23 (settled): thin-regime term refused at P != 1 atm.
- C-21 (settled): boron set is ICF Table 7.2 in both process repos.
- C-40 (open, decision): the example recipe pins `oxidation.thin: icf_massoud` so 0.7406 um stays a regression whatever the thin default becomes.
- Which grep patterns count as "recipe literals" for `test_no_recipe_literals_in_src` is not defined (design choice).

## Acceptance (2026-12-02)
Status set to accepted by Claude under the maintainer's delegation, 2026-12-02 (the maintainer asked for open items to be resolved on judgement from the plan's research). Basis: every benchmark row now has a source or a named own-calculation script, and each open item above is resolved as listed here. Tolerances: rows marked TBD, not stated or blank take the class in `specs/README.md` (Tolerance classes, from tcad-plan `notes/TOLERANCES.md`); stated tolerances are unchanged.

- Tolerances for the segment, consumption, budget and targeting rows: class T2 (quoted digits) against the repo values they quote; they are `regression` rows.
- C-04, C-23, C-21: defaults as listed above, unchanged.
- C-40: settled (D-4): thin default becomes `massoud_1985`; the example recipe pins `oxidation.thin: icf_massoud`, so 0.7406 um stays a regression of the legacy pairing.
- Recipe literals for `test_no_recipe_literals_in_src` (D-10): the function name `default_recipe`, and any segment tuple of the example file (temperature with its duration on one line, e.g. `1000` next to `150`) found by a regex built from the example YAML at test time, so the test follows the file.

## Implementation (2026-12-02)
`src/oxidation_kinetics/recipe_io.py` (load, validate, run, hash), `parameter_sets.py` (registry), `schemas/recipe_v1.json`;
example `examples/example_wet_1000C.yaml` (D-13: `examples/`, as ch05 and the coding contract say, rather than ch01's
`recipes/`). All benchmark rows pass in `tests/test_recipe.py`, `tests/test_recipe_validation.py` and
`tests/test_no_hardcoded_recipe.py`: 0.740569 um (0.7406), 10.799 / 729.771 nm, 325.9 / 414.7 nm, 1.43603e-10 cm^2
(soak 87.6 %), 37.9935 min, 50.37 / 98.04 min.
