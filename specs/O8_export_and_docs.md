Milestone: O8
Status: implemented

# export: `structure.h5` + JSON sidecar, `thermal_history.json`; docs cleanup; figures regenerate

## Purpose
Write the suite integration files: `structure.h5` with its `structure.json` sidecar (schema 1.0, ch01 tab:suite:h5), and `thermal_history.json` for the implant repo (ch01 §Thermal history). Finish the documentation checklist (ch02 §Documentation cleanup), and make every figure regenerate from a clean checkout. Serves milestone O8, gate V5 and the cross-repository integration test (Vol I ch05 tab:ms-ox, §The V1-V5 gates).

## Equations
1. `x_original_surface` = -(0.44 x oxide_thickness) relative to the current Si/SiO2 interface (ch01 tab:suite:h5: "negative by the silicon consumed"; 0.44 from ch02 §Substrate consumption).
2. `oed_supersaturation` value from O6 eq 3 at the recipe temperature, or null with a reason.
3. Contract invariants (ch01 §Versioning): `net_doping` = signed sum of species; stored dose = integral of C dx.

## Interface
- `write_structure(result, path)`, `write_thermal_history(result, path)` in `io.py`. Only `adapters.py` converts to cm, s, K.
- `structure.h5`: root attrs `schema_version`, `producer`, `sidecar_sha256`, `dimension`; `/mesh/x` (um), `/fields/<species>`, `/fields/net_doping` (cm^-3, `activation = "assumed_full"`), `/layers/oxide_thickness` (um), `/layers/x_original_surface` (um), optional `/fields/interstitial_supersaturation`.
- Sidecar: keys as in the ch01 example (`schema_version`, `kind`, `producer`, `recipe` with sha256, `constants`, `parameter_sets` with source/locator/status, `units`, `fields`, `warnings`, `checks`).
- `thermal_history.json`: arrays `t_min`, `T_C`, `x_oxide_um`; `oed_supersaturation` = {`value`, `temperature_C`, `method`} or null with a reason when T is not 1000, 1090 or 1100 C.
- Version rule: MAJOR.MINOR; the reader refuses another MAJOR, a higher MINOR, or a different `units` entry.
- No imports from other suite repos (C-22); coupling is the files only.

## Parameters
| symbol | value | unit | source key + locator | status |
| --- | --- | --- | --- | --- |
| schema_version | 1.0 | - | ch01 tab:suite:h5 ("spec") | design choice |
| Si consumed fraction | 0.44 | 1 | plummer2023icf ch 6; `mat.Nsio2.molecular`, `mat.Nsi.diffusion` (unverified) | second-hand |
| net_doping consistency | relative 1e-12 | 1 | ch01 §Versioning, invariant 3 ("spec") | design choice |
| dose tolerance | "a stated tolerance (spec)", no value | - | ch01 invariant 4 | design choice (open) |
| tabulated OED temperatures | 1000, 1090, 1100 | C | antoniadis1982 eq 5a via O6 | verified in print (see O6) |

## Benchmarks
| quantity | expected | tolerance | source or own-calculation script |
| --- | --- | --- | --- |
| 0.5 um oxide: Si consumed | 0.220 um (`x_original_surface` = -0.220 um) | not stated | `figures/src/ch02_ch03_checks.py` |
| example recipe: oxide / Si consumed | 0.7406 um / 326 nm | four digits (oxide, from O2) | `figures/src/F5_recipe.py` |
| units attribute equals sidecar entry, every dataset | true | exact | ch01 invariant 1 |
| `/mesh/x` strictly increasing, finite; species finite, >= 0 | true | exact | ch01 invariant 2 |
| net_doping vs signed species sum | equal | rel 1e-12 | ch01 invariant 3 |
| sidecar hash matches | true | exact | ch01 invariant 5 |
| writer round trip | arrays reproduced exactly | exact | ch01 invariant 6; ch02 gate (6) |
| reader refuses MAJOR / higher MINOR / units mismatch | refused, message names both versions | exact | ch01 §Versioning |
| thermal history for a recipe whose oxidation T is not 1000, 1090 or 1100 C | `oed_supersaturation: null` with a reason | exact | ch01 §Thermal history |
| integration: abrupt junction 1e16/1e17 written and read by device repo | V_bi = 0.77384 V | not stated | own calc `figures/src/F11_pn_equilibrium.py` (ch05 §gates); registry `bench.pn.Vbi` (recomputed VR#21) |
| figures regenerate from clean checkout | diff-checked against committed caption conditions | exact | ch05 V5 |
| 3.20 nm, "Cambridge, 2022", unlabelled Cpk in docs | absent | exact | ch02 §Documentation cleanup items 1, 3; gate (5); C-01, C-09, C-24 |

## Tests
- `tests/test_io_structure.py`: `test_units_attrs_match_sidecar`, `test_mesh_and_fields_valid`, `test_net_doping_is_signed_sum`, `test_dose_matches_integral` (skipped, naming the open dose tolerance), `test_sidecar_hash`, `test_structure_round_trip`, `test_reader_refuses_versions_and_units`, `test_x_original_surface_0p5um`, `test_example_recipe_consumption_in_file`.
- `tests/test_io_thermal_history.py`: `test_thermal_history_arrays`, `test_oed_block_null_off_table`, `test_oed_block_present_at_1000C`.
- `tests/test_docs_hygiene.py`: `test_no_3p20nm_benchmark`, `test_icf_citation_year`, `test_cpk_quotes_labelled`.
- Integration test (one, cross-repo, files only; lives in the device repo per ch05): `test_integration_abrupt_junction_vbi`.
- CI job: figure regeneration and diff (V5).

## Open items
- C-22 (open, decision): data-file handoff, not imports. Default: files only.
- C-11, C-31 (open / partly settled): no solubility limit; `net_doping` flagged `assumed_full`.
- C-09 (settled): cite plummer2023icf (online Dec 2023, HB Jan 2024), not "2022".
- C-01, C-24: docs hygiene rows (see O5, O7).
- The oxidation repo has no dopant-profile model, yet the schema requires `/mesh/x` and `/fields/*`. Vol I does not say what mesh and species the oxidation writer emits, for example a layers-only file or boron from the thermal budget. This blocks acceptance.
- The dose tolerance (invariant 4) has no value in Vol I. The 0.220 um row has no tolerance.
- The V_bi row is computed by the device repo from the file. Which repo's spec owns that benchmark is to be confirmed.
- The `oed_supersaturation.method` vocabulary is not defined.

## Acceptance (2026-12-02)
Accepted by Claude under the maintainer's delegation (the maintainer asked for open items to be resolved on judgement from the plan's research). Basis: each open item resolved in DECISIONS D-16; every benchmark row has a source, an own-calculation script or a tolerance class.
- Writer contents: uniform substrate from the recipe's `conditions.substrate` (recipe schema 1.1) on a 0-2 um, 201-node mesh, plus layers; refused without a substrate.
- Dose tolerance: T6 (relative 1e-10). 0.220 um row: T2.
- `method` vocabulary: `am82_eq5a_dry_step_average`; null with a reason for wet steps or untabulated temperatures.
- V_bi integration row: device repo.
- C-22 files only; C-11 / C-31 `assumed_full`; C-09 citation fixed.

## Implementation (2026-12-02)
`src/oxidation_kinetics/io.py` (`structure_payload`, `write_structure`, `read_structure`, `thermal_history`, `write_thermal_history`, `check_version`, `check_units`), `adapters.py`, `examples/example_dry_1000C_export.yaml`. Tests: `tests/test_io_structure.py` (payload rows, versions, units, substrate; three HDF5 rows need h5py), `tests/test_io_thermal_history.py`, `tests/test_docs_hygiene.py` (`test_icf_citation_year`, `test_cpk_quotes_labelled`). Numbers: 0.5 um oxide gives -0.220 um; example recipe 0.7406 um oxide, -326 nm original surface; dose 2e11 cm^-2 exact; OED block 9.27 for 60 min dry at 1000 C. CI job "Figures regenerate (V5)" diffs the text report.
