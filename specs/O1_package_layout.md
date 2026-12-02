Milestone: O1
Status: implemented
# package layout: rename to `oxidation_kinetics`, src layout, ruff, CI, legacy adapter

## Purpose
Move the flat v1 repository (`deal_grove_oxidation.py`, `oed.py`, `test_oxidation.py`) into the `src/oxidation_kinetics/` tree of Vol I ch02 §Target package tree, add `pyproject.toml`, ruff and CI (ch01 §Repository hygiene standard), and keep the legacy public API importable through an adapter so nothing that passes today stops passing. No physics changes. Serves milestone O1, gate V1 (Vol I ch05, Table tab:ms-ox).

## Equations
None. O1 moves code; every equation keeps the citation it has in `PROVENANCE.md` (Ledger). A diff that changes a numeric result is out of scope for O1.

## Interface
- Package `oxidation_kinetics`; module map from ch02 §Target package tree: `rate_constants`, `dg_thickness_analytic`, `dg_time_for_thickness` -> `kinetics.py`; `massoud_delta_rate`, `simulate_isothermal`, `time_for_thickness_numeric` -> `thin.py`; `Segment`, `simulate_recipe` -> `recipe.py`; `VariationModel`, `monte_carlo`, `recipe_monte_carlo`, `capability` -> `capability.py`; `sensitivity_tornado` -> `sensitivity.py`; `fig_*` -> `figures/` (not in `src/`).
- Legacy adapter: `import deal_grove_oxidation as dg` and `import oed` keep working with the same names and return values (ch05 O1 row: "legacy API kept as adapter").
- Errors: `errors.py` with `RefusalError` (subclass of `ValueError`) and `ExtrapolationWarning` (ch02 §Public API). Existing `ValueError` guards must still be caught by `pytest.raises(ValueError)`.
- Units zone unchanged: um, min, C, eV (ch01 tab:suite:units). No parameter-set selectors yet (O3).

## Parameters
| symbol | value | unit | source key + locator | status |
| --- | --- | --- | --- | --- |
| k_B (repo today) | 8.617333e-5 | eV/K | repo `K_B`; ch01 tab:suite:modes (differs from exact by 3e-8 relative) | design choice |
| k_B (`exact` mode) | 8.617333262e-5 | eV/K | codata2022; registry `fund.kB.eV_K.exact` (unverified) | second-hand |
| kelvin offset | 273.15 | K | repo `C_TO_K`; ch01 tab:suite:modes | design choice |
| Python versions in CI | not set | - | ch01 §Tooling rules: "spec; decide once" | design choice (open) |

## Benchmarks
| quantity | expected | tolerance | source or own-calculation script |
| --- | --- | --- | --- |
| legacy pytest cases pass unchanged | 24 of 24 (21 functions, 2 + 3 parametrised) | exact count | repo `test_oxidation.py`; ch05 O1 row ("verified in session, repo test run"); ch02 tab:ox:legacy |
| inline self-tests converted one for one | 15 of 15 pass, printed assertions preserved | exact count | repo `run_self_tests` blocks 1-15; ch02 §Legacy tests carried over |
| `python oed.py` runs | exit 0 | - | repo CLAUDE.md "Run tests" |
| ruff lint and format | 0 violations | exact | ch01 §Tooling rules |
| no plotting or printing in `src/` | 0 `fig_*` / `print(` in `src/` | exact | ch01 §Target layout ("library only: no recipes, no plotting, no prints") |

## Tests
- `tests/test_oxidation.py`: the 24 legacy cases, moved unchanged (all existing names, e.g. `test_table_6_1_transcription`, `test_bias_separates_cp_and_cpk`).
- `tests/test_selftests_converted.py`: `test_selftest_01_ode_matches_closed_form` ... `test_selftest_15_*`, one per inline block.
- `tests/test_layout.py`: `test_legacy_adapter_imports`, `test_src_has_no_plotting_or_print`, `test_refusal_error_is_value_error`.
- CI job (`.github/workflows/ci.yml`): ruff, pytest, figure-script smoke test.

## Open items
- C-10 (open, decision): constants convention. Default used: `exact` (ch01 tab:suite:modes, recommended in appA). The repo's 8.617333e-5 stays bit-for-bit in O1; whether O1 or a later milestone switches it to 8.617333262e-5 is not assigned in ch05.
- ch05 does not say which milestone introduces `constants.py` with modes (ch02 tab:ox:findings lists it). Maintainer to assign.
- The CI Python version matrix is unset (design choice, needs a DECISIONS.md entry).

## Acceptance (2026-12-02)
Status set to accepted by Claude under the maintainer's delegation, 2026-12-02 (the maintainer asked for open items to be resolved on judgement from the plan's research). Basis: every benchmark row now has a source or a named own-calculation script, and each open item above is resolved as listed here. Tolerances: rows marked TBD, not stated or blank take the class in `specs/README.md` (Tolerance classes, from tcad-plan `notes/TOLERANCES.md`); stated tolerances are unchanged.

- C-10: settled, `exact` (D-5). O1 adds `constants.py` with modes `exact` (default, kB 8.617333262e-5 eV/K, T + 273.15; codata2022 p1, read 2026-12-02) and `book_examples`; the legacy 8.617333e-5 differs by 3e-8 relative and the 24 legacy tests must pass unchanged with the exact value.
- Which milestone introduces `constants.py`: O1 (D-5).
- CI matrix: Python 3.10, 3.11, 3.12, 3.13 on ubuntu-latest (design choice, D-6).
