Milestone: O5
Status: implemented
# thin-regime benchmark: withdraw 3.20 nm; regress against eye-read Massoud 1987 Fig. 5

## Purpose
Remove the unsourced "3.20 nm at 75.06 min, 800 C, from 0.6 nm" benchmark from docs and tests, and replace it with the measured dry-O2 (100) thickness-time points of Fig. 5 of massoud1987, eye-read, until a digitised set exists. This is the only physics benchmark (not a regression) for the thin regime. Serves milestone O5, gate V2 (Vol I ch05 tab:ms-ox; ch02 §The 3.20 nm benchmark is dropped; appB tab:b-fig5).

## Equations
No new equations. The C2 thickness form of O4 (eq 2) with the B, B/A pairings of O3, integrated from the native-oxide start. The comparison metric is relative thickness error (model - point)/point at each eye-read time (ch02 tab:ox:pairing).

## Interface
- Benchmark data file `tests/data/massoud1987_fig5_eyeread.yaml`: temperature, time (min), thickness (A), reading uncertainty, `source: massoud1987 Fig. 5, p.3420`, `status: eye-read`.
- The test calls the public `simulate_isothermal` with `thin_set` in {`massoud_1985`, `icf_massoud`} and `thin_form: c2_thickness`, (100), 1 atm, dry.
- Start thickness: own calc used X0 = 20 A (`refs/sources_C_process.md` §1e); the print gives the native oxide as 10-25 A (appB tab:b-fig5). The value the tests use is still open.
- No new error conditions.

## Parameters
| symbol | value | unit | source key + locator | status |
| --- | --- | --- | --- | --- |
| reading uncertainty | +/-5 | A | appB tab:b-fig5 (eye-read from a 300 dpi render) | second-hand |
| native oxide start, measured series | 10-25 | A | massoud1987 Fig. 5 / p.3416 (appB, ch02) | second-hand |
| X0 used by the own calculation | 20 | A | `refs/sources_C_process.md` §1e | own calculation |
| C2, L2, B, B/A | see O4, O3 | - | O3, O4 Parameters | see O3, O4 |

## Benchmarks
Eye-read points, (100), dry O2, 1 atm (massoud1987 Fig. 5, p.3420; appB tab:b-fig5):

| quantity | expected | tolerance | source or own-calculation script |
| --- | --- | --- | --- |
| X, 800 C at 100 / 250 / 500 / 750 / 1000 / 1250 min | 85 / 150 / 240 / 325 / 395 / 468 A | +/-5 A reading; model tolerance not stated | massoud1987 Fig. 5 (eye-read) |
| X, 900 C at 18 / 50 / 100 / 200 / 300 min | 90 / 175 / 272 / 425 / 580 A | as above | massoud1987 Fig. 5 (eye-read) |
| X, 1000 C at 10 / 20 / 40 / 60 / 80 min | 170 / 265 / 415 / 540 / 670 A | as above | massoud1987 Fig. 5 (eye-read) |
| `massoud_1985` (nodes) + C2 vs points | within about 1-3 % (800 C), 3 % (900 C), 2 % (1000 C) | not stated | own calc, `refs/sources_C_process.md` §1e (no committed script) |
| `icf_massoud` vs points | 17-20 % low (800 C), 7-11 % (900 C), 5-13 % (1000 C) | documented, not a pass criterion | own calc, same (no script) |
| 3.20 nm in `src/`, `tests/`, README, docs | absent, except as a documented non-benchmark | exact | ch02 gate item (5); C-01 |
| `icf_massoud` time to reach 3.20 nm from 0.6 nm, 800 C | 42.01 min (documented to show it is not a 75.06 min benchmark) | not stated | `figures/src/ch02_ch03_checks.py` |

## Tests
- `tests/test_oxidation_massoud_fig5.py`: `test_fig5_800C_massoud_1985`, `test_fig5_900C_massoud_1985`, `test_fig5_1000C_massoud_1985`, `test_fig5_icf_massoud_is_low` (records the deficit, labelled cross-source).
- `tests/test_docs_hygiene.py`: `test_no_3p20nm_benchmark` (grep of `src/`, `tests/`, `README.md`, `docs/`).
- All Fig. 5 tests are marked `eye-read` and stay skipped, naming C-01, until either a digitised set or a maintainer-set tolerance exists.

## Open items
- C-01 (partly settled): 3.20 nm has no print source and is withdrawn. Test vectors still need a proper digitisation of Fig. 5a-c. Registry row `ox.bench.800C.75p06min.WITHDRAWN` is marked "never use as a test target".
- C-40 (open, decision): which pairing is default. The evidence favours `massoud_1985`; the decision is pending.
- C-43 (open): the time form is not used against the 800 C points.
- C-26 sub-item: the comparison was run with Table III nodes only. The Arrhenius fit (`massoud_1985_fit`) has not been compared with Fig. 5.
- The "within about 3 %" and "5-19 % low" rows have no committed own-calculation script, only a markdown note. This blocks acceptance.
- No model-versus-point tolerance is stated in Vol I. +/-5 A is the reading uncertainty, not a test tolerance. The start thickness X0 is not fixed by Vol I (own calc used 20 A).
- Observed 2026-12-01: `grep` finds no "3.20" in the current repo code, tests or README, so the removal part may already hold. The hygiene test still guards it.

## Acceptance (2026-12-02)
Status set to accepted by Claude under the maintainer's delegation, 2026-12-02 (the maintainer asked for open items to be resolved on judgement from the plan's research). Basis: every benchmark row now has a source or a named own-calculation script, and each open item above is resolved as listed here. Tolerances: rows marked TBD, not stated or blank take the class in `specs/README.md` (Tolerance classes, from tcad-plan `notes/TOLERANCES.md`); stated tolerances are unchanged.

- C-01: settled as a decision: 3.20 nm stays withdrawn; the hygiene test guards it.
- C-40: settled (D-4), `massoud_1985` default.
- C-43: time form not used against the 800 C points.
- C-26 sub-item: comparison uses the Table III nodes (the default set); `massoud_1985_fit` is not asserted against Fig 5.
- The "within about 3 %" and "5-19 % low" rows: own calculation, tcad-plan `figures/src/massoud_pairing.py` (worst 3.2 %; icf 5.1-19.6 % low). Tolerances T5: each point within 4 %; icf pairing low by 4-25 % at every point. X0 = 20 A (as in the script).

## Implementation (2026-12-02)
`tests/data/massoud1987_fig5_eyeread.yaml` (eye-read, +/-5 A, X0 20 A) and `tests/test_oxidation_massoud_fig5.py`
(`test_fig5_massoud_1985[800|900|1000]`, `test_fig5_icf_massoud_is_low`, marker `eyeread`), tolerance class T5: the
`massoud_1985` default within 4 % of every point, `icf_massoud` low by 4-25 %. `tests/test_docs_hygiene.py`: no 3.20 nm
benchmark anywhere; 3.20 nm is reached after 42.01 min (documented non-benchmark).
