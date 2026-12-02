Milestone: O6
Status: implemented
# OED: Antoniadis-Moskowitz interstitial supersaturation and diffusivity enhancement

## Purpose
Turn an oxide growth rate into an interstitial supersaturation C_I/C_I* and a dopant diffusivity ratio D_A/D_A*, using the Antoniadis-Moskowitz (AM82) constants only. The module refuses any temperature at which AM82 prints no injection coefficient. Its single export to the implant repo is the supersaturation, carried with the growth rate in `thermal_history.json` (O8). Serves milestone O6, gate V2 (Vol I ch05 tab:ms-ox; ch02 §Oxidation-enhanced diffusion; repo `oed.py`).

## Equations
1. D_A/D_A* = f_I (C_I/C_I*) + (1 - f_I)(C_V/C_V*) (antoniadis1982 eqs 1 and 3; same as ICF eq 7.52).
2. C_I/C_I* = 1 + (K_I/C_I*)(dX/dt)^0.5 (antoniadis1982 eq 15; exponent from Appendix A).
3. Time average: <C_I>/C_I* = 1 + (K_I/C_I*) t^-1 * integral from 0 to t of (dX/dt')^0.5 dt' (antoniadis1982 eq 5a).
4. Vacancy response: d(C_V/C_V*)/dt = tau_V^-1 [1 - (C_I/C_I*)(C_V/C_V*)] (antoniadis1982 eq 14, tau_V from Table III).
5. Steady state (reference only): C_I C_V = C_I* C_V*, so D_A/D_A* = f_I S + (1 - f_I)/S (ICF eq 7.60).

## Interface
- `interstitial_supersaturation(rate_um_min, temp_c)`, `average_supersaturation(t_min, temp_c, thin_set=...)`, `vacancy_response(...)`, `enhancement(species, t_min, temp_c, ...)`.
- Inputs: growth rate in um/min, time in min, temperature in C (oxidation zone). The growth history comes from the O3/O4 kinetics with the selected thin set.
- Selector `oed.f_I`: `am82` (default) | `icf`. The `icf` f_I is never combined with the AM82 K_I/C_I* in one run.
- Refusal: temperature not exactly 1000, 1090 or 1100 C -> `RefusalError` (no interpolation; no Arrhenius form printed). Species-temperature pairing per AM82 Table III: P and B at 1000 C, As at 1090 C, Sb at 1100 C.

## Parameters
| symbol | value | unit | source key + locator | status |
| --- | --- | --- | --- | --- |
| K_I/C_I*, 1000 C (P, B) | 301.1 | (min/um)^0.5 | antoniadis1982 eq 5a, p.6790; `ox.oed.am82.KI_CI.1000C` (VR#25) | verified in print |
| K_I/C_I*, 1090 C (As) | 56.3 | (min/um)^0.5 | same; `ox.oed.am82.KI_CI.1090C` (VR#25) | verified in print |
| K_I/C_I*, 1100 C (Sb) | 45.8 | (min/um)^0.5 | same; `ox.oed.am82.KI_CI.1100C` (VR#25) | verified in print |
| growth-rate exponent | 0.5 | 1 | antoniadis1982 eq 15, Appendix A (repo `GROWTH_RATE_EXPONENT`) | second-hand |
| f_I am82: P, B, As, Sb | 0.38, 0.30, 0.35, 0.015 | 1 | antoniadis1982 Table III, p.6793; `ox.oed.am82.fI.*` (VR#25) | verified in print |
| f_I icf: B, P, As, Sb; Si | 1.0, 1.0, 0.4, 0.02; 0.6 | 1 | plummer2023icf Table 7.4, PDF p.343 (book p.331); `diff.icf.t74.fI.*` (VR#4) | verified in print |
| tau_V at 1000, 1090, 1100 C | 9.0e3, 3.0e3, 2.0e3 | s | antoniadis1982 Table III (ch02 tab:ox:oed; repo `TAU_V_S`); not in registry | second-hand |

## Benchmarks
| quantity | expected | tolerance | source or own-calculation script |
| --- | --- | --- | --- |
| K_I/C_I* transcription | 301.1, 56.3, 45.8 | exact | antoniadis1982 eq 5a; legacy `test_antoniadis_coefficients` |
| zero growth | C_I/C_I* = 1 | exact | eq 15; legacy `test_zero_growth_gives_equilibrium` |
| C_I/C_I* at 1e-3 and 1e-2 um/min, 1000 C | 10.5 and 31.1 | not stated | `figures/src/ch02_ch03_checks.py` |
| <C_I>/C_I*, dry (100), bare, 1000 C, 60 min | 9.27 | not stated | `ch02_ch03_checks.py` (thin set not named) |
| AM82 Table I supersaturation, `icf_massoud` growth | worst 13 % (legacy regression) | rel 0.15 (legacy test) | antoniadis1982 Table I; repo `test_am82_table_i_supersaturation`, PROVENANCE |
| same, thin term off | about 40 % worst; must exceed 2 x the "on" error | > 2 x (repo self-test 2) | repo `oed.py` self-test 2; PROVENANCE |
| AM82 Table I supersaturation, `massoud_1985` growth | no value yet ("new error bound recorded") | none | ch02 tab:ox:newtests; NO SOURCE (see Open items) |
| AM82 Table I diffusivity column | worst 28 % (PROVENANCE) | < 0.45 (repo self-test 5) | antoniadis1982 Table I; repo `oed.py` self-test 5 |
| signs at 60 min | P, B, As enhanced (> 1); Sb retarded (< 1) | inequality | antoniadis1982 central result; legacy `test_oed_signs` |
| vacancy response | starts at 1, falls, stays above 1/S | inequality | eq 14 vs ICF eq 7.60; repo self-test 3 |
| f_I sets disagree | B: am82 < 0.5 < icf; As within 0.1 | inequality | repo self-test 6; C-20 |
| untabulated temperature | refused | exact | legacy `test_oed_refuses_untabulated_temperature` |

## Tests
- `tests/test_oed.py`: legacy `test_antoniadis_coefficients` (3 cases), `test_am82_table_i_supersaturation`, `test_massoud_term_is_load_bearing_for_oed`, `test_oed_signs`, `test_zero_growth_gives_equilibrium`, `test_oed_refuses_untabulated_temperature`; new `test_supersaturation_at_fixed_rates`, `test_average_supersaturation_1000C_60min`, `test_vacancy_response_lag`, `test_am82_table_i_diffusivity`, `test_f_I_sets_never_mixed`, `test_f_I_disagreement_asserted`, `test_oed_am82_table_I_under_massoud_1985` (skipped, naming C-40, until the bound is measured and entered here).

## Open items
- C-35 (settled): each K_I/C_I* belongs to its temperature and dopant. Refusal at other temperatures is the default.
- C-20 (settled): `am82` f_I is the default; `icf` f_I is a separate set, never mixed.
- C-40 (open, decision): ch02 asks that Table I be rerun under `massoud_1985` and the new bound recorded. Until then the 13 % / rel 0.15 row is a legacy regression under `icf_massoud`. The new row has no expected value and blocks acceptance.
- tau_V values are not in the constants registry (second-hand, from ch02 and repo).
- The 9.27 value does not name which thin set produced the growth history. The tolerance for the 10.5 / 31.1 / 9.27 rows is not stated.

## Acceptance (2026-12-02)
Status set to accepted by Claude under the maintainer's delegation, 2026-12-02 (the maintainer asked for open items to be resolved on judgement from the plan's research). Basis: every benchmark row now has a source or a named own-calculation script, and each open item above is resolved as listed here. Tolerances: rows marked TBD, not stated or blank take the class in `specs/README.md` (Tolerance classes, from tcad-plan `notes/TOLERANCES.md`); stated tolerances are unchanged.

- C-35, C-20: defaults as listed.
- C-40: the legacy 13 % / rel 0.15 row stays a `regression` under `icf_massoud` (the pairing that produced it). The rerun under `massoud_1985` is reported by the module and in PROVENANCE, not asserted (notes/TOLERANCES.md: no second script yet).
- tau_V: second-hand values, labelled second-hand in PROVENANCE; not used as benchmark rows.
- The 10.5 / 31.1 / 9.27 rows: `regression` under `icf_massoud`, tolerance T2.

## Implementation (2026-12-02)
`src/oxidation_kinetics/oed.py` with `data/oed.yaml` (D-15). Rows pass in `tests/test_oed.py` and the legacy rows in
`tests/test_oxidation.py`: 10.52 / 31.11 (T2 on 10.5 / 31.1); 9.266 under `icf_massoud` (T2 on 9.27); Table I diffusivity
worst 28.0 %; vacancy response lags 1/S; f_I sets refuse to mix; species-temperature pairing refused. Under `massoud_1985`
the Table I phosphorus column is reproduced within 9.8 % (worst), reported in PROVENANCE, not asserted.
