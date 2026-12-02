Milestone: O4
Status: implemented
# thin-oxide model: Massoud C2 thickness form (default form) and 1987 time form (selectable)

## Purpose
Provide the dry thin-regime growth correction as named, selectable forms: the C2 thickness form (default form, ch05 O4), the full two-exponential form, and the Massoud-Plummer 1987 time form. Make the pairing between C2 and B, B/A explicit through set names, so C2 cannot be combined with another set's B, B/A unless the name says cross-source (`icf_massoud`). Serves milestone O4, gate V2 (Vol I ch05 tab:ms-ox; ch02 §Massoud thin-oxide regime).

## Equations
1. Two-exponential form: dX/dt = B/(2X + A) + C1 exp(-X/L1) + C2 exp(-X/L2), Ci = Ci(0) exp(-dE_Ci/kT) (massoud1985b_part1 eqs 9-10, p.2688).
2. C2 thickness form: eq 1 without the C1 term (massoud1985b_part1 p.2689: the loss is below 5 % up to about 50-100 A). ICF eqs 6.15-6.16 print the same form (plummer2023icf).
3. Time form: dX/dt = (B + K1 e^(-t/tau1) + K2 e^(-t/tau2)) / (2X + A); X = {(A/2)^2 + Bt + M1(1 - e^(-t/tau1)) + M2(1 - e^(-t/tau2)) + M0}^(1/2) - A/2, Mi = Ki taui, M0 = Xn^2 + A Xn (massoud1987 eqs 5 and 9, pp.3417-3419). K = K(0) e^(-dE/kT); tau = tau(0) e^(+dE/kT) (p.3418; C-28).

## Interface
- `massoud_rate(x_um, temp_c, orientation, thin_set)`, `simulate_isothermal(...)`, `time_for_thickness_numeric(...)` in `thin.py`.
- Selectors (ch02 §Selectors): `oxidation.thin`: `massoud_1985` | `massoud_1985_fit` | `icf_massoud` | `none`; `oxidation.thin_form`: `c2_thickness` (default) | `two_exponential` | `time_1987`.
- Pairing rule: `massoud_1985*` supply dry B, B/A and C2 together; `icf_massoud` = ICF Table 6-1 B, B/A + Massoud C2, labelled cross-source. The term acts in dry segments only.
- Refusals: P != 1 atm with any thin set (C-23); orientation (110) refused until tested (ch02 tab:ox:findings); time form needs Xn and t measured from oxidation onset.
- Units: um, min, C inside the API; Massoud tables are in A and A^2/min and are converted in `data/massoud.yaml` loading only.

## Parameters
| symbol | value | unit | source key + locator | status |
| --- | --- | --- | --- | --- |
| C2(0), dE_C2, L2 (100) | 6.57e10, 2.37, 69 | A/min, eV, A | massoud1985b_part1 Table I p.2689, L2 p.2688; `ox.massoud.I.100.*` (VP1201) | verified in print |
| C2(0), dE_C2, L2 (111) | 5.87e10, 2.32, 78 | A/min, eV, A | massoud1985b_part1 Table I p.2689, p.2688; `ox.massoud.I.111.*` (VP1201) | verified in print |
| C2(0), dE_C2, L2 (110) | 5.37e8, 1.80, 60 | A/min, eV, A | massoud1985b_part1 Table I; `ox.massoud.I.110.*` (unverified) | second-hand |
| ICF C0, E, L | 6.5e6, 2.37, 7 | um/min, eV, nm | plummer2023icf eqs 6.15-6.16; `ox.icf.massoud.*` (unverified) | second-hand |
| C1(0), dE_C1 (100), T > 900 C / T < 900 C | 3.04e10, 2.24 / 8.49, 0.00 | A/min, eV | massoud1985b_part1 Table I; `ox.massoud.I.100.C1_*` (unverified) | second-hand |
| L1 (100) | 7.7 to 12.4 (800-1000 C) | A | massoud1985b_part1 Table I (ch02 tab:ox:massoudI) | second-hand |
| K1(0), dE (100) | 2.49e13, 2.18 | A^2/min, eV | massoud1987 Table I p.3418; `ox.mp87.100.K1_*` (VR#8) | verified in print |
| K2(0), dE (100) | 3.72e13, 2.28 | A^2/min, eV | massoud1987 Table I p.3418; `ox.mp87.100.K2_*` (VR#8) | verified in print |
| tau1(0), dE (100) | 4.14e-6, 1.38 | min, eV | massoud1987 Table I p.3418; `ox.mp87.100.tau1_*` (VR#8) | verified in print |
| tau2(0), dE (100) | 2.71e-7, 1.88 | min, eV | massoud1987 Table I p.3418; `ox.mp87.100.tau2_*` (VR#8) | verified in print |
| (111), (110) K, tau | per appB tab:b-time | - | massoud1987 Table I p.3418; `ox.mp87.111.*`, `ox.mp87.110.*` (VR#8) | verified in print |
| native oxide Xn | 10-15 | A | massoud1987 p.3416 (ch02) | second-hand |
| B, B/A for each pairing | see O3 | - | O3 Parameters | see O3 |

## Benchmarks
| quantity | expected | tolerance | source or own-calculation script |
| --- | --- | --- | --- |
| C2 (100) vs ICF printing | 6.57e6 vs 6.5e6 um/min (about 1 %); L2 69 vs 70 A | rel 0.02; abs 1.5 A (legacy test) | massoud1985b_part1, plummer2023icf; repo `test_massoud_agrees_with_icf_printing` |
| 800 C, 75.06 min, from 6 A, (100): `massoud_1985` (nodes) + C2 | 59.6 A (5.96 nm) | not stated | own calc, `refs/sources_C_process.md` §1e (no committed script) |
| same, `icf_massoud` | 49.1 A (repo 4.915 nm) | not stated | `figures/src/F4_massoud.py`; registry `ox.bench.800C.75p06min.repo_icf_c2` (VR#14) |
| same, `icf`, thin off | 2.475 nm | not stated | `F4_massoud.py`; `ox.bench.800C.75p06min.icf_no_massoud` (VR#14) |
| same, from bare surface, `icf_massoud` on / off | 4.501 / 1.878 nm | not stated | `F4_massoud.py` (appB tab:b-oed, repo run) |
| same, `massoud_1985_fit` + C2 | 5.778 nm | not stated | `F4_massoud.py`; `ox.bench.800C.75p06min.massoud_fit_c2` (VR#14) |
| same, from 20 A: Massoud / ICF pairing | 69.6 / 59.2 A | not stated | `refs/sources_C_process.md` §1e (no script) |
| time form, 800 C (100): tau1, tau2, K1, K2 | 12.5 min, 183 min, 1440, 730 A^2/min | three digits (ch02) | `ox.mp87.100.800C.*` (recomputed VR#9) |
| time form, 75.06 min from 6 A | 72.1 A (7.206 nm) | not stated | `F4_massoud.py`; `ox.bench.800C.75p06min.time_form` (VR#14) |
| F4 end values at 900 / 1000 C (6 columns) | ch02 tab:ox:f4 | not stated | `F4_massoud.py` |
| 3.20 nm | must not appear as a target | - | C-01; see O5 |

## Tests
- `tests/test_oxidation_massoud.py`: `test_massoud_agrees_with_icf_printing` (legacy), `test_massoud_1985_nodes_regression`, `test_dry_800C_75p06min_from_0p6nm_regression` (`icf_massoud`, on / off, labelled regression), `test_bare_surface_regression`, `test_massoud_1985_fit_regression`, `test_from_20A_pairings`, `test_time_form_tau_800C`, `test_time_form_75p06min_regression`, `test_f4_table_900_1000C`, `test_thin_refuses_off_1atm` (legacy `test_massoud_refuses_off_atmospheric_pressure`), `test_thin_refuses_110`, `test_icf_massoud_labelled_cross_source`.
- `test_massoud_1985_nodes_regression` stays skipped, naming the C-26 sub-item, until the nodes-or-fit decision is made (ch02 tab:ox:newtests).

## Open items
- C-40 (open, decision): thin default. Vol I recommends `massoud_1985`; current repo behaviour is `icf_massoud`.
- C-26 sub-item: Table III nodes (5.96 nm) or Arrhenius fit (5.778 nm) as `massoud_1985`. Undecided; Vol I proposes nodes.
- C-43 (open): time form overshoots the 800 C measured curve by 6-23 %. It stays selectable and is not the 800 C reference.
- C-28 (settled): tau sign +E. C-02 (settled): constants and layout read in print.
- C-23 (settled): refusal at P != 1 atm (Part I Table II is a ratio table, not a model).
- The 59.6 A and 69.6 / 59.2 A rows have no committed own-calculation script, only `refs/sources_C_process.md` §1e. This blocks acceptance until a script exists.
- No tolerance is stated in Vol I for the regression rows (design choice needed).
- `two_exponential`: L1 is printed only as a range over 800-1000 C, and the C1 values are unverified. How L1 depends on T is not specified, so this form cannot be implemented from Vol I alone.
- Selector naming: ch02 uses `oxidation.thin_form: time_1987`; ch01 tab:suite:sets and ch02 text use `oxidation.thin_time: massoud_1987`. Maintainer to pick one.

## Acceptance (2026-12-02)
Status set to accepted by Claude under the maintainer's delegation, 2026-12-02 (the maintainer asked for open items to be resolved on judgement from the plan's research). Basis: every benchmark row now has a source or a named own-calculation script, and each open item above is resolved as listed here. Tolerances: rows marked TBD, not stated or blank take the class in `specs/README.md` (Tolerance classes, from tcad-plan `notes/TOLERANCES.md`); stated tolerances are unchanged.

- C-40 and C-26: settled (D-4): default thin set `massoud_1985` (Table III nodes + C2); `icf_massoud` named and labelled cross-source.
- C-43: time form selectable, not the 800 C reference. C-28, C-02, C-23 as listed.
- The 59.6 A, 49.1 A, 69.6 A and 59.2 A rows: own calculation, tcad-plan `figures/src/massoud_pairing.py` (2026-12-02, reproduces all four to the quoted digit); tolerance T2.
- `two_exponential` (C1 term): out of scope for O4; not implemented, because L1(T) is not specified by the source beyond its range (Massoud Part I p.2689 allows dropping C1 with <5 % error).
- Selector naming (D-9): `oxidation.thin_form: c2 | time_1987` and `oxidation.thin: massoud_1985 | massoud_1985_fit | icf_massoud`.

## Implementation (2026-12-02)
`thin.py` (`thin_set`, `thin_form`, `time_form_thickness`), `data/massoud.yaml`, recipe pairing in `recipe_io.py` (D-14).
All rows pass in `tests/test_oxidation_massoud.py` at T2: 59.6, 69.6 / 59.2, 49.1 A; 4.915 / 2.475 nm; 4.501 / 1.878 nm;
5.778 nm; tau1 12.5, tau2 183 min, K1 1440, K2 730; time form 7.206 nm; the F4 table at 800 / 900 / 1000 C (five columns,
the ICF-literal column is not a registered set). `test_massoud_1985_nodes_regression` runs: the C-26 sub-item was
settled for nodes by D-4. `two_exponential` is not implemented (open item above).
