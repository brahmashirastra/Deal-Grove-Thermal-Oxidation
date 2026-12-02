Milestone: O3
Status: implemented
# parameter sets: Deal-Grove B, B/A as named registry selectors

## Purpose
Replace the hard-coded `ARRHENIUS` dict with a registry of named, sourced parameter sets (`data/oxidation_dg.yaml`, `data/massoud.yaml`) selected by name from the recipe. ch05 names `icf` (default), `pdg2000`, `massoud_1985`; ch02 §Selectors in the recipe gives the full names per kind. Every set carries source key, locator and status; sets are never mixed except through a name that says so. Serves milestone O3, gate V2 (Vol I ch05 tab:ms-ox; ch02 §Parameter sets; ch01 tab:suite:sets).

## Equations
1. Arrhenius: B = B0 exp(-E_B/kT), B/A = (B/A)0 exp(-E_BA/kT), A = B/(B/A) (ch02 eq:ox:arr; ICF Table 6-1, plummer2023icf).
2. Orientation: (B/A)_111 = 1.4 (B/A)_110 = 1.68 (B/A)_100; B independent of orientation (ICF eq 6.20).
3. Pressure: wet B and B/A proportional to P; dry B proportional to P, B/A to P^n, n about 0.7-0.8 (ICF eqs 6.18-6.19).
4. `massoud_1985`: ln B and ln(B/A) interpolated linearly in 1/T between Massoud kinetics-paper Table III nodes (ch02 §The pairing question; interpolation rule is Vol I's proposal). `massoud_1985_fit`: the printed Arrhenius fits with the 1000 C break (massoud1985a_kinetics p.1751).

## Interface
- `rate_constants(temp_c, environment, orientation="100", pressure_atm=1.0, dg_set=...) -> (B, B/A, A)` in um^2/min, um/min, um.
- Accepted names (ch02 §Selectors): `oxidation.dg.dry`: `icf` | `pdg2000`; `oxidation.dg.wet`: `icf` | `pdg2000_h2o` | `pdg2000_wet_o2`; dry B, B/A from `oxidation.thin: massoud_1985` | `massoud_1985_fit` (pairing rule, see O4).
- Errors: unknown set name lists registered names; orientation a set does not carry -> refusal (Massoud sets: (100), (111) only); a Massoud set outside 800-1000 C (Table III node range) -> refusal or warning, not yet specified.
- Every output names the set used (provenance block).

## Parameters
| symbol | value | unit | source key + locator | status |
| --- | --- | --- | --- | --- |
| icf dry (B/A)0, E | 1.04e5, 2.0 | um/min, eV | plummer2023icf Table 6-1, PDF p.264; `ox.icf.dry.BA_*` (VR#1) | verified in print |
| icf dry B0, E | 12.87, 1.23 | um^2/min, eV | plummer2023icf Table 6-1, PDF p.264; `ox.icf.dry.B_*` (VR#1) | verified in print |
| icf wet (B/A)0, E | 2.95e6, 2.05 | um/min, eV | plummer2023icf Table 6-1, PDF p.264; `ox.icf.wet.BA_*` (VR#1) | verified in print |
| icf wet B0, E | 7.0, 0.78 | um^2/min, eV | plummer2023icf Table 6-1, PDF p.264; `ox.icf.wet.B_*` (VR#1) | verified in print |
| (B/A)_111/(B/A)_100 | 1.68 | 1 | plummer2023icf Table 6-1 / eq 6.20, PDF p.264; `ox.icf.orient.111_over_100` (VR#1) | verified in print |
| (B/A)_111/(B/A)_110 | 1.4 | 1 | plummer2023icf eq 6.20, PDF p.269; `ox.icf.orient.111_over_110` (VP1201; registry note: text layer) | verified in print |
| pdg2000 dry B0, E; (B/A)0 (111), E | 7.72e2, 1.23; 6.23e6, 2.0 | um^2/h, eV; um/h, eV | plummer2000vlsi Table 6.2, PDF p.300 (web draft); `ox.pdg.dry.*` (VR#13) | verified in print |
| pdg2000_h2o B0, E; (B/A)0 (111), E | 3.86e2, 0.78; 1.63e8, 2.05 | as above | plummer2000vlsi Table 6.2, PDF p.300; `ox.pdg.h2o.*` (VR#13) | verified in print |
| pdg2000_wet_o2 B0, E; (B/A)0 (111), E | 2.14e2, 0.71; 8.95e7, 2.05 | as above | plummer2000vlsi Table 6.2, PDF p.300; `ox.pdg.wet_o2.*` (VP1201) | verified in print |
| massoud_1985 (100) nodes B / B/A, 800, 850, 900, 950, 1000 C | 660 / 0.43; 1890 / 0.93; 5590 / 2.08; 12100 / 4.01; 28600 / 8.65 | A^2/min / A/min | massoud1985a_kinetics Table III, p.1750; `ox.massoud.III.100.*` (VR#10, VP1201) | verified in print |
| massoud_1985 (111) nodes B / B/A, 800 and 1000 C | 1350 / 0.90; 26600 / 16.4 | as above | massoud1985a_kinetics Table III, p.1750; `ox.massoud.III.111.*` (unverified) | second-hand |
| massoud_1985 (111) nodes 850-950 C | not in registry | - | ch02 tab:ox:massoudIII only | second-hand |
| massoud_1985_fit (100), T < 1000 C: B0, E; (B/A)0, E | 1.70e13, 2.22; 7.35e7, 1.76 | A^2/min, eV; A/min, eV | massoud1985a_kinetics p.1751; `ox.massoud.fit.100.lt1000C.*` (VR#11) | verified in print |
| massoud_1985_fit (100), T > 1000 C: B0, E; (B/A)0, E | 1.31e7, 0.68; 3.53e13, 3.20 | as above | massoud1985a_kinetics p.1751; `ox.massoud.fit.100.gt1000C.*` (VR#11) | verified in print |
| massoud_1985_fit (111) | 1.34e11, 1.71; 1.33e8, 1.74; 2.56e7, 0.76; 6.50e12, 2.95 | as above | ch02 tab:ox:massoudIII; not in registry | second-hand |
| dry pressure exponent n | 0.75 | 1 | repo `DRY_PRESSURE_EXPONENT`; ICF eq 6.19 range 0.7-0.8; lie1982 0.7 (`ox.press.exp.lie.BA`, unverified) | design choice |

## Benchmarks
| quantity | expected | tolerance | source or own-calculation script |
| --- | --- | --- | --- |
| icf Table 6-1, eight numbers | as in Parameters | exact (transcription) | plummer2023icf Table 6-1 (VR#1) |
| orientation ratios | 1.68 and 1.4 | exact | ICF eq 6.20; repo self-test 9 |
| icf (100) per hour: dry B0 / (B/A)0 | 772.2 / 3.714e6 | not stated | own calc `figures/src/F3_dg_param_sets.py`; ch05 O3 |
| icf (100) per hour: wet B0 / (B/A)0 | 420 / 1.054e8 | not stated | `F3_dg_param_sets.py`; ch05 O3 |
| pdg2000_h2o (100) per hour | 386 / 9.70e7 | not stated | plummer2000vlsi Table 6.2 (1.63e8/1.68); appB tab:b-pdg |
| ICF / PDG H2O ratio, B and B/A | 1.088 and 1.086 | not stated | registry `ox.ratio.icf_pdg.wet.*` (recomputed VR#13) |
| icf vs pdg2000 dry | agree to 0.1 % | 0.1 % (ch02 text) | `ch02_ch03_checks.py` |
| 1000 C (100) icf dry B, B/A, A | 0.01044 um^2/h, 0.04496 um/h, 0.2322 um | not stated | `F3_dg_param_sets.py` |
| 1000 C (100) icf wet B, B/A, A | 0.34325, 0.80857, 0.4245 | not stated | `F3_dg_param_sets.py` |
| 1000 C dry B/A (111), (110), (100) | 1.259e-3, 8.99e-4, 7.49e-4 um/min | not stated | `ch02_ch03_checks.py` |
| massoud_1985_fit vs Table III, 800-1000 C | within 12 % (800 C: 638 vs 660; 0.399 vs 0.43) | 12 % | `ch02_ch03_checks.py`; ch02 tab:ox:newtests |

## Tests
- `tests/test_oxidation_param_sets.py`: `test_icf_table_6_1_transcription` (legacy `test_table_6_1_transcription` kept), `test_orientation_chain_is_eq_6_20`, `test_icf_table_6_1_prefactors_per_hour_100`, `test_pdg2000_wet_ratio_vs_icf`, `test_pdg2000_dry_matches_icf`, `test_icf_1000C_100_constants`, `test_orientation_1000C_dry_BA`, `test_massoud_fit_vs_table_III`, `test_unknown_set_name_lists_registered`, `test_sets_never_mixed`.

## Open items
- C-03 (partly settled): ICF wet is 1.088 / 1.086 times PDG H2O, origin unknown, not pressure. Default: `icf`; PDG rows shown as alternates with the delta.
- C-05 (settled for diffusivity; caption of appB tab:b-pdg cites it for the PDG file): PDG is a 1999 web draft, print edition unchecked.
- C-26 (settled as a fact) and C-40 (open, decision): Massoud C2 belongs with Massoud's own B, B/A. Vol I recommends `massoud_1985` as thin default; the decision is pending.
- C-26 sub-item (CONFLICTS 2026-11-29): Table III nodes versus Arrhenius fit as the `massoud_1985` default is open; Vol I proposes nodes.
- Set names differ between sources: ch05 says `pdg2000`; ch02 and ch01 say `pdg2000` (dry), `pdg2000_h2o`, `pdg2000_wet_o2` (wet). This spec uses ch02's names; maintainer to confirm.
- Massoud (111) nodes at 850-950 C and the (111) fits are not in the registry; the (111) 800 / 1000 C nodes are unverified.
- Massoud-set behaviour outside 800-1000 C is not specified.
- Tolerances are not stated in Vol I for the per-hour, ratio and 1000 C rows (design choice needed).
- n = 0.75 is the repo's choice inside ICF's 0.7-0.8 range; it needs a DECISIONS.md entry.

## Acceptance (2026-12-02)
Status set to accepted by Claude under the maintainer's delegation, 2026-12-02 (the maintainer asked for open items to be resolved on judgement from the plan's research). Basis: every benchmark row now has a source or a named own-calculation script, and each open item above is resolved as listed here. Tolerances: rows marked TBD, not stated or blank take the class in `specs/README.md` (Tolerance classes, from tcad-plan `notes/TOLERANCES.md`); stated tolerances are unchanged.

- C-03: `icf` default; PDG rows are alternates with the delta shown.
- C-26 and C-40: settled (D-4). `massoud_1985` = Massoud Table III nodes, log-linear in 1/T between nodes (registry rows ox.massoud.III.*, verified-image); `massoud_1985_fit` = the Arrhenius fit (p.1751) as a separate named set.
- Set names (D-8): ch02's `pdg2000` (dry), `pdg2000_h2o`, `pdg2000_wet_o2`.
- Massoud (111) nodes: all five temperatures are now registry rows (VP1201c and VR#10, verified-image); the (111) set uses them.
- Outside 800-1000 C every `massoud_1985*` set raises `ValueError` (refusal, no extrapolation; skill rule 5).
- Tolerances for the per-hour, ratio and 1000 C rows: T2.
- n = 0.75: kept, design choice inside ICF eq 6.19's 0.7-0.8 range (D-7).

## Implementation (2026-12-02)
`src/oxidation_kinetics/data/oxidation_dg.yaml`, `paramdata.py`, `kinetics.py` (`rate_constants(..., dg_set=)`,
`massoud_B_BA`), registry in `parameter_sets.py` (D-14). All rows pass in `tests/test_oxidation_param_sets.py`:
per hour (100) 772.2 / 3.714e6, 420 / 1.054e8; PDG H2O 386 / 9.70e7, ratios 1.088 / 1.086; 1000 C dry 0.01044 / 0.04496 /
0.2322, wet 0.34325 / 0.80857 / 0.4245; B/A 1.259e-3 / 8.99e-4 / 7.49e-4; fit within 11.7 % of Table III. The ch02
"PDG dry = ICF dry to 0.1 %" holds for B only; B/A differs by 0.16 % (D-14, proposed C-48).
