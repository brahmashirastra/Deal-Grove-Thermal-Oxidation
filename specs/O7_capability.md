Milestone: O7
Status: implemented
# capability: Monte Carlo Cp/Cpk with two labelled scenarios

## Purpose
Keep the Monte Carlo and capability analysis, with each result labelled by its scenario: A, whole recipe (repository), and B, isothermal soak (blueprint), quoted only with that label (C-24). The sampler takes an explicit `numpy.random.Generator`, with no global seed. All sigmas and specs are engineering assumptions, not sourced physics. Serves milestone O7, gate V2 (Vol I ch05 tab:ms-ox; ch02 §Monte Carlo and process capability).

## Equations
1. C_p = (USL - LSL)/(6s); C_pk = min(USL - xbar, xbar - LSL)/(3s) (standard SPC; repo `capability`; ch02 §Definitions).
2. Scenario A: thickness from `recipe_monte_carlo` (whole six-segment recipe, O2). Scenario B: closed-form Deal-Grove (ch02 eq:ox:dg) for a 150 min wet soak at 1000 C from a native oxide (`monte_carlo`).
3. Pressure enters wet B and B/A linearly (ICF eqs 6.18-6.19, see O3).
4. Tornado and MC are independent variance estimates; their root-sum-squares must agree (repo self-test 10).

## Interface
- `VariationModel` (dataclass), `monte_carlo(n, ..., rng)`, `recipe_monte_carlo(n, ..., rng)`, `capability(samples, target, tol_frac) -> {cp, cpk, ...}`, `sensitivity_tornado(...)` in `capability.py` and `sensitivity.py`.
- Every result carries `scenario` in {`A_whole_recipe`, `B_isothermal_soak`}. A function that cannot tell which scenario it serves refuses to return an unlabelled Cpk.
- Inputs: n >= 1, sigmas >= 0, `tol_frac` > 0; invalid -> `ValueError`. Units: C, min, fraction, um.

## Parameters
| symbol | value | unit | source key + locator | status |
| --- | --- | --- | --- | --- |
| sigma_T (A baseline) | 1.5 | C | repo `VariationModel`; ch02 §Definitions | design choice |
| sigma_T (B headline) | 3 | C | blueprint (not a citable source); ch02 tab:ox:mc2 | design choice |
| sigma_t | 0.5 | min | repo `VariationModel` | design choice |
| sigma_P (uncompensated / feed-forward) | 1 % / 0.1 % | fraction | repo `VariationModel`; ch02 §Results | design choice |
| native oxide | 15 +/- 5 | A | repo `VariationModel` | design choice |
| ramp-duration jitter (A only) | 1 | min | repo `VariationModel` | design choice |
| bias_temp_c | 0 (default), 2 (bias case) | C | repo `VariationModel`; legacy test | design choice |
| spec A / spec B | +/-2 % of 0.7406 um / +/-2.5 % of 0.7381 um | - | ch02 tab:ox:mc2 | design choice |
| N, seed | 20000, seed 1 | - | ch02 §Statistical hygiene ("spec") | design choice |
| Cpk reference lines | 1.33, 1.67 | 1 | repo docstring ("common industry values", not derived) | design choice |

## Benchmarks
| quantity | expected | tolerance | source or own-calculation script |
| --- | --- | --- | --- |
| A baseline Cpk | 0.64 (rerun 0.637) | 0.03, seed 1 (ch02) | repo README item 6; `figures/src/F6_cpk.py`; VR#28 |
| A pressure feed-forward Cpk | 0.78 (rerun 0.777) | 0.03 (assumed same as baseline; not stated) | repo; `F6_cpk.py` |
| A sigma_T 0.5 C + feed-forward Cpk | 1.90 (rerun 1.896) | not stated | repo; `F6_cpk.py` |
| A +2 C bias: Cpk / Cp | 0.29 (rerun 0.279) / 0.64 unchanged | not stated | repo `test_bias_separates_cp_and_cpk`, PROVENANCE Statistics; `F6_cpk.py` (line 42: bias on the whole recipe) |
| legacy bias assertion | cp - cpk < 0.05 centred; > 0.15 with bias | inequality | legacy `test_bias_separates_cp_and_cpk` |
| A recipe MC mean vs integrated recipe | equal | abs 8e-4 um | legacy `test_recipe_monte_carlo_tracks_the_recipe` |
| tornado RSS vs MC sigma | agree | 3 % | repo self-test 10; PROVENANCE Statistics |
| B Cpk, sigma_T 3 C, sigma_P 1 %, +/-2.5 % | 0.461 (blueprint); own 0.467 mean of 10 seeds, range 0.462-0.473 | not stated | `F6_cpk.py`; ch02 §Results (ch05 writes 0.46-0.48) |
| B nominal (bare soak) | 0.7381 um | not stated | ch02 tab:ox:mc2; `F6_cpk.py` |
| scenarios distinct and named | A and B never share a label | exact | C-24; ch02 tab:ox:newtests |

## Tests
- `tests/test_capability.py`: `test_whole_recipe_baseline_cpk`, `test_pressure_feedforward_cpk`, `test_tight_control_cpk`, `test_bias_lowers_cpk_not_cp` (plus legacy `test_bias_separates_cp_and_cpk`), legacy `test_recipe_monte_carlo_tracks_the_recipe`, `test_tornado_matches_mc_rss`, `test_isothermal_scenario_cpk`, `test_isothermal_scenario_separate_from_recipe`, `test_sampler_takes_generator_no_global_seed`. Names follow ch02 tab:ox:newtests and the `F6_cpk.py` notes.

## Open items
- C-24 (open): the two scenarios must stay labelled. Default: show both.
- Bias-case attribution conflict, not in the register (proposed new C-xx). ch05 O7 and appB tab:b-oed say "a 2 C bias gives 0.279 on the isothermal scenario". ch02 §Results, VERIFY_REPORT row 28 and `F6_cpk.py` (which applies the bias via `recipe_monte_carlo`) make 0.279 the whole-recipe rerun of 0.29. Neither value is settled here. The bias row cannot be accepted until the maintainer fixes which scenario it belongs to.
- Only the baseline has a stated tolerance (0.03, seed 1). The other Cpk rows need tolerances and seeds (design choice).
- 0.461 comes from the blueprint, which ch06 does not accept as a source. The benchmark is the own reimplementation (`F6_cpk.py`), a consistent-scenario match and not a verified identity.
- Every sigma and spec is an assumption. A DECISIONS.md entry should record them as design choices.

## Acceptance (2026-12-02)
Status set to accepted by Claude under the maintainer's delegation, 2026-12-02 (the maintainer asked for open items to be resolved on judgement from the plan's research). Basis: every benchmark row now has a source or a named own-calculation script, and each open item above is resolved as listed here. Tolerances: rows marked TBD, not stated or blank take the class in `specs/README.md` (Tolerance classes, from tcad-plan `notes/TOLERANCES.md`); stated tolerances are unchanged.

- C-24: both scenarios kept and labelled.
- Bias case: settled (D-2, register C-44): 0.279 belongs to scenario A (whole recipe); it is the seed-1 rerun of the repo's 0.29 (`F6_cpk.py` line 42). The isothermal scenario has no bias benchmark.
- Tolerances: T4, absolute 0.03 on every Cpk row at N = 20 000 and seed 1; RSS vs MC sigma 3 % (stated).
- 0.461: labelled `own calculation` (F6_cpk.py reimplementation), never cited to the blueprint.
- Every sigma and spec limit recorded as a design choice (D-11).

## Implementation (2026-12-02)
`capability.py` (scenario labels, `rng` Generator, input checks; D-15). Rows pass in `tests/test_capability.py` with the
F6_cpk.py seeds: A baseline 0.637, feed-forward 0.777, tight 1.896, +2 C bias 0.279 with Cp 0.646 unchanged; B nominal
0.7381 um, B Cpk 0.467 (mean of seeds 7-16). Legacy `test_bias_separates_cp_and_cpk` and
`test_recipe_monte_carlo_tracks_the_recipe` stay in `tests/test_oxidation.py`.
