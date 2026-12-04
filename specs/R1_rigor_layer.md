Milestone: R1 (cross-cutting rigor layer; not a Vol I ch05 row)
Status: draft

# R1: provenance chains, units as types, symbolic re-derivations, uncertainty

## Purpose
Make every number in the package checkable by a machine, not only by a reader of PROVENANCE.md. Four parts, the
maintainer's picks 1, 2, 3 and 5 (2026-12-04): (1) a provenance record per constant with a checker that re-computes
the chain from the printed text to the value the model uses; (2) units as types at the API boundary and in the
checker (pint); (3) SymPy re-derivations of the model equations and their limits, independent of the package;
(5) the uncertainty each source states, carried into results. Twin spec in the implant repo; shared spec in
tcad-plan `notes/provenance_spec.md`. Serves every gate: a benchmark can only pass on traced numbers.

## Equations
- Deal-Grove rate from the flux balance F1 = F2 = F3 (dealgrove1965; ICF eqs 6.3-6.12): own derivation in
  `tests/derivations/oxidation.py::deal_grove_flux`.
- Closed form x^2 + A x = B (t + tau), its inverse and both limits (ICF eq 6.11-6.12): `deal_grove_closed_form`.
- Orientation chain (ICF eq 6.20), Si consumed per oxide (mass balance), Massoud C2 rate (massoud1985b_part1 eq 9
  without C1), AM82 eq 5a time average for pure Deal-Grove growth (closed form by change of variable): own derivations.
- First-order propagation: sigma_y^2 = sum_i (df/dx_i sigma_i)^2 with central differences (own calculation).

## Interface
- `src/oxidation_kinetics/data/provenance.yaml`: records (`site`, `quantity`, `code_units`, `status`, `source`
  {key, citation, doi|isbn, page_pdf, locator}, `printed` {text|cells, units, transcribed_from}, `verified_by`,
  `uncertainty` {status: stated|not_stated|not_read|exact|design choice, ...}, optional `registry`, `runtime`,
  `dispute`, `decision`, `same_as`, `formula`). Source fields of registry-backed records are filled by tcad-plan
  `tools/provenance_sync.py`.
- `provenance.check()` -> failures by category: UNTRACED, ORPHAN, INCOMPLETE, BROKEN, UNVERIFIED, DISPUTED,
  UNCERTAINTY. `scripts/check_provenance.py [--strict] [--list] [--json]`.
- `typed.py`: rate_constants, thickness, time_for_thickness, silicon_consumed, parameter_set on pint Quantities;
  a bare float raises TypeError, a wrong dimension raises DimensionalityError.
- `uncertainty.dg_thickness(...)` -> `Uncertain` (value, sigma, contributions, unknown inputs). Deal-Grove sets only.
- `kinetics.rate_constants(..., params=None)`: parameter override used by the propagation only.

## Parameters
None new. Every existing number gets a record; tolerances below are design choices (D-25).

## Benchmarks
| quantity | expected | tolerance | source |
| --- | --- | --- | --- |
| printed value x pint factor vs code value | equal | rel 1e-9 | own calculation (checker) |
| typed API vs float core | equal | rel 1e-14 | own calculation |
| closed form vs SymPy derivation | equal | rel 1e-12 | own derivation |
| AM82 eq 5a average (pure DG) vs closed form | equal | rel 1e-6 (today 2e-9) | own derivation |
| linear propagation vs Monte Carlo (40 000 draws) | equal | rel 3 % | own calculation |

## Tests
`tests/test_provenance.py` (ratchet against `tests/data/provenance_known_failures.txt`, mutation tests that the
checker catches a unit slip, a miscopied digit, a loader conversion slip and a dropped record),
`tests/test_units_typed.py`, `tests/test_derivations.py` (SymPy only), `tests/test_derivations_vs_code.py`,
`tests/test_uncertainty.py`.

## Open items
- Disputed, recorded and not changed here: AM82 Table I boron 3rd time (page 15, code 20) and arsenic 60-min
  <C_I>/C_I* (page 3.36, code 3.16); Si consumed fraction 0.44 vs 1/2.2 (A1 audit; proposed register entries).
- Uncertainty not read for 65 numbers; NET_DOPING_RTOL and the recipe defaults have no DECISIONS entry.
