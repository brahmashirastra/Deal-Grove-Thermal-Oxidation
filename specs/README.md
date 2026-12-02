# specs/

One spec per module, written and reviewed before the code. Tests are written from the spec's benchmark table. This folder holds specs only, no code.

## Required header

Every spec file starts with exactly these two lines (parsed by tcad-plan `tools/status.py`):

```
Milestone: <ID from Vol I chapter 5, e.g. O3>
Status: draft|accepted|implemented|verified
```

## The seven required parts

| Part | Content |
| --- | --- |
| Purpose | one paragraph, and which milestone and gate it serves |
| Equations | numbered, each with a citation key and the equation or table number in the source, or "own derivation" with the derivation |
| Interface | inputs, outputs, units zone, error conditions, which parameter-set names are accepted |
| Parameters | table with columns: symbol, value, unit, source key + locator, status word (`verified in print`, `second-hand`, `own calculation`, `design choice`) |
| Benchmarks | table with columns: quantity, expected, tolerance, source or own-calculation script; every row becomes an assertion |
| Tests | file names and test names that assert the benchmarks; skipped tests name their open item |
| Open items | register IDs (C-xx) touching the module and the default being used |

## Lifecycle

- draft: written by the maintainer or by the assistant on request.
- accepted: every benchmark row has a source. The assistant implements only accepted specs.
- implemented: code and tests exist and pass.
- verified: the milestone gate has passed.

A change to an accepted spec is a new `DECISIONS.md` entry plus a spec edit, in the same commit as the code that depends on it.

## Template

File name: milestone ID or module, e.g. `O3_parameter_sets.md`.

```
Milestone: O3
Status: draft

# <module>: <one-line title>

## Purpose
## Equations
## Interface
## Parameters
| symbol | value | unit | source key + locator | status |
## Benchmarks
| quantity | expected | tolerance | source or own-calculation script |
## Tests
## Open items
```

## Spec index

| milestone | file | status | open items |
| --- | --- | --- | --- |
| O1 | `O1_package_layout.md` | draft | 3 |
| O2 | `O2_recipes_as_data.md` | draft | 6 |
| O3 | `O3_parameter_sets.md` | draft | 9 |
| O4 | `O4_thin_oxide.md` | draft | 9 |
| O5 | `O5_thin_benchmark.md` | draft | 7 |
| O6 | `O6_oed.md` | draft | 5 |
| O7 | `O7_capability.md` | draft | 5 |
| O8 | `O8_export_and_docs.md` | draft | 8 |
