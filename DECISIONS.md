# DECISIONS

Append-only log of choices. An entry is written whenever the assistant chooses between options a spec leaves open, or finds a result that differs from a source. Entries are never edited after the fact: when a register item is settled or a choice changes, a later entry supersedes the old one and names it. A change to an accepted spec is a new entry plus the spec edit, in the same commit as the code that depends on it.

A Chosen line containing "pending" means the decision is waiting on the maintainer; code must not depend on it as final.

Number entries D-1, D-2, ... in order within this repository.

## Entry template

```
## D-<n> <repo>: <title>
Context: what was being built and what forced a choice.
Options: A ... ; B ... (each with its source or "none").
Chosen: which, and the design reason (or "pending: <who decides>").
Consequence: tests, defaults and outputs that change.
Register: C-xx (or "new, proposed C-yy: <text>").
```

## Entries

## D-1 oxidation: where the Cpk 0.279 (2 C bias) case belongs
Context: drafting O7. Vol I ch05 and appB put Cpk 0.279 on the isothermal 150 min wet scenario; ch02, VERIFY_REPORT row 28 and `figures/src/F6_cpk.py` put it on the whole recipe.
Options: A the isothermal scenario (ch05, appB); B the whole recipe (ch02, VERIFY_REPORT, script).
Chosen: pending: maintainer decides. O7 keeps the case as an open item and skips the test that names it.
Consequence: O7 benchmark row for the bias case stays skipped until settled.
Register: new, proposed C-yy: Cpk 0.279 scenario label differs between ch05/appB and ch02/VERIFY_REPORT.

