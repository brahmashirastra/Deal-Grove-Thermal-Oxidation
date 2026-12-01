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

(none yet)
