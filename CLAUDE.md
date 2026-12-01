# Agent guide: oxidation repo
Today: extended Deal-Grove thermal oxidation model (flat layout, 24 pytest tests). Future: `oxidation-kinetics-sim`, package `oxidation_kinetics` (Vol I, Table of the suite). Do not rename or restructure until milestone O1 is tasked.

Scope boundary
- No imports between suite repos (oxidation, implant, device); each runs standalone.
- Oxidation hands the implant repo only a supersaturation and a growth rate; O8 exports `structure.h5` + JSON sidecar, which the device repo reads.

Upstream (private repo `brahmashirastra/tcad-plan`)
- Vol I chapter 2 (oxidation); suite rules in chapter 1; milestones O1 to O8 with gates V1, V2, V5 in chapter 5; benchmarks in Appendix B.
- Open questions live in `notes/CONFLICTS.md` (register, C-xx). Never edit it here; propose entries in the report.
- Find a source page: `python3 tools/find.py "<query>"` in tcad-plan, then `tools/page.sh`.

Work rules
- Load the `tcad-coding-assistant` skill, then read `.agent/always.md`. One module per task, named by milestone ID.
- `specs/` holds one spec per module (see `specs/README.md`); implement only specs with `Status: accepted`.
- `DECISIONS.md` is append-only (D-n entries); `PROVENANCE.md` traces every number.
- Public repo: nothing personal in any file or commit.

Run tests: `pip install -r requirements.txt && pytest -q` (24 tests); also `python oed.py`. Find code: `python3 .agent/tools/ctx.py "<task>"`.
