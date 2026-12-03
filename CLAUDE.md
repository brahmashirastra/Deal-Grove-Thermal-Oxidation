# Agent guide: oxidation repo
Today: extended Deal-Grove thermal oxidation model, package `oxidation_kinetics` in `src/` since O1 (legacy adapters `deal_grove_oxidation.py`, `oed.py` in `scripts/legacy/` since D-17); recipes are YAML files in `examples/` since O2 (copies ship in `src/oxidation_kinetics/data/examples/`); figures (PDF and PNG) and demos in `docs/figures/` from `scripts/make_figures.py` (V5 report) and `scripts/make_demos.py`, styled by the shared `src/oxidation_kinetics/paperstyle.py` (keep identical with the implant repo, D-20); notebook plot functions in `src/oxidation_kinetics/interactive.py` (matplotlib imported lazily, D-19). Future: `oxidation-kinetics-sim`, package `oxidation_kinetics` (Vol I, Table of the suite). GitHub repo name: all lowercase, `deal-grove-thermal-oxidation` (maintainer, 2026-12-03, D-23). Live slider page: `site/` (same files as the implant repo) with `scripts/make_site.py`, published by `.github/workflows/pages.yml`; never link or name private repos there.

Scope boundary
- No imports between suite repos (oxidation, implant, device); each runs standalone.
- Oxidation hands the implant repo only a supersaturation and a growth rate; O8 exports `structure.h5` + JSON sidecar, which the device repo reads.

Upstream (private repo `brahmashirastra/tcad-plan`)
- Vol I chapter 2 (oxidation); suite rules in chapter 1; milestones O1 to O8 with gates V1, V2, V5 in chapter 5; benchmarks in Appendix B.
- Open questions live in `notes/CONFLICTS.md` (register, C-xx). Never edit it here; propose entries in the report.
- Access: cloud chats attach the private repo (add_repo `brahmashirastra/tcad-plan`) and clone it as its own CLAUDE.md says; run `python3 tools/find.py "<query>"` and `tools/page.sh <key> <page>` inside that clone, and read numbers from the page image.

Work rules
- Load the `tcad-coding-assistant` skill, then read `.agent/always.md`. One module per task, named by milestone ID. If that skill is not available, read `vol1/coding_skill.md` in tcad-plan (same contract).
- `specs/` holds one spec per module (see `specs/README.md`); implement only specs with `Status: accepted`.
- No spec yet for a milestone: the first task is to draft it (`Status: draft`) from its Vol I chapter and ch05 rows. It becomes `accepted` only when every benchmark row has a source (Vol I ch06) and the maintainer sets it; no code before that.
- `DECISIONS.md` is append-only (D-n entries); `PROVENANCE.md` traces every number.
- Public repo: nothing personal in any file or commit.

Run tests: `pip install -e ".[dev]" && ruff check . && pytest -q`; also `python scripts/legacy/oed.py` and `python scripts/legacy/deal_grove_oxidation.py` (v1 report, diffed in CI). Find code: `python3 .agent/tools/ctx.py "<task>"`.
