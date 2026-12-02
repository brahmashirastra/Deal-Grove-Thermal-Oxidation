#!/usr/bin/env python3
"""Self-audit: where does this repo cost tokens, and what has gone stale? (stdlib only, zero tokens.)

Dead paths in MEMORY.md are checked by compile_memory.py. Run at every wrap-up (`--quiet` prints only findings) and weekly in CI (`--save --report <file>`).
Checks:
  1 STARTUP   tokens loaded at the start of a chat per area (skill + always + MEMORY + boot) vs a budget.
              Repo size does not matter, only what a chat loads: retrieval keeps the rest at zero.
  2 GROWTH    loaded files that grew since the last snapshot (how/_state/sizes.json).
  3 STALE     next.md older than 7 days, area logs silent for 14 days.
  4 RULES     counters (harmful > helpful), near-duplicate rules.
  5 HOTSPOTS  from the usage log, if the repo keeps one: areas with the most tool calls, big files opened most often.
Usage: python3 .agent/tools/audit.py [--quiet] [--save] [--report FILE] [--strict]   (--strict: exit 1 if a startup is over budget)
Budget and limits: how/tools/audit.json or <agent dir>/config.json if present: {"startup_budget_tokens": 5000, "stale_days": 14}
"""
import collections, datetime, glob, importlib.util, json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)  # the .agent folder
ROOT = os.path.dirname(AGENT)
CFG = {"startup_files": ["CLAUDE.md", "how/skills/seed/SKILL.md", "how/always.md", "MEMORY.md"], "startup_budget_tokens": 5000, "stale_days": 14, "next_days": 7, "growth_pct": 25, "growth_bytes": 1024}
for _f in (os.path.join(HERE, "audit.json"), os.path.join(AGENT, "config.json")):
    if os.path.exists(_f):
        CFG.update({k: v for k, v in json.load(open(_f)).items() if k in CFG})
TODAY = datetime.date.today()
STATE = os.path.join(AGENT, "_state", "sizes.json")
tok = lambda p: len(open(os.path.join(ROOT, p), "rb").read()) // 4 if os.path.exists(os.path.join(ROOT, p)) else 0


def days_old(s):
    m = re.search(r"(\d{4})-(\d{2})-(\d{2})", s or "")
    return (TODAY - datetime.date(*map(int, m.groups()))).days if m else None


def areas():
    out = {}
    for p in glob.glob(os.path.join(ROOT, "how/_compiled/boot-*.md")):
        out[os.path.basename(p)[5:-3]] = os.path.relpath(p, ROOT).replace(os.sep, "/")
    return out


def startup(find):
    fixed = sum(tok(f) for f in CFG["startup_files"])
    rows = sorted(((fixed + tok(b), a) for a, b in areas().items()), reverse=True) or [(fixed, "all")]
    over = [(t, a) for t, a in rows if t > CFG["startup_budget_tokens"]]
    near = [a for t, a in rows if 0.8 * CFG["startup_budget_tokens"] < t <= CFG["startup_budget_tokens"]]
    for t, a in over:
        find.append("STARTUP %s loads ~%d tokens (budget %d): trim its boot file or let ctx.py replace it" % (a, t, CFG["startup_budget_tokens"]))
    if near:
        find.append("STARTUP within 20%% of the %d-token budget: %s" % (CFG["startup_budget_tokens"], ", ".join(near)))
    return fixed, rows


def loaded_files():
    fs = CFG["startup_files"] + [v for v in areas().values()]
    return {f: os.path.getsize(os.path.join(ROOT, f)) for f in fs if os.path.exists(os.path.join(ROOT, f))}


def growth(find, save):
    cur = loaded_files()
    if os.path.exists(STATE):
        old = json.load(open(STATE)).get("files", {})
        for f, b in cur.items():
            o = old.get(f)
            if o and b - o >= CFG["growth_bytes"] and (b - o) * 100 / o >= CFG["growth_pct"]:
                find.append("GROWTH %s grew %d -> %d bytes since the last snapshot" % (f, o, b))
    if save:
        os.makedirs(os.path.dirname(STATE), exist_ok=True)
        json.dump({"date": str(TODAY), "files": cur}, open(STATE, "w"), indent=1, sort_keys=True)


def stale(find):
    for p in glob.glob(os.path.join(ROOT, "*/next.md")) + glob.glob(os.path.join(ROOT, "classes/*/next.md")):
        d = days_old(open(p, encoding="utf-8").readline())
        if d is not None and d > CFG["next_days"]:
            find.append("STALE %s is %d days old (a hint, not a plan): check against the card or delete" % (os.path.relpath(p, ROOT), d))
    for p in glob.glob(os.path.join(ROOT, "classes/*/log.md")) + [os.path.join(ROOT, f) for f in ("planner/log.md", "career/log.md", "lattice/log.md")]:
        if not os.path.exists(p):
            continue
        ds = [days_old(l) for l in open(p, encoding="utf-8") if l.startswith("- 20")]
        ds = [d for d in ds if d is not None]
        if ds and min(ds) > CFG["stale_days"]:
            find.append("STALE %s: newest entry %d days old (fine if the area is dormant)" % (os.path.relpath(p, ROOT), min(ds)))


def rules(find):
    spec = importlib.util.spec_from_file_location("rule", os.path.join(HERE, "rule.py"))
    r = importlib.util.module_from_spec(spec); spec.loader.exec_module(r)
    ex = [e for e in r.existing() if not e[0].startswith("how/decisions")]
    for l in open(r.ALWAYS, encoding="utf-8"):
        m = re.match(r"- (A\d+) \(\+(\d+)/-(\d+)\)", l)
        if m and int(m.group(3)) > int(m.group(2)):
            find.append("RULES %s is more harmful than helpful: revise or drop" % m.group(1))
    ws = [(e, r.words(e[2])) for e in ex]
    pairs = []
    for i in range(len(ws)):
        for j in range(i + 1, len(ws)):
            a, b = ws[i][1], ws[j][1]
            if a and b and len(a & b) / len(a | b) >= 0.55:
                pairs.append((ws[i][0], ws[j][0]))
    for a, b in pairs[:3]:
        find.append("RULES near-duplicates %s:%d and %s:%d: merge" % (a[0], a[1], b[0], b[1]))


def hotspots(find):
    p = os.path.join(AGENT, "usage.md")
    if not os.path.exists(p):
        return 0
    calls, big, n = collections.Counter(), collections.Counter(), 0
    for l in open(p, encoding="utf-8"):
        c = [x.strip() for x in l.split("|")]
        if len(c) >= 6 and re.match(r"\d{4}-", c[0]):
            n += 1
            m = re.search(r"\d+", c[3])
            calls[c[1].split(" (")[0]] += int(m.group()) if m else 0
            for f in re.split(r",\s*", c[4]):
                if f and f != "-":
                    big[f] += 1
    if n >= 3:
        a, k = calls.most_common(1)[0]
        find.append("HOTSPOT %s used the most tool calls (%d of %d logged): optimize that area first" % (a, k, sum(calls.values())))
        f, k = big.most_common(1)[0]
        if k >= 2:
            find.append("HOTSPOT %s opened in %d chats: summarize or split it into the boot file" % (f, k))
    return n


def main():
    a = sys.argv[1:]
    find = []
    fixed, rows = startup(find)
    growth(find, "--save" in a)
    stale(find); rules(find); n = hotspots(find)
    out = []
    if "--quiet" not in a:
        out.append("audit %s: startup tokens per area (fixed part ~%d): %s" % (TODAY, fixed, ", ".join("%s %d" % (b, t) for t, b in rows)))
        out.append("usage lines logged: %d" % n)
    out += find or (["audit: no findings"] if "--quiet" not in a else [])
    if find:
        out.append("-> fix the top finding if it takes under 5 tool calls; else add one line to lattice/BACKLOG.md")
    txt = "\n".join(out)
    print(txt)
    if "--report" in a:
        p = os.path.join(ROOT, a[a.index("--report") + 1])
        os.makedirs(os.path.dirname(p), exist_ok=True)
        open(p, "w", encoding="utf-8", newline="\n").write(txt + "\n")
    return 1 if "--strict" in a and any(f.startswith("STARTUP") and " loads ~" in f for f in find) else 0


if __name__ == "__main__":
    sys.exit(main())
