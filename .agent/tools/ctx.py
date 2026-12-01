#!/usr/bin/env python3
"""Budgeted retrieval for Foundry (stdlib only, costs zero tokens to run).

Ranks repo chunks against the task with BM25, then picks greedily by value per token
with a redundancy penalty (maximal marginal relevance) until the token budget is spent.
Greedy selection is near-optimal for coverage-type objectives (1 - 1/e).

Usage:
  python3 how/tools/ctx.py "task words" [--budget 2500] [--explain]
  python3 how/tools/ctx.py --last      newest <area>/next.md (for a bare "continue")
Tokens are estimated as chars/4. how/always.md is excluded (it is read in every chat anyway).
"""
import glob, json, math, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)  # "how" in Foundry, ".agent" in other repos
ROOT = os.path.dirname(AGENT)
SOURCES = ["how/*.md", "how/decisions/*.md", "classes/*/CONTEXT.md", "classes/*/errors.md",
           "planner/CONTEXT.md", "career/CONTEXT.md", "lattice/BACKLOG.md", "*/next.md", "classes/*/next.md"]  # Foundry defaults; other repos use .agent/config.json
SKIP = {os.path.relpath(os.path.join(AGENT, f), ROOT).replace(os.sep, "/") for f in ("always.md", "usage.md")}
MAX_BYTES = 300 * 1024  # skip data-sized files
CODE = (".py", ".js", ".ts", ".m", ".c", ".cpp", ".h", ".v", ".sv", ".java", ".r", ".jl")
if os.path.exists(os.path.join(AGENT, "config.json")):  # optional: {"sources": [...], "skip": [...]}
    _c = json.load(open(os.path.join(AGENT, "config.json")))
    SOURCES, SKIP = _c.get("sources", SOURCES), SKIP | set(_c.get("skip", []))
STOP = set("the a an and or of to in on for is it be as at by with this that from are was not no do dont use "
           "any all one you your her she when then if so but can will have has had into out up".split())
LAM, K1, B, FLOOR = 0.7, 1.5, 0.75, 40


def toks(s):
    return [w for w in re.findall(r"[a-z0-9]+", s.lower()) if len(w) > 1 and w not in STOP]


def chunks():
    out, seen = [], set()
    for pat in SOURCES:
        for p in sorted(glob.glob(os.path.join(ROOT, pat), recursive=True)):
            rel = os.path.relpath(p, ROOT).replace(os.sep, "/")
            if rel in SKIP or rel in seen or not os.path.isfile(p) or os.path.getsize(p) > MAX_BYTES or "/." in "/" + rel and not rel.startswith(".agent"):
                continue
            seen.add(rel)
            head, cur, start = "", [], 0
            lines = open(p, encoding="utf-8", errors="replace").read().split("\n")
            code = rel.endswith(CODE)

            def flush():
                text = "\n".join(cur).strip()
                if len(text) >= 25:
                    out.append({"path": rel, "line": start, "head": head, "text": text})
                cur.clear()

            fm = bool(lines) and lines[0].strip() == "---" and not code
            for i, ln in enumerate(lines, 1):
                if fm:
                    fm = not (i > 1 and ln.strip() == "---")
                    continue
                if code:
                    if re.match(r"(def |class |function |async def |module |export )", ln):
                        flush(); head = ln.strip()[:60]; start = i
                    if not cur:
                        start = i
                    cur.append(ln)
                    continue
                if ln.startswith("#"):
                    flush(); head = ln.lstrip("# ").strip(); continue
                new_item = ln.startswith("- ") or (ln.startswith("|") and not (cur and cur[-1].startswith("|")))
                if ln.strip() == "" or new_item:
                    flush()
                    if ln.strip() == "":
                        continue
                if not cur:
                    start = i
                cur.append(ln)
            flush()
    return out


def jac(a, b):
    return len(a & b) / len(a | b) if a and b else 0.0


def main():
    a = sys.argv[1:]
    if "--last" in a:
        fs = sorted(glob.glob(os.path.join(ROOT, "*/next.md")) + glob.glob(os.path.join(ROOT, "classes/*/next.md")),
                    key=os.path.getmtime, reverse=True)
        if not fs:
            print("no next.md files"); return 0
        print("# " + os.path.relpath(fs[0], ROOT) + "\n" + open(fs[0], encoding="utf-8").read())
        return 0
    budget, explain = 2500, "--explain" in a
    if "--budget" in a:
        budget = int(a[a.index("--budget") + 1])
    words = [x for i, x in enumerate(a) if not x.startswith("--") and (i == 0 or a[i - 1] != "--budget")]
    q = set(toks(" ".join(words)))
    if not q:
        print(__doc__); return 1
    cs = chunks()
    for c in cs:
        c["t"] = toks(c["path"].replace("/", " ").replace(".", " ") + " " + c["head"] + " " + c["text"])
        c["set"] = set(c["t"])
        c["tok"] = max(len(c["text"]) // 4, 1)
    n = len(cs)
    avg = sum(len(c["t"]) for c in cs) / n
    df = {w: sum(1 for c in cs if w in c["set"]) for w in q}
    for c in cs:
        s = 0.0
        for w in q:
            tf = c["t"].count(w)
            if tf:
                idf = math.log(1 + (n - df[w] + 0.5) / (df[w] + 0.5))
                s += idf * tf * (K1 + 1) / (tf + K1 * (1 - B + B * len(c["t"]) / avg))
        c["rel"] = s
    cand = [c for c in cs if c["rel"] > 0]
    if not cand:
        print("no matches"); return 0
    mx = max(c["rel"] for c in cand)
    sel, used = [], 0
    while cand:
        best, bv, bg = None, 0, 0
        for c in cand:
            if used + c["tok"] > budget:
                continue
            red = max((jac(c["set"], s["set"]) for s in sel), default=0.0)
            g = LAM * c["rel"] / mx - (1 - LAM) * red
            v = g / max(c["tok"], FLOOR)
            if g > 0.08 and v > bv:
                best, bv, bg = c, v, g
        if not best:
            break
        sel.append(best); used += best["tok"]; cand.remove(best)
        if explain:
            print("[pick %s:%d rel=%.2f gain=%.2f tok=%d]" % (best["path"], best["line"], best["rel"] / mx, bg, best["tok"]))
    for c in sorted(sel, key=lambda c: (c["path"], c["line"])):
        print("## %s:%d  (%s)\n%s\n" % (c["path"], c["line"], c["head"], c["text"]))
    print("-- %d chunks, ~%d tokens of %d budget; %d chunks indexed" % (len(sel), used, budget, n))
    return 0


if __name__ == "__main__":
    sys.exit(main())
