#!/usr/bin/env python3
"""Pick the best diverse set of brainstorm ideas (stdlib only, zero tokens).

Objective: f(S) = sum(quality) + mu * |cells covered|, a monotone submodular function, so greedy
selection is within 1 - 1/e of the best possible set of k. Marginal gain of an idea = its quality
plus mu per newly covered cell. Also reports empty cells (aim the next round there) and stops
early when the best remaining idea's novelty (mu per new cell) falls under --stop (diminishing returns).

Input JSON (file or '-'): [{"id": "A", "q": 4, "cells": ["who:nurse", "mech:market", "when:before"]}, ...]
  q = 0-5 how good the idea is (honest, before looking at diversity).
  cells = one value per axis (who / when / mechanism / medium / scale / ...), same spelling every time.
Usage: python3 how/tools/pick.py ideas.json [--k 8] [--mu 1.5] [--stop 1.0] [--grid "who:a,b;mech:x,y"]
"""
import json, sys


def main():
    a = sys.argv[1:]
    if not a:
        print(__doc__); return 1
    opt = lambda k, d: float(a[a.index(k) + 1]) if k in a else d
    k, mu, stop = int(opt("--k", 8)), opt("--mu", 1.5), opt("--stop", 1.0)
    ideas = json.load(sys.stdin if a[0] == "-" else open(a[0], encoding="utf-8"))
    covered, picks, rest = set(), [], list(ideas)
    while rest and len(picks) < k:
        gain = lambda i: i["q"] + mu * len(set(i["cells"]) - covered)
        best = max(rest, key=gain)
        g = gain(best)
        if picks and mu * len(set(best["cells"]) - covered) < stop:
            print("stop: best remaining idea adds no new cell (novelty gain < %.1f)" % stop); break
        new = sorted(set(best["cells"]) - covered)
        picks.append(best); rest.remove(best); covered |= set(best["cells"])
        print("%d. %s  q=%s  gain=%.1f  new cells: %s" % (len(picks), best["id"], best["q"], g, ", ".join(new) or "none"))
    if "--grid" in a:
        want = {"%s:%s" % (ax.split(":")[0].strip(), v.strip())
                for ax in a[a.index("--grid") + 1].split(";") for v in ax.split(":")[1].split(",")}
        print("empty cells (next round): " + (", ".join(sorted(want - covered)) or "none"))
    print("covered %d cells; dropped: %s" % (len(covered), ", ".join(i["id"] for i in rest) or "none"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
