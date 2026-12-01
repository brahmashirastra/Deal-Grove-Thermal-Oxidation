#!/usr/bin/env python3
"""Self-check and delta updates for rules (stdlib only, zero tokens).

  rule.py check "<proposed bullet>" [--on-purpose "<what it replaces and why>"] [--rules]   (--rules: line is for how/rules.md, max 480 chars, no always.md size check)
  rule.py add   "<bullet>" [--on-purpose ...]     appends to how/always.md after the check passes
  rule.py mark  A3 helpful|harmful                bumps the counters on an always.md bullet
  rule.py report                                  bullets never helpful or more harmful than helpful

The check (exit 1 on any FAIL): short (<= 330 chars), has a [tag], not a near-duplicate of an
existing rule or decision (edit that one instead), no unacknowledged conflict with a rule or
decision (opposite polarity on the same words; decisions win), does not weaken this check, and
the target file stays under its size limit. A conflict is allowed only with --on-purpose.
"""
import glob, json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)  # "how" in Foundry, ".agent" in other repos
ROOT = os.path.dirname(AGENT)
ALWAYS = os.path.join(AGENT, "always.md")
RULE_FILES = ["how/rules.md", "how/decisions/*.md", "how/notes.md"]
if os.path.exists(os.path.join(AGENT, "config.json")):
    RULE_FILES = json.load(open(os.path.join(AGENT, "config.json"))).get("rule_files", RULE_FILES)
LIMIT_BYTES = 1536
NEG = re.compile(r"\b(never|don't|dont|do not|no|stop|avoid)\b", re.I)
POS = re.compile(r"\b(always|must|prefer|every|do)\b", re.I)
STOP = set("the a an and or of to in on for is it be as at by with this that from are was not no do dont use any all "
           "one you your her she when then if so but can will have has had into out up never always must prefer".split())


def words(s):
    return {w for w in re.findall(r"[a-z0-9]+", re.sub(r"\(\+\d+/-\d+\)|\bA\d+\b", "", s.lower())) if len(w) > 2 and w not in STOP}


def existing():
    out = []
    for pat in [os.path.relpath(ALWAYS, ROOT)] + RULE_FILES:
        for p in sorted(glob.glob(os.path.join(ROOT, pat))):
            rel = os.path.relpath(p, ROOT)
            for i, ln in enumerate(open(p, encoding="utf-8").read().split("\n"), 1):
                if ln.startswith("- "):
                    out.append((rel, i, ln))
    return out


def check(line, on_purpose, rules_file=False):
    fails, notes = [], []
    mx = 480 if rules_file else 330
    if len(line) > mx:
        fails.append("too long (%d chars, max %d): shorten or split into an existing line" % (len(line), mx))
    if not re.search(r"\[[a-z]+\]", line):
        fails.append("no [tag] (e.g. [tidy] [build] [ui] [writing])")
    if re.search(r"(skip|ignore|bypass|disable|turn off).{0,30}(rule\.py|self-?check|check_sizes)", line, re.I):
        fails.append("weakens the self-check; not allowed")
    w = words(line)
    neg = bool(NEG.search(line))
    for rel, i, ln in existing():
        v = words(ln)
        if not w or not v:
            continue
        j = len(w & v) / len(w | v)
        if j >= 0.5:
            fails.append("near-duplicate of %s:%d (edit that line instead): %s" % (rel, i, ln[:90]))
        elif len(w & v) >= 3 and neg != bool(NEG.search(ln)) and (POS.search(ln) or NEG.search(ln)) and j >= 0.15:
            msg = "possible conflict with %s:%d%s: %s" % (rel, i, " (a dated decision, it wins)" if "decisions" in rel else "", ln[:90])
            (notes if on_purpose else fails).append(msg)
    if on_purpose:
        notes.append("on purpose: " + on_purpose + " (log the replaced line in _archive/how-history/)")
    cur = len(open(ALWAYS, "rb").read()) if os.path.exists(ALWAYS) else 0
    if not rules_file and cur + len(line) + 1 > LIMIT_BYTES:
        fails.append("how/always.md would exceed %d bytes (now %d): merge or drop a bullet first" % (LIMIT_BYTES, cur))
    return fails, notes


def main():
    a = sys.argv[1:]
    if not a:
        print(__doc__); return 1
    cmd = a[0]
    op = a[a.index("--on-purpose") + 1] if "--on-purpose" in a else ""
    if cmd in ("check", "add"):
        line = a[1].strip()
        fails, notes = check(line, op, "--rules" in a)
        for f in fails:
            print("FAIL " + f)
        for n in notes:
            print("NOTE " + n)
        if fails:
            return 1
        if cmd == "add":
            txt = open(ALWAYS, encoding="utf-8").read().rstrip("\n").split("\n")
            ids = [int(m.group(1)) for l in txt for m in [re.match(r"- A(\d+) ", l)] if m]
            new = "- A%d (+0/-0) %s" % (max(ids, default=0) + 1, re.sub(r"^- ", "", line))
            open(ALWAYS, "w", encoding="utf-8", newline="\n").write("\n".join(txt + [new]) + "\n")
            print("added: " + new[:80])
        else:
            print("PASS")
        return 0
    txt = open(ALWAYS, encoding="utf-8").read().split("\n")
    if cmd == "mark":
        rid, kind = a[1], a[2]
        for k, l in enumerate(txt):
            m = re.match(r"- (%s) \(\+(\d+)/-(\d+)\)" % re.escape(rid), l)
            if m:
                h, x = int(m.group(2)) + (kind == "helpful"), int(m.group(3)) + (kind == "harmful")
                txt[k] = l.replace(m.group(0), "- %s (+%d/-%d)" % (rid, h, x), 1)
                open(ALWAYS, "w", encoding="utf-8", newline="\n").write("\n".join(txt))
                print(txt[k][:70]); return 0
        print("no such id"); return 1
    if cmd == "report":
        for l in txt:
            m = re.match(r"- (A\d+) \(\+(\d+)/-(\d+)\)", l)
            if m and (int(m.group(3)) > int(m.group(2)) or int(m.group(2)) + int(m.group(3)) == 0):
                print("%s helpful=%s harmful=%s%s" % (m.group(1), m.group(2), m.group(3),
                      "  (never marked: keep a few weeks, then drop)" if m.group(2) == m.group(3) == "0" else "  -> revise or drop"))
        return 0
    print(__doc__); return 1


if __name__ == "__main__":
    sys.exit(main())
