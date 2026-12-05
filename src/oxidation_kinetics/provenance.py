"""Provenance chains (rigor layer R1, item 1): every number in the model traced to a printed source, re-checked.

`data/provenance.yaml` holds one record per constant (or per table). The checker
1. finds every numeric site: each number leaf in the parameter data files and each number in a module-level
   UPPER_CASE constant (or dataclass default) in the package source;
2. requires each site to be covered by a record, and each record to carry its full chain: source key, citation,
   DOI or ISBN, page and table/cell locator, the printed text, the printed units, the status, who verified it from
   which page image, and the uncertainty the source states (or an explicit `not_stated`);
3. re-computes the chain: printed text -> number -> pint conversion to the code's units -> the value in the code,
   and, where a record names `runtime` paths, the value the loaders hand the model.
Anything missing, mismatched, unverified or disputed is a failure, listed by site. Nothing is skipped silently.
This file is kept identical in the oxidation and implant repos (no imports between suite repos).

CLI: `python scripts/check_provenance.py [--strict] [--json] [--list]`.
"""
from __future__ import annotations

import ast
import fnmatch
import importlib
import json
import math
import re
from dataclasses import dataclass, field
from functools import lru_cache
from importlib import resources
from pathlib import Path

import yaml

from . import units as U

PACKAGE = __name__.split(".")[0]
PKG_DIR = Path(__file__).resolve().parent
RECORDS_FILE = "data/provenance.yaml"

STATUSES = ("verified in print", "second-hand", "unverified", "own calculation", "design choice", "definition")
SOURCED = ("verified in print", "second-hand", "unverified")
UNC_OK = ("stated", "not_stated")           # an explicit answer from the source
UNC_EXEMPT = ("exact", "design choice")     # definitions and design choices carry no published uncertainty
REL_TOL = 1e-9

_FLOAT = re.compile(r"^[+-]?(\d+\.?\d*|\.\d+)[eE][+-]?\d+$")
_DECISION = re.compile(r"^## (D-\d+)\b", re.M)


def _numbers(obj):
    """PyYAML reads 1.04e5 as a string; convert exponent-form strings the way paramdata does."""
    if isinstance(obj, dict):
        return {k: _numbers(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_numbers(v) for v in obj]
    if isinstance(obj, str) and _FLOAT.match(obj):
        return float(obj)
    return obj


def _is_num(v) -> bool:
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def _key(k) -> str:
    return ",".join(str(x) for x in k) if isinstance(k, tuple) else str(k)


def flatten(obj, prefix=""):
    """{path: number} for every number leaf; dict keys and list indices become '/'-separated path parts."""
    out = {}
    if _is_num(obj):
        out[prefix] = float(obj)
    elif isinstance(obj, dict):
        for k, v in obj.items():
            out.update(flatten(v, f"{prefix}/{_key(k)}"))
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            out.update(flatten(v, f"{prefix}/{i}"))
    return out


# ---------------------------------------------------------------------------------------------------------------
# Sites: where numbers live
# ---------------------------------------------------------------------------------------------------------------

def _python_sites(path: Path, rel: str) -> dict:
    tree = ast.parse(path.read_text("utf-8"))
    out = {}

    def take(name, value_node):
        nums = [c for c in ast.walk(value_node) if isinstance(c, ast.Constant) and _is_num(c.value)]
        if not nums:
            return
        try:
            out.update(flatten(ast.literal_eval(value_node), f"{rel}#{name}"))
        except (ValueError, TypeError, SyntaxError):
            # computed expression: each literal number inside it is its own site, in source order
            for i, c in enumerate(nums):
                out[f"{rel}#{name}/@lit{i}"] = float(c.value)

    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            if node.targets[0].id.isupper():
                take(node.targets[0].id, node.value)
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name) and node.value is not None:
            if node.target.id.isupper():
                take(node.target.id, node.value)
        elif isinstance(node, ast.ClassDef):
            for b in node.body:
                if isinstance(b, ast.AnnAssign) and isinstance(b.target, ast.Name) and b.value is not None:
                    take(f"{node.name}.{b.target.id}", b.value)
    return out


def _yaml_sites(rel: str) -> dict:
    data = _numbers(yaml.safe_load((PKG_DIR / rel).read_text("utf-8")))
    return flatten(data, f"{rel}#")


@lru_cache(maxsize=None)
def load_records() -> dict:
    text = resources.files(PACKAGE).joinpath(RECORDS_FILE).read_text("utf-8")
    return yaml.safe_load(text)


def scan_sites(config: dict) -> dict:
    """{site: value} for every number the checker must see traced."""
    sites = {}
    exclude = set(config.get("python_exclude", ()))
    for path in sorted(PKG_DIR.glob("*.py")):
        if path.name in exclude:
            continue
        sites.update(_python_sites(path, path.name))
    for rel in config.get("yaml", ()):
        sites.update(_yaml_sites(rel))
    return sites


# ---------------------------------------------------------------------------------------------------------------
# Runtime paths: "module:NAME/key/key" or "module:func(arg,arg)/key"
# ---------------------------------------------------------------------------------------------------------------

_CALL = re.compile(r"^(\w+)\((.*)\)$")


def resolve_runtime(path: str):
    mod_name, _, rest = path.partition(":")
    obj = importlib.import_module(f"{PACKAGE}.{mod_name}")
    head, *keys = rest.split("/")
    m = _CALL.match(head)
    if m:
        args = [a.strip() for a in m.group(2).split(",") if a.strip()]
        obj = getattr(obj, m.group(1))(*args)
    else:
        obj = getattr(obj, head)
    for k in keys:
        if isinstance(obj, dict):
            for cand in (k, _try_num(k)):
                if cand in obj:
                    obj = obj[cand]
                    break
            else:
                raise KeyError(k)
        elif isinstance(obj, (list, tuple)):
            obj = obj[int(k)]
        else:
            obj = getattr(obj, k)
    return float(obj)


def _try_num(k):
    try:
        return int(k)
    except ValueError:
        try:
            return float(k)
        except ValueError:
            return k


# ---------------------------------------------------------------------------------------------------------------
# Checks
# ---------------------------------------------------------------------------------------------------------------

@dataclass
class Result:
    sites: dict
    covered: dict = field(default_factory=dict)     # site -> record id
    failures: list = field(default_factory=list)    # (category, site or record, message)
    unc: dict = field(default_factory=dict)          # record id -> uncertainty status

    def fail(self, cat, where, msg):
        self.failures.append((cat, where, msg))

    @property
    def failing_sites(self) -> set:
        bad = set()
        for _, where, _ in self.failures:
            bad.update(s for s in self.sites if s == where or s.startswith(where + "/"))
        return bad

    def counts(self) -> dict:
        bad = self.failing_sites
        n = len(self.sites)
        cats = {}
        for cat, _, _ in self.failures:
            cats[cat] = cats.get(cat, 0) + 1
        uc = {}
        for s in self.sites:
            st = self.unc.get(self.covered.get(s), "untraced")
            uc[st] = uc.get(st, 0) + 1
        return {"numbers": n, "pass": n - len(bad), "fail": len(bad), "failures_by_category": cats,
                "uncertainty_by_status": uc}


def _close(a: float, b: float) -> bool:
    return math.isclose(a, b, rel_tol=REL_TOL, abs_tol=1e-300)


def _decisions() -> set:
    for base in (PKG_DIR.parents[1], Path.cwd()):
        p = base / "DECISIONS.md"
        if p.exists():
            return set(_DECISION.findall(p.read_text("utf-8")))
    return set()


def _in(site: str, prefix: str) -> bool:
    return site == prefix or site.startswith(prefix + "/")


def check(records: dict | None = None) -> Result:
    records = records or load_records()
    config = records.get("scan", {})
    sites = scan_sites(config)
    res = Result(sites=sites)
    decisions = _decisions()
    seen_ids = set()

    for rec in records.get("records", []):
        rid = rec.get("site", "?")
        if rid in seen_ids:
            res.fail("BROKEN", rid, "two records for the same site")
        seen_ids.add(rid)
        leaves = {s: v for s, v in sites.items() if _in(s, rid)}
        if not leaves:
            res.fail("ORPHAN", rid, "record names a site that holds no number (moved or renamed?)")
            continue
        for s in leaves:
            if s in res.covered:
                res.fail("BROKEN", s, f"covered by two records: {res.covered[s]} and {rid}")
            res.covered[s] = rid
        _check_record(rec, rid, leaves, decisions, sites, res)

    for s in sites:
        if s not in res.covered:
            res.fail("UNTRACED", s, f"value {sites[s]:g} has no provenance record")
    return res


def _check_record(rec, rid, leaves, decisions, sites, res):
    status = rec.get("status")
    if status not in STATUSES:
        res.fail("INCOMPLETE", rid, f"status {status!r} is not one of {STATUSES}")
        return
    code_units = rec.get("code_units")
    if code_units is None:
        res.fail("INCOMPLETE", rid, "code_units missing")
    else:
        for u in (code_units.values() if isinstance(code_units, dict) else [code_units]):
            try:
                U.unit(u)
            except Exception as e:  # noqa: BLE001
                res.fail("BROKEN", rid, f"code_units {u!r} is not a unit pint knows ({e})")
                code_units = None
                break

    if rec.get("dispute"):
        d = rec["dispute"]
        res.fail("DISPUTED", rid, f"{d.get('register', 'register entry pending')}: {d.get('note', '')}".strip())

    unc = rec.get("uncertainty") or {}
    ust = unc.get("status", "not_read")
    res.unc[rid] = ust
    if status in SOURCED or status == "own calculation":
        if ust == "stated":
            if unc.get("value") is None or not unc.get("kind") or not unc.get("printed"):
                res.fail("UNCERTAINTY", rid, "stated uncertainty needs value, kind and the printed text")
        elif ust == "not_stated":
            if not unc.get("checked"):
                res.fail("UNCERTAINTY", rid, "not_stated needs `checked`: which page image showed no uncertainty")
        else:
            res.fail("UNCERTAINTY", rid, "uncertainty not read from the source yet (needs stated or not_stated)")

    if status in SOURCED:
        _check_sourced(rec, rid, leaves, code_units, res)
    elif status == "design choice":
        d = rec.get("decision")
        if not d or d not in decisions:
            res.fail("BROKEN", rid, f"design choice must name a DECISIONS.md entry; {d!r} not found")
        _check_values(rec, rid, leaves, res)
    elif status == "definition":
        if not rec.get("definition"):
            res.fail("INCOMPLETE", rid, "definition text missing")
        ident = rec.get("units_identity")
        if ident:
            try:
                expect = (U.to_magnitude(0.0, ident["from"], ident["to"]) if ident.get("offset")
                          else U.factor(ident["from"], ident["to"]))
            except Exception as e:  # noqa: BLE001
                res.fail("BROKEN", rid, f"units identity does not convert: {e}")
            else:
                for s, v in leaves.items():
                    if not _close(v, expect):
                        res.fail("BROKEN", s, f"code {v:g} but pint gives {expect:g} for {ident['from']} -> {ident['to']}")
        else:
            _check_values(rec, rid, leaves, res)
    elif status == "own calculation":
        _check_formula(rec, rid, leaves, sites, res)

    if rec.get("same_as"):
        other = rec["same_as"]
        for s, v in leaves.items():
            twin = other + s[len(rid):]
            if twin not in sites:
                res.fail("BROKEN", s, f"same_as target {twin} holds no number")
            elif not _close(v, sites[twin]):
                res.fail("BROKEN", s, f"code {v:g} differs from {twin} = {sites[twin]:g}")

    for rt in rec.get("runtime", []) or []:
        try:
            got = resolve_runtime(rt["path"])
        except Exception as e:  # noqa: BLE001
            res.fail("BROKEN", rid, f"runtime path {rt.get('path')!r} does not resolve: {e}")
            continue
        src = leaves.get(rid + rt.get("leaf", ""), next(iter(leaves.values())))
        try:
            expect = U.to_magnitude(src, code_units, rt["units"])
        except Exception as e:  # noqa: BLE001
            res.fail("BROKEN", rid, f"runtime units {rt['units']!r} vs code_units {code_units!r}: {e}")
            continue
        if not _close(got, expect):
            res.fail("BROKEN", rid, f"loader hands the model {got:g} {rt['units']} at {rt['path']}, "
                                    f"but {src:g} {code_units} is {expect:g} {rt['units']}")


def _printed_cells(rec) -> dict | None:
    pr = rec.get("printed") or {}
    if "text" in pr:
        return {"": pr["text"]}
    if "cells" in pr:
        return {("" if k in ("", "/") else ("/" + str(k).lstrip("/"))): v for k, v in pr["cells"].items()}
    return None


def _check_sourced(rec, rid, leaves, code_units, res):
    src = rec.get("source") or {}
    missing = [k for k in ("key", "citation", "locator") if not src.get(k)]
    if not (src.get("page_pdf") or re.search(r"\bp(p)?\.\s?\d", str(src.get("locator", "")))):
        missing.append("page")
    if missing:
        res.fail("INCOMPLETE", rid, "source lacks " + ", ".join(missing))
    status = rec["status"]
    vb = rec.get("verified_by") or {}
    if status == "verified in print":
        if not vb.get("ref") or "image" not in str(vb.get("method", "")):
            res.fail("INCOMPLETE", rid, "verified in print needs verified_by.ref and a page-image method")
    else:
        res.fail("UNVERIFIED", rid, f"status {status!r}: nobody has read this number on the page image")
    _check_values(rec, rid, leaves, res, code_units)


def _units_for(code_units, rel: str):
    """code_units is one units string, or {glob over the cell path: units} for a table with mixed columns."""
    if not isinstance(code_units, dict):
        return code_units
    for pat, u in code_units.items():
        if fnmatch.fnmatchcase(rel, pat):
            return u
    return None


def _check_values(rec, rid, leaves, res, code_units=None):
    cells = _printed_cells(rec)
    if cells is None:
        if rec["status"] in SOURCED:
            res.fail("INCOMPLETE", rid, "printed text missing")
        return
    pr_units = (rec.get("printed") or {}).get("units", "as code")
    for s, v in leaves.items():
        rel = s[len(rid):]
        cu = _units_for(code_units, rel)
        pu = cu if pr_units == "as code" else pr_units
        try:
            fac = U.factor(pu, cu) if (cu is not None and pu is not None) else 1.0
        except Exception as e:  # noqa: BLE001
            res.fail("BROKEN", s, f"printed units {pu!r} do not convert to code units {cu!r}: {e}")
            continue
        if rel not in cells:
            res.fail("INCOMPLETE", s, "no printed text for this cell")
            continue
        try:
            printed = U.parse_printed(cells[rel])
        except ValueError:
            res.fail("BROKEN", s, f"printed text {cells[rel]!r} is not a number")
            continue
        if not _close(printed * fac, v):
            res.fail("BROKEN", s, f"code {v:g} but printed {cells[rel]!r} {pu} is {printed * fac:g} {cu}")
    extra = set(cells) - {s[len(rid):] for s in leaves}
    for rel in sorted(extra):
        res.fail("BROKEN", rid + rel, "printed cell has no number in the code")


_OPS = {ast.Add: lambda a, b: a + b, ast.Sub: lambda a, b: a - b, ast.Mult: lambda a, b: a * b,
        ast.Div: lambda a, b: a / b, ast.Pow: lambda a, b: a ** b}


def _eval(node, env):
    if isinstance(node, ast.Expression):
        return _eval(node.body, env)
    if isinstance(node, ast.Constant) and _is_num(node.value):
        return float(node.value)
    if isinstance(node, ast.Name) and node.id in env:
        return env[node.id]
    if isinstance(node, ast.BinOp) and type(node.op) in _OPS:
        return _OPS[type(node.op)](_eval(node.left, env), _eval(node.right, env))
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
        return -_eval(node.operand, env)
    raise ValueError(f"unsupported expression {ast.dump(node)[:60]}")


def _check_formula(rec, rid, leaves, sites, res):
    f = rec.get("formula")
    if not f:
        res.fail("INCOMPLETE", rid, "own calculation needs a formula over named inputs")
        return
    env = {}
    for name, site in (rec.get("inputs") or {}).items():
        if isinstance(site, (int, float)):
            env[name] = float(site)
        elif site in sites:
            env[name] = sites[site]
        else:
            res.fail("BROKEN", rid, f"formula input {name} -> {site} holds no number")
            return
    try:
        val = _eval(ast.parse(f, mode="eval"), env)
    except Exception as e:  # noqa: BLE001
        res.fail("BROKEN", rid, f"formula does not evaluate: {e}")
        return
    for s, v in leaves.items():
        tol = float(rec.get("formula_rel_tol", REL_TOL))
        if not math.isclose(v, val, rel_tol=tol):
            res.fail("BROKEN", s, f"code {v:g} but {f} = {val:.6g}")


# ---------------------------------------------------------------------------------------------------------------
# Lookups used by uncertainty.py
# ---------------------------------------------------------------------------------------------------------------

def record_for(site: str) -> dict | None:
    """The record covering a site (exact or table prefix)."""
    best = None
    for rec in load_records().get("records", []):
        if _in(site, rec["site"]) and (best is None or len(rec["site"]) > len(best["site"])):
            best = rec
    return best


def relative_sigma(site: str, value: float):
    """(relative 1-sigma, status) for one site. status: stated | not_stated | not_read | exact | design choice."""
    rec = record_for(site)
    if rec is None:
        return 0.0, "untraced"
    unc = rec.get("uncertainty") or {}
    st = unc.get("status", "not_read")
    if st != "stated":
        return 0.0, st
    kind, val = unc["kind"], float(unc["value"])
    if kind == "relative_1sigma":
        return val, st
    if kind == "absolute_1sigma":
        return abs(val / value), st
    if kind == "absolute_range_half_width":       # +/- w read as a uniform interval: sigma = w / sqrt(3)
        return abs(val / value) / math.sqrt(3.0), st
    raise ValueError(f"unknown uncertainty kind {kind!r} for {site}")


# ---------------------------------------------------------------------------------------------------------------
# Report / CLI
# ---------------------------------------------------------------------------------------------------------------

def failure_keys(res: Result) -> list[str]:
    return sorted({f"{cat} {where}" for cat, where, _ in res.failures})


def report(res: Result, listing=False) -> str:
    c = res.counts()
    lines = [f"provenance: {c['numbers']} numbers, {c['pass']} pass, {c['fail']} fail",
             "failures by category: " + (", ".join(f"{k} {v}" for k, v in sorted(c["failures_by_category"].items()))
                                         or "none"),
             "uncertainty (numbers): " + ", ".join(f"{k} {v}" for k, v in sorted(c["uncertainty_by_status"].items()))]
    if listing:
        lines += [f"  {cat:11s} {where}: {msg}" for cat, where, msg in sorted(res.failures)]
    return "\n".join(lines)


def run(argv) -> tuple[int, str]:
    """(exit code, text) for the CLI in scripts/check_provenance.py (the package itself never prints)."""
    res = check()
    if "--json" in argv:
        text = json.dumps({"counts": res.counts(), "failures": res.failures}, indent=1)
    else:
        text = report(res, listing="--list" in argv or "--strict" in argv)
    return (1 if ("--strict" in argv and res.failures) else 0), text
