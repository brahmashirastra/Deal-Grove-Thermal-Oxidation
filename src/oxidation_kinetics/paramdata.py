"""Load the parameter-set data files (O3, O4). Parameter values live in `data/*.yaml`, not in code."""
from __future__ import annotations

import re
from functools import lru_cache
from importlib import resources

import yaml

_FLOAT = re.compile(r"^[+-]?(\d+\.?\d*|\.\d+)[eE][+-]?\d+$")


def _numbers(obj):
    """YAML 1.1 (PyYAML) reads 1.04e5 as a string (it wants 1.04e+5); the data files keep the printed form, so
    exponent-form strings are converted to float here."""
    if isinstance(obj, dict):
        return {k: _numbers(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_numbers(v) for v in obj]
    if isinstance(obj, str) and _FLOAT.match(obj):
        return float(obj)
    return obj


@lru_cache(maxsize=None)
def load(name: str) -> dict:
    """Parsed `data/<name>.yaml` (safe_load). Callers must not mutate the result."""
    text = resources.files("oxidation_kinetics").joinpath(f"data/{name}.yaml").read_text("utf-8")
    return _numbers(yaml.safe_load(text))


def dg_set(ambient: str, name: str) -> dict:
    """One Deal-Grove set in um^2/min and um/min (per-hour sources converted)."""
    sets = load("oxidation_dg")[ambient]
    if name not in sets:
        raise ValueError(f"Deal-Grove set {name!r} is not registered for {ambient}; registered: {', '.join(sorted(sets))}")
    s = dict(sets[name])
    if s["time_unit"] == "h":
        s["B0"], s["BA0"] = s["B0"] / 60.0, s["BA0"] / 60.0
    elif s["time_unit"] != "min":
        raise ValueError(f"unknown time unit {s['time_unit']!r} in set {name!r}")
    s["time_unit"] = "min"
    return s
