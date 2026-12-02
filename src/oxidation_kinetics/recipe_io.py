"""Recipes as data (milestone O2; Vol I ch01 Recipes as data, ch02 Recipe engine; spec specs/O2_recipes_as_data.md).

`load_recipe(path)` reads YAML with `yaml.safe_load` only; `validate_recipe(dict)` checks the JSON Schema
(`schemas/recipe_v1.json`) and then the semantic rules of ch01 tab:suite:validation, rejecting the whole recipe on
the first failing layer; `run_recipe(recipe)` runs the furnace engine (`simulate_recipe`) and returns the result with
a provenance block that carries the recipe hash. No recipe lives in code: shipped recipes are files in `examples/`.
"""
from __future__ import annotations

import copy
import hashlib
import json
import math
import platform
import subprocess
import warnings
from importlib import resources
from pathlib import Path

import numpy as np
import scipy

from . import __version__
from .constants import MODES
from .errors import ExtrapolationWarning, RecipeSchemaError, RecipeValidationError, RefusalError
from .kinetics import BORON, silicon_consumed_um
from .parameter_sets import DEFAULTS, REGISTRY, get_set
from .recipe import Segment, simulate_recipe

SCHEMA_VERSION = "1.1"   # 1.1 adds the optional conditions.substrate (O8); 1.0 recipes stay valid
ENGINE_UNITS = {"time": "min", "temperature": "C", "thickness": "um"}
ENGINE_CONSTANTS_MODES = ("exact",)
AMBIENTS = ("inert", "dry", "wet")
DEFAULT_CONDITIONS = {"orientation": "100", "pressure_atm": 1.0, "initial_oxide_um": 0.0}

__all__ = ["SCHEMA_VERSION", "ENGINE_UNITS", "load_recipe", "validate_recipe", "recipe_hash", "recipe_segments",
           "run_recipe"]


def _schema() -> dict:
    return json.loads(resources.files("oxidation_kinetics").joinpath("schemas/recipe_v1.json").read_text("utf-8"))


def load_recipe(path) -> dict:
    """Read a recipe file with yaml.safe_load (a recipe is data and can never execute code). Not validated yet."""
    import yaml
    with open(path, encoding="utf-8") as fh:
        data = yaml.safe_load(fh)
    if not isinstance(data, dict):
        raise RecipeSchemaError(f"schema error at $: a recipe file must hold a mapping, got {type(data).__name__}")
    return data


def _schema_check(recipe: dict) -> None:
    import jsonschema
    validator = jsonschema.Draft202012Validator(_schema())
    errors = sorted(validator.iter_errors(recipe), key=lambda e: list(map(str, e.absolute_path)))
    if errors:
        lines = [f"schema error at {e.json_path}: {e.message}" for e in errors]
        raise RecipeSchemaError("; ".join(lines))


def validate_recipe(recipe: dict) -> dict:
    """Validate a recipe dict and return a normalised copy (defaults filled in).

    Layer 1, JSON Schema: unknown key, wrong type, missing required key -> RecipeSchemaError with the JSON path.
    Layer 2, semantic (ch01 tab:suite:validation): duration <= 0 or non-finite temperature -> RecipeValidationError
    naming the step; unknown ambient lists the allowed ones; unregistered set lists the registered names; unsupported
    orientation names the supported ones; P != 1 atm with a thin-regime set, units differing from the engine's, or a
    constants mode this engine does not run -> RefusalError. Wet below 900 C is not an error (see run_recipe).
    """
    _schema_check(recipe)
    r = copy.deepcopy(recipe)

    for key, unit in r["units"].items():
        if ENGINE_UNITS.get(key) != unit:
            raise RefusalError(f"units block differs from the engine's: {key}: {unit!r}; the engine uses "
                               f"{ENGINE_UNITS} and never converts silently")

    mode = r.setdefault("constants_mode", "exact")
    if mode not in ENGINE_CONSTANTS_MODES:
        raise RefusalError(f"constants_mode {mode!r} is not run by the oxidation recipe engine (supported: "
                           f"{', '.join(ENGINE_CONSTANTS_MODES)}); book_examples is for printed worked examples only "
                           f"(decision D-5) and devsim_parity belongs to the device repo")

    explicit = dict(r.get("parameter_sets") or {})
    sets = dict(DEFAULTS)
    sets.update(explicit)
    for kind, name in sets.items():
        try:
            get_set(kind, name)
        except ValueError as exc:
            raise RecipeValidationError(str(exc)) from None
    thin_name = sets["oxidation.thin"]
    thin = REGISTRY["oxidation.thin"][thin_name]
    if thin["pairs_dry"] and "oxidation.dg.dry" in explicit:
        raise RecipeValidationError(
            f"oxidation.thin: {thin_name} supplies the dry B, B/A as well as C2 (pairing rule, ch02), so "
            f"oxidation.dg.dry: {explicit['oxidation.dg.dry']} would mix sources; remove oxidation.dg.dry, or choose "
            f"oxidation.thin: icf_massoud (labelled cross-source) or none")
    if sets["oxidation.thin_form"] != "c2":
        raise RefusalError(f"oxidation.thin_form: {sets['oxidation.thin_form']} is not run by the recipe engine: the "
                           f"1987 time form needs time from the onset of oxidation at constant temperature (use the "
                           f"isothermal API, simulate_isothermal(..., thin_form='time_1987'))")
    r["parameter_sets"] = sets

    major, minor = (int(v) for v in r["recipe_version"].split("."))
    s_major, s_minor = (int(v) for v in SCHEMA_VERSION.split("."))
    if major != s_major or minor > s_minor:
        raise RefusalError(f"recipe_version {r['recipe_version']} is not readable by schema {SCHEMA_VERSION} "
                           f"(same MAJOR and MINOR <= {s_minor} required, Vol I ch01 versioning)")
    if "substrate" in (r.get("conditions") or {}) and minor < 1:
        raise RecipeValidationError(f"conditions.substrate needs recipe_version 1.1 or later, got {r['recipe_version']}")

    cond = dict(DEFAULT_CONDITIONS)
    cond.update(r.get("conditions") or {})
    r["conditions"] = cond
    supported = set(REGISTRY["oxidation.dg.dry"][sets["oxidation.dg.dry"]]["orientations"])
    for kind in ("oxidation.dg.wet", "oxidation.thin"):
        supported &= set(REGISTRY[kind][sets[kind]]["orientations"])
    if cond["orientation"] not in supported:
        raise RecipeValidationError(
            f"orientation {cond['orientation']!r} is not supported by the chosen sets "
            f"({', '.join(f'{k}: {sets[k]}' for k in ('oxidation.dg.dry', 'oxidation.dg.wet', 'oxidation.thin'))}); "
            f"supported: {', '.join(sorted(supported))}")
    if thin["atmospheric_only"] and not math.isclose(cond["pressure_atm"], 1.0):
        raise RefusalError(f"pressure_atm = {cond['pressure_atm']} with thin-regime set {sets['oxidation.thin']!r}: "
                           f"the Massoud coefficients are 1 atm measurements (register C-23); use "
                           f"oxidation.thin: none away from 1 atm")

    for step in r["steps"]:
        label = f"step {step['name']!r}"
        if not math.isfinite(step["duration"]) or step["duration"] <= 0:
            raise RecipeValidationError(f"{label}: duration must be positive")
        temps = [step[k] for k in ("temp", "temp_from", "temp_to") if k in step]
        if not all(math.isfinite(t) for t in temps):
            raise RecipeValidationError(f"{label}: temperature must be finite")
        if step["ambient"] not in AMBIENTS:
            raise RecipeValidationError(f"{label}: ambient {step['ambient']!r} not allowed; allowed: "
                                        f"{', '.join(AMBIENTS)}")
        rng = thin.get("range_c")
        if step["ambient"] == "dry" and rng and (min(temps) < rng[0] or max(temps) > rng[1]):
            raise RefusalError(f"{label}: dry step at {min(temps):g}-{max(temps):g} C is outside the "
                               f"{rng[0]:g}-{rng[1]:g} C range of oxidation.thin: {thin_name} (no extrapolation); "
                               f"choose oxidation.thin: icf_massoud or none for this recipe")
    return r


def recipe_hash(recipe: dict) -> str:
    """sha256 of the recipe as canonical JSON (sorted keys), so the hash ignores YAML layout and comments."""
    text = json.dumps(recipe, sort_keys=True, separators=(",", ":"), default=str)
    return "sha256:" + hashlib.sha256(text.encode("utf-8")).hexdigest()


def recipe_segments(recipe: dict) -> list[Segment]:
    """The steps of a validated recipe as engine Segments (linear temperature in a step)."""
    out = []
    for s in recipe["steps"]:
        t0 = float(s.get("temp", s.get("temp_from")))
        t1 = float(s.get("temp", s.get("temp_to")))
        out.append(Segment(s["name"], float(s["duration"]), t0, t1, s["ambient"]))
    return out


def _provenance_sets(sets: dict) -> dict:
    out = {k: {"name": v, "source": REGISTRY[k][v]["source"]} for k, v in sets.items()}
    thin = sets["oxidation.thin"]
    if REGISTRY["oxidation.thin"][thin]["pairs_dry"]:
        out["oxidation.dg.dry"] = {"name": thin, "source": REGISTRY["oxidation.thin"][thin]["source"],
                                   "via": "oxidation.thin pairing rule"}
    if thin in ("icf_massoud",):
        out["oxidation.thin"]["label"] = "cross-source"
    return out


def _git_hash() -> str:
    try:
        out = subprocess.run(["git", "rev-parse", "--short=12", "HEAD"], cwd=Path(__file__).resolve().parent,
                             capture_output=True, text=True, timeout=5)
        return out.stdout.strip() if out.returncode == 0 and out.stdout.strip() else "unknown"
    except (OSError, subprocess.SubprocessError):
        return "unknown"


def run_recipe(recipe, pts_per_segment: int = 150) -> dict:
    """Validate and run a recipe (a dict, or a path to a YAML file). Returns a dict with
    final_um, segments (per-step growth and boron Dt), thermal_budget, silicon_consumed_um, above_surface_um,
    arrays (t_min, x_um, temp_c), warnings and provenance (set names and sources, recipe hash, schema version,
    constants mode, code and library versions). Wet steps below 900 C emit one ExtrapolationWarning per recipe."""
    raw = load_recipe(recipe) if isinstance(recipe, (str, Path)) else recipe
    r = validate_recipe(raw)
    sets, cond = r["parameter_sets"], r["conditions"]

    warns = []
    wet_min = REGISTRY["oxidation.dg.wet"][sets["oxidation.dg.wet"]].get("valid_min_c")
    cold = [s["name"] for s in r["steps"] if s["ambient"] == "wet"
            and wet_min is not None and min(s.get("temp", s.get("temp_from")), s.get("temp", s.get("temp_to"))) < wet_min]
    if cold:
        msg = (f"wet step(s) {', '.join(repr(n) for n in cold)} go below {wet_min:g} C, where the "
               f"{sets['oxidation.dg.wet']!r} wet table is an extrapolation (register C-04)")
        warns.append(msg)
        warnings.warn(msg, ExtrapolationWarning, stacklevel=2)

    segs = recipe_segments(r)
    res = simulate_recipe(segs, orientation=cond["orientation"], pressure_atm=cond["pressure_atm"],
                          x_init_um=cond["initial_oxide_um"], thin_set=sets["oxidation.thin"],
                          dg_dry=sets["oxidation.dg.dry"], dg_wet=sets["oxidation.dg.wet"],
                          pts_per_segment=pts_per_segment)
    grown = res["final_um"] - cond["initial_oxide_um"]
    consumed, above = (float(v) for v in silicon_consumed_um(grown))
    mode = r["constants_mode"]
    steps = [{"name": s.name, "ambient": s.ambient, "duration_min": s.duration_min, "temp_start_c": s.temp_start_c,
              "temp_end_c": s.temp_end_c, "growth_um": float(g), "boron_dt_cm2": float(d)}
             for s, g, d in zip(segs, res["seg_growth_um"], res["seg_dt_cm2"])]
    return {
        "final_um": float(res["final_um"]),
        "segments": steps,
        "thermal_budget": {"boron": {"set": sets["diffusivity.boron"], "D0_cm2_s": BORON["D0_cm2_s"],
                                     "Ea_eV": BORON["Ea_eV"], "total_cm2": res["dt_total_cm2"],
                                     "per_step_cm2": [float(d) for d in res["seg_dt_cm2"]]}},
        "silicon_consumed_um": consumed,
        "above_surface_um": above,
        "arrays": {"t_min": res["t"], "x_um": res["x"], "temp_c": res["temp_c"]},
        "warnings": warns,
        "provenance": {
            "recipe_name": r["name"],
            "recipe_hash": recipe_hash(raw),
            "recipe_version": r["recipe_version"],
            "schema_version": SCHEMA_VERSION,
            "units": dict(ENGINE_UNITS),
            "constants_mode": mode,
            "k_B_eV_K": MODES[mode]["k_B"],
            "C_to_K": MODES[mode]["C_TO_K"],
            "parameter_sets": _provenance_sets(sets),
            "conditions": dict(cond),
            "code_version": __version__,
            "git_hash": _git_hash(),
            "libraries": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__},
        },
    }
