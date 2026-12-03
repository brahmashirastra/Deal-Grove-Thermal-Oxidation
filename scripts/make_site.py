"""Write site/panels.json, the settings of the live slider page (site/, published on GitHub Pages).

The page in site/ is the same in both process repos; only PAGE and GROUPS below differ. Each panel calls one
function of the package's ``interactive`` module with the control values as keyword arguments, so the page and
the notebooks in examples/notebooks/ draw the same figures. Run after building the wheel into site/wheels/:

    pip wheel . --no-deps -w site/wheels && python scripts/make_site.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SITE = ROOT / "site"
sys.path.insert(0, str(ROOT / "src"))

from oxidation_kinetics.parameter_sets import REGISTRY  # noqa: E402

THIN = list(REGISTRY["oxidation.thin"])
DG = sorted(set(REGISTRY["oxidation.dg.dry"]) | set(REGISTRY["oxidation.dg.wet"]))

OX_REPO = "https://github.com/brahmashirastra/deal-grove-thermal-oxidation"
IM_REPO = "https://github.com/brahmashirastra/ion-implantation-ted-simulator"
IM_DEMO = "https://brahmashirastra.github.io/ion-implantation-ted-simulator/"


def slider(name, label, value, lo, hi, step, unit="", kind="slider", digits=None):
    c = {"name": name, "label": label, "kind": kind, "value": value, "min": lo, "max": hi, "step": step, "unit": unit}
    if digits is not None:
        c["digits"] = digits
    return c


def select(name, label, value, options):
    return {"name": name, "label": label, "kind": "select", "value": value, "options": list(options)}


PAGE = {
    "kicker": "Thermal oxidation of silicon",
    "title": "Deal-Grove oxidation, live",
    "lede": ("Move a slider and the oxidation package redraws the figure right here in your browser. Nothing to "
             "install: the page runs the same Python code as the repository, with the same parameter sets and "
             "the same refusals when you ask for something outside what the sources cover."),
    "module": "oxidation_kinetics.interactive",
    "packages": ["numpy", "scipy", "matplotlib", "pyyaml", "jsonschema"],
    "links": [
        {"label": "Code on GitHub", "href": OX_REPO},
        {"label": "Ion implantation and TED, live", "href": IM_DEMO},
        {"label": "Ion implantation code", "href": IM_REPO},
    ],
    "footer": [
        "The page loads Python with Pyodide. The first visit downloads about 30 MB; later visits come from the cache.",
        "The same sliders are in examples/notebooks/explore_oxidation.ipynb, and every constant is traced in "
        "PROVENANCE.md.",
    ],
}

GROUPS = [
    {"title": "Growth", "text": "", "panels": [
        {"id": "growth", "fn": "growth_curve", "title": "Oxide thickness over time",
         "caption": ("Oxide thickness against time at one temperature, with plain Deal-Grove drawn for reference. "
                     "The thin-oxide term only applies in dry oxygen."),
         "controls": [
             slider("temp_c", "Temperature", 900, 700, 1200, 10, "°C"),
             select("ambient", "Ambient", "dry", ["dry", "wet"]),
             slider("minutes", "Time", 120, 5, 600, 5, "min"),
             select("thin_set", "Thin-oxide set", "massoud_1985", THIN),
             select("dg_set", "Deal-Grove set", "icf", DG),
             select("orientation", "Orientation", "100", ["100", "110", "111"]),
             slider("initial_oxide_nm", "Starting oxide", 0, 0, 5, 0.1, "nm"),
         ]},
        {"id": "compare", "fn": "compare_sets", "title": "Every parameter set side by side",
         "caption": ("Every parameter set for one ambient on the same axes. Sets that refuse your conditions are "
                     "listed under the plot instead of drawn."),
         "controls": [
             slider("temp_c", "Temperature", 1000, 700, 1200, 10, "°C"),
             select("ambient", "Ambient", "dry", ["dry", "wet"]),
             slider("minutes", "Time", 60, 5, 300, 5, "min"),
             select("orientation", "Orientation", "100", ["100", "110", "111"]),
         ]},
        {"id": "thin", "fn": "thin_regime", "title": "The first few nanometres",
         "caption": ("Dry oxide grows faster at the start than Deal-Grove predicts. Here is growth with and without "
                     "the Massoud term, and the two rate terms against thickness."),
         "controls": [
             slider("temp_c", "Temperature", 900, 800, 1000, 10, "°C"),
             slider("minutes", "Time", 120, 5, 600, 5, "min"),
             select("thin_set", "Thin-oxide set", "massoud_1985", [s for s in THIN if s != "none"]),
             slider("initial_oxide_nm", "Starting oxide", 0, 0, 3, 0.1, "nm"),
         ]},
    ]},
    {"title": "Recipes and process control", "text": "", "panels": [
        {"id": "recipe", "fn": "recipe_profile", "title": "A furnace recipe, step by step",
         "caption": ("The example recipe in examples/example_wet_1000C.yaml with its wet soak changed. Each step "
                     "is shaded by its ambient."),
         "controls": [
             slider("soak_temp_c", "Soak temperature", 1000, 800, 1200, 10, "°C"),
             slider("soak_min", "Soak time", 150, 10, 600, 10, "min"),
             select("thin_set", "Thin-oxide set", "icf_massoud", THIN),
         ]},
        {"id": "cpk", "fn": "cpk_vs_sigma", "title": "Process capability",
         "caption": ("Monte Carlo thickness spreads for the whole recipe and for the soak alone, with a noisy "
                     "furnace. The spreads and spec limits are assumptions, written down in DECISIONS.md."),
         "controls": [
             slider("sigma_temp_c", "Temperature spread (σ)", 1.5, 0.1, 3.0, 0.1, "°C"),
             slider("sigma_pressure_pct", "Pressure spread (σ)", 1.0, 0.0, 2.0, 0.1, "%"),
             slider("n", "Monte Carlo runs", 5000, 1000, 20000, 1000, kind="int"),
             slider("seed", "Random seed", 1, 1, 50, 1, kind="int"),
         ]},
    ]},
]


def config(wheel: str) -> dict:
    return {**PAGE, "wheel": wheel, "groups": GROUPS}


def main() -> None:
    wheels = sorted((SITE / "wheels").glob("*.whl"))
    if len(wheels) != 1:
        sys.exit(f"expected one wheel in site/wheels/, found {len(wheels)}; run: pip wheel . --no-deps -w site/wheels")
    out = SITE / "panels.json"
    text = json.dumps(config(f"wheels/{wheels[0].name}"), ensure_ascii=False, indent=1)
    out.write_text(text + "\n", encoding="utf-8")
    print(f"wrote {out.relative_to(ROOT)} ({sum(len(g['panels']) for g in GROUPS)} panels, wheel {wheels[0].name})")


if __name__ == "__main__":
    main()
