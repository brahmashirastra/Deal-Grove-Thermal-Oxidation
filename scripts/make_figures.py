"""Make every figure in docs/figures/ and print the text report that CI diffs (gate V5).

    python scripts/make_figures.py                 # writes docs/figures/figNN_*.png, prints the report
    python scripts/make_figures.py --outdir /tmp/f # anywhere else (CI)
    python scripts/make_figures.py --only fig05    # one figure

Every plotted number is computed here by the package's public functions with a named parameter set, or read from a
sourced data file in the repository (tests/data/massoud1987_fig5_eyeread.yaml, the AM82 Table I rows in the package
data). Nothing is typed in from a paper. A combination the package refuses is not plotted. The Monte Carlo figures
use fixed seeds and the report rounds every number to 6 significant digits, so the report is stable (V5).
The style below is shared with the implant repository (same STYLE, PALETTE, DATA_MARKER).
"""
from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))           # run from a checkout without installing

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from scipy.stats import norm  # noqa: E402

from oxidation_kinetics import examples, load_recipe, recipe_segments, run_recipe, validate_recipe  # noqa: E402
from oxidation_kinetics import oed as oedm  # noqa: E402
from oxidation_kinetics.capability import VariationModel, capability, monte_carlo, recipe_monte_carlo  # noqa: E402
from oxidation_kinetics.constants import C_TO_K  # noqa: E402
from oxidation_kinetics.kinetics import (  # noqa: E402
    A_TO_UM,
    SI_CONSUMED_FRACTION,
    WET_TABLE_VALID_MIN_C,
    dg_thickness_analytic,
    rate_constants,
    silicon_consumed_um,
)
from oxidation_kinetics.recipe import Segment, simulate_recipe  # noqa: E402
from oxidation_kinetics.sensitivity import sensitivity_tornado  # noqa: E402
from oxidation_kinetics.thin import simulate_isothermal, time_form_thickness  # noqa: E402

# ---------------------------------------------------------------------------------------------------------------
# Shared style (identical in both process repositories)
# ---------------------------------------------------------------------------------------------------------------
STYLE = {
    "figure.figsize": (7.0, 4.3), "figure.dpi": 110, "savefig.dpi": 160, "savefig.bbox": "tight",
    "font.family": "DejaVu Sans", "font.size": 10, "axes.titlesize": 11, "axes.titleweight": "semibold",
    "axes.titlelocation": "left", "axes.labelsize": 10, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": "#d9d9d9", "grid.linewidth": 0.6, "grid.alpha": 1.0,
    "legend.frameon": False, "legend.fontsize": 9, "lines.linewidth": 1.8, "lines.markersize": 5,
    "xtick.labelsize": 9, "ytick.labelsize": 9,
}
PALETTE = ["#1f5fa8", "#d1495b", "#2a9d8f", "#e9a03b", "#6c4f9e", "#5c5c5c"]   # blue, red, teal, amber, purple, grey
DATA_MARKER = dict(marker="o", linestyle="none", markerfacecolor="white", markeredgewidth=1.3)  # measured / printed
BLUE, RED, TEAL, AMBER, PURPLE, GREY = PALETTE
FOOT = dict(fontsize=7, color=GREY)
WIDE = (10.0, 4.0)                     # two-panel figures

# One colour per named parameter set, the same in every figure and demo.
SET_COLOR = {"icf": BLUE, "pdg2000": RED, "pdg2000_h2o": RED, "pdg2000_wet_o2": AMBER,
             "massoud_1985": TEAL, "massoud_1985_fit": PURPLE, "icf_massoud": BLUE, "none": GREY,
             "time_1987": AMBER}
# Ambient tints for recipe plots (also used by scripts/make_demos.py).
AMBIENT_TINT = {"inert": "#ececec", "dry": "#fbe7c6", "wet": "#d6e4f2"}
AMBIENT_LABEL = {"inert": "inert (N$_2$)", "dry": "dry O$_2$", "wet": "wet (H$_2$O)"}
EXTRAP = dict(color=GREY, alpha=0.10, lw=0)            # wet below the valid range of the icf wet table (C-04)
EXTRAP_LABEL = f"wet table extrapolated below {WET_TABLE_VALID_MIN_C:g} °C"

EXAMPLE = examples.path("example_wet_1000C.yaml")
FIG5 = ROOT / "tests" / "data" / "massoud1987_fig5_eyeread.yaml"


def apply_style():
    logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)   # DejaVu has no semibold; 700 is used
    matplotlib.rcdefaults()
    matplotlib.rcParams.update(STYLE)


def footnote(fig, text):
    fig.text(0.01, 0.005, text, ha="left", va="bottom", **FOOT)


def finish(fig, outdir, name, note, bottom=0.045, legend=None):
    """Lay out with room for the footnote (and a figure legend above it), add it, save, close."""
    fig.tight_layout(rect=(0, bottom, 1, 1))
    if legend is not None:
        fig.legend(handles=legend, loc="lower center", ncol=4, bbox_to_anchor=(0.5, 0.035), fontsize=8.5)
    footnote(fig, note)
    fig.savefig(Path(outdir) / name)
    plt.close(fig)


def g6(v):
    """6 significant digits, the precision of the V5 report."""
    if isinstance(v, (list, tuple)) or np.ndim(v) > 0:
        return "[" + ", ".join(g6(x) for x in v) + "]"
    if isinstance(v, (bool, str)):
        return str(v)
    return f"{float(v):.6g}"


def example_recipe():
    raw = load_recipe(EXAMPLE)
    return raw, validate_recipe(raw), recipe_segments(raw)


def shade_wet_extrapolation(ax, x_from, x_to, label=True):
    ax.axvspan(x_from, x_to, **EXTRAP, label=EXTRAP_LABEL if label else None)


# ---------------------------------------------------------------------------------------------------------------
# Deal-Grove kinetics and parameter sets
# ---------------------------------------------------------------------------------------------------------------

def fig01(outdir):
    title = "Rate constants against temperature for every named Deal-Grove set"
    tc = np.linspace(800.0, 1200.0, 241)
    tm = np.linspace(800.0, 1000.0, 121)                 # Massoud sets: 800-1000 C only (refused outside)
    inv = lambda t: 1000.0 / (t + C_TO_K)
    curves = [("dry", "icf", "-"), ("dry", "pdg2000", "--"), ("wet", "icf", "-"), ("wet", "pdg2000_h2o", "--"),
              ("wet", "pdg2000_wet_o2", "--")]
    nums = {}
    fig, axes = plt.subplots(1, 2, figsize=WIDE, sharex=True)
    for k, (ax, what) in enumerate(zip(axes, ("B", "B/A"))):
        for env, s, ls in curves:
            v = rate_constants(tc, env, dg_set=s)[k]
            ax.semilogy(inv(tc), v, color=SET_COLOR[s], ls=ls, label=f"{s} ({env})")
            nums[f"{what} {env} {s} at 1000 C"] = rate_constants(1000.0, env, dg_set=s)[k]
        for s, ls in (("massoud_1985", "-"), ("massoud_1985_fit", "--")):
            v = rate_constants(tm, "dry", dg_set=s)[k]
            ax.semilogy(inv(tm), v, color=SET_COLOR[s], ls=ls, label=f"{s} (dry)")
            nums[f"{what} dry {s} at 1000 C"] = rate_constants(1000.0, "dry", dg_set=s)[k]
        shade_wet_extrapolation(ax, inv(WET_TABLE_VALID_MIN_C), inv(800.0), label=(k == 0))
        ax.set_xlabel("1000 / T (1/K)")
        sec = ax.secondary_xaxis("top", functions=(lambda x: 1000.0 / x - C_TO_K, lambda t: 1000.0 / (t + C_TO_K)))
        sec.set_xticks([800, 900, 1000, 1100, 1200])
        sec.set_xlabel("Temperature (°C)", fontsize=9)
    axes[0].set_ylabel("Parabolic constant B (µm²/min)")
    axes[1].set_ylabel("Linear constant B/A (µm/min)")
    axes[0].set_title("Parabolic constant B", loc="left")
    axes[1].set_title("Linear constant B/A, (100)", loc="left")
    for ax, k in zip(axes, (0, 1)):
        for env, T in (("wet", 1150.0), ("dry", 1150.0)):
            ax.annotate(env, (inv(T), rate_constants(T, env)[k]), xytext=(0, 7), textcoords="offset points",
                        fontsize=9, fontweight="semibold", color=GREY)
    handles, _ = axes[0].get_legend_handles_labels()
    fig.suptitle(title, x=0.01, ha="left", fontsize=11, fontweight="semibold")
    finish(fig, outdir, "fig01_arrhenius_rate_constants.png",
           "Sets: icf = ICF Table 6-1; pdg2000* = PDG Table 6.2 (web draft); massoud_1985 = Massoud 1985 Table III "
           "nodes; massoud_1985_fit = its Arrhenius fits (800-1000 °C only). (100), 1 atm.", bottom=0.16,
           legend=handles)
    return "fig01_arrhenius_rate_constants.png", title, nums


def fig02(outdir):
    title = "Closed-form Deal-Grove against the ODE integrator at 1000 °C"
    temp = 1000.0
    nums = {}
    fig, (axl, axr) = plt.subplots(1, 2, figsize=WIDE)
    t_line = np.linspace(0.0, 240.0, 300)
    err = 0.0
    for env, c in (("wet", RED), ("dry", BLUE)):
        B, _, A = rate_constants(temp, env)
        axl.plot(t_line, dg_thickness_analytic(t_line, B, A), color=c, label=f"{env}, closed form")
        t_ode, x_ode = simulate_isothermal(240.0, temp, env, thin_set="none", n_pts=13)
        axl.plot(t_ode, x_ode, "+", color=c, ms=8, mew=1.4, label=f"{env}, RK45 (solve_ivp)")
        err = max(err, float(np.max(np.abs(x_ode - dg_thickness_analytic(t_ode, B, A)))))
        nums[f"x(240 min) {env} um"] = dg_thickness_analytic(240.0, B, A)
    nums["max |ODE - closed form| below 1e-6 um"] = err < 1e-6
    axl.set_xlabel("Oxidation time (min)")
    axl.set_ylabel("Oxide thickness (µm)")
    axl.set_title("ODE matches the closed form", loc="left")
    axl.legend(loc="upper left")

    B, BA, A = rate_constants(temp, "dry")
    t_char = A ** 2 / (4.0 * B)
    t_log = np.logspace(0.0, 4.0, 300)
    axr.loglog(t_log, dg_thickness_analytic(t_log, B, A), color=BLUE, label="dry, closed form")
    axr.loglog(t_log, BA * t_log, "--", color=GREY, lw=1.2, label="x = (B/A) t, slope 1")
    axr.loglog(t_log, np.sqrt(B * t_log), ":", color=GREY, lw=1.4, label="x = √(B t), slope 1/2")
    axr.axvline(t_char, color=GREY, lw=0.8, ls="-.")
    axr.text(t_char * 1.15, 1e-3, f"A²/4B = {t_char:.0f} min", fontsize=8, color=GREY)
    axr.set_ylim(6e-4, 3.0)
    axr.set_xlabel("Oxidation time (min)")
    axr.set_ylabel("Oxide thickness (µm)")
    axr.set_title("Linear and parabolic regimes, dry", loc="left")
    axr.legend(loc="upper left")
    nums["dry A um"], nums["dry A^2/4B min"] = A, t_char
    fig.suptitle(title, x=0.01, ha="left", fontsize=11, fontweight="semibold")
    finish(fig, outdir, "fig02_kinetics_and_validation.png",
           "Model: icf (ICF Table 6-1), thin set none, (100), 1 atm, bare start. RK45 rtol 1e-8.")
    return "fig02_kinetics_and_validation.png", title, nums


def fig03(outdir):
    title = "Oxide after 60 min: PDG sets against the default icf set"
    tc = np.linspace(800.0, 1200.0, 161)
    t = 60.0
    nums = {}
    fig, (axl, axr) = plt.subplots(1, 2, figsize=WIDE)
    ref = {}
    for env, s, ls in (("dry", "icf", "-"), ("dry", "pdg2000", "--"), ("wet", "icf", "-"),
                       ("wet", "pdg2000_h2o", "--"), ("wet", "pdg2000_wet_o2", "--")):
        B, _, A = rate_constants(tc, env, dg_set=s)
        x = dg_thickness_analytic(t, B, A)
        axl.semilogy(tc, x, color=SET_COLOR[s], ls=ls, label=f"{s} ({env})")
        if s == "icf":
            ref[env] = x
        else:
            d = 100.0 * (x / ref[env] - 1.0)
            axr.plot(tc, d, color=SET_COLOR[s], ls=ls, label=f"{s} vs icf ({env})")
            for T in (800.0, 1000.0, 1200.0):
                i = int(np.argmin(np.abs(tc - T)))
                nums[f"{s} {env} delta % at {T:g} C"] = d[i]
    for ax in (axl, axr):
        shade_wet_extrapolation(ax, 800.0, WET_TABLE_VALID_MIN_C, label=(ax is axr))
        ax.set_xlim(800.0, 1200.0)
        ax.set_xlabel("Temperature (°C)")
    axr.axhline(0.0, color=GREY, lw=0.8)
    axl.set_ylabel("Oxide thickness after 60 min (µm)")
    axr.set_ylabel("Difference from icf (%)")
    axl.set_title("Thickness", loc="left")
    axr.set_title("Difference from icf", loc="left")
    axl.legend(loc="lower right", fontsize=8)
    axr.legend(loc="lower right", fontsize=8)
    fig.suptitle(title, x=0.01, ha="left", fontsize=11, fontweight="semibold")
    finish(fig, outdir, "fig03_parameter_set_deltas.png",
           "Sets: icf = ICF Table 6-1; pdg2000, pdg2000_h2o, pdg2000_wet_o2 = PDG Table 6.2 (web draft). "
           "Closed-form Deal-Grove, (100), 1 atm, bare start, no thin term.")
    return "fig03_parameter_set_deltas.png", title, nums


def fig04(outdir):
    title = "Orientation and substrate consumption"
    nums = {}
    fig, (axl, axr) = plt.subplots(1, 2, figsize=WIDE)
    t = np.linspace(0.0, 300.0, 300)
    for orient, c in (("111", BLUE), ("110", PURPLE), ("100", RED)):
        B, BA, A = rate_constants(1000.0, "dry", orientation=orient)
        axl.plot(t, dg_thickness_analytic(t, B, A) / A_TO_UM, color=c, label=f"({orient})")
        nums[f"x(300 min) ({orient}) A"] = dg_thickness_analytic(300.0, B, A) / A_TO_UM
    nums["(B/A)111 / (B/A)100"] = rate_constants(1000.0, "dry", "111")[1] / rate_constants(1000.0, "dry", "100")[1]
    axl.set_xlabel("Oxidation time (min)")
    axl.set_ylabel("Oxide thickness (Å)")
    axl.set_title("Dry 1000 °C: only B/A depends on orientation", loc="left")
    axl.legend(loc="upper left", title="orientation", title_fontsize=9)

    x_ox = np.linspace(0.0, 1.0, 200)
    eaten, above = silicon_consumed_um(x_ox)
    axr.fill_between(x_ox * 1e3, 0.0, above * 1e3, color=AMBIENT_TINT["wet"], label="oxide above original surface")
    axr.fill_between(x_ox * 1e3, 0.0, -eaten * 1e3, color="#d9d9d9", label="silicon consumed")
    axr.plot(x_ox * 1e3, above * 1e3, color=BLUE)
    axr.plot(x_ox * 1e3, -eaten * 1e3, color=GREY)
    axr.axhline(0.0, color="black", lw=1.0)
    axr.text(30, 15, "original silicon surface", fontsize=8)
    axr.set_xlabel("Oxide grown (nm)")
    axr.set_ylabel("Position from original surface (nm)")
    axr.set_title(f"{SI_CONSUMED_FRACTION:.0%} of the film lies below the old surface", loc="left")
    axr.legend(loc="lower left")
    nums["silicon consumed fraction"] = SI_CONSUMED_FRACTION
    fig.suptitle(title, x=0.01, ha="left", fontsize=11, fontweight="semibold")
    finish(fig, outdir, "fig04_orientation_and_consumption.png",
           "Model: icf (ICF Table 6-1, eq 6.20 orientation chain), 1 atm. Consumption: ICF ch. 6 volume ratio "
           "(0.44 below, 0.56 above).")
    return "fig04_orientation_and_consumption.png", title, nums


# ---------------------------------------------------------------------------------------------------------------
# Thin regime
# ---------------------------------------------------------------------------------------------------------------

THIN_CURVES = [("none", "--", "none (Deal-Grove, icf)"), ("icf_massoud", "-", "icf_massoud"),
               ("massoud_1985", "-", "massoud_1985 (default)"), ("massoud_1985_fit", "-", "massoud_1985_fit"),
               ("time_1987", "--", "time_1987 form (massoud_1985)")]


def thin_curve(name, t, temp, x0_um):
    """Dry (100) thickness (um) on the time grid t for one THIN_CURVES entry."""
    if name == "time_1987":
        return time_form_thickness(t, temp, thin_set="massoud_1985", x_native_um=x0_um)
    _, x = simulate_isothermal(float(t[-1]), temp, "dry", x_init_um=x0_um, thin_set=name, n_pts=t.size)
    return x


def fig05(outdir):
    title = "Thin dry oxide at 800-1000 °C: the thin-regime sets against Massoud 1987 Fig. 5"
    data = yaml.safe_load(FIG5.read_text(encoding="utf-8"))
    x0 = data["x0_A"] * A_TO_UM
    nums = {"start thickness A": data["x0_A"]}
    fig, axes = plt.subplots(1, 3, figsize=(11.0, 4.0))
    for ax, temp in zip(axes, (800, 900, 1000)):
        pts = np.array(data["points"][temp], dtype=float)
        t = np.linspace(0.0, pts[-1, 0] * 1.04, 200)
        for name, ls, lab in THIN_CURVES:
            x = thin_curve(name, t, float(temp), x0)
            ax.plot(t, x / A_TO_UM, color=SET_COLOR[name], ls=ls, label=lab)
            t_last = pts[-1, 0]
            nums[f"{name} {temp} C at {t_last:g} min A"] = thin_curve(name, np.array([0.0, t_last]), float(temp),
                                                                     x0)[-1] / A_TO_UM
        ax.plot(pts[:, 0], pts[:, 1], color=SET_COLOR["massoud_1985"], label="Massoud 1987 Fig. 5 (eye-read)",
                **DATA_MARKER)
        dev = [(thin_curve("massoud_1985", np.array([0.0, tt]), float(temp), x0)[-1] / A_TO_UM - xx) / xx
               for tt, xx in pts]
        nums[f"massoud_1985 {temp} C worst deviation from Fig. 5 %"] = 100.0 * max(dev, key=abs)
        ax.set_title(f"{temp} °C", loc="left")
        ax.set_xlabel("Oxidation time (min)")
    axes[0].set_ylabel("Oxide thickness (Å)")
    handles, _ = axes[0].get_legend_handles_labels()
    fig.suptitle(title, x=0.01, ha="left", fontsize=11, fontweight="semibold")
    finish(fig, outdir, "fig05_thin_oxide_massoud.png",
           "Data: Massoud & Plummer 1987 Fig. 5 (eye-read, ±5 Å). Models: thin sets none, icf_massoud, massoud_1985, "
           "massoud_1985_fit (C2 form) and the 1987 time form; dry (100), 1 atm, 20 Å start.", bottom=0.16,
           legend=handles)
    return "fig05_thin_oxide_massoud.png", title, nums


# ---------------------------------------------------------------------------------------------------------------
# Recipe
# ---------------------------------------------------------------------------------------------------------------

def draw_ambient_bands(ax, segments, label_names=True):
    """Shade each recipe step by its ambient; segments are run_recipe()['segments'] dicts."""
    t0 = 0.0
    for s in segments:
        t1 = t0 + s["duration_min"]
        ax.axvspan(t0, t1, color=AMBIENT_TINT[s["ambient"]], lw=0, zorder=0)
        if label_names:
            ax.text(0.5 * (t0 + t1), 1.01, s["name"], transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                    fontsize=7.5, color=GREY, clip_on=False)
        t0 = t1


def fig06(outdir):
    title = "Example furnace recipe: temperature and oxide thickness"
    res = run_recipe(EXAMPLE)
    arr = res["arrays"]
    sets = res["provenance"]["parameter_sets"]
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.0, 5.6), sharex=True, gridspec_kw={"height_ratios": [1, 1.3]})
    for ax in (ax1, ax2):
        draw_ambient_bands(ax, res["segments"], label_names=(ax is ax1))
    ax1.plot(arr["t_min"], arr["temp_c"], color="black")
    ax1.set_ylabel("Temperature (°C)")
    ax2.plot(arr["t_min"], arr["x_um"] * 1e3, color=BLUE)
    ax2.set_ylabel("Oxide thickness (nm)")
    ax2.set_xlabel("Time (min)")
    ax2.set_xlim(0.0, float(arr["t_min"][-1]))
    ax2.annotate(f"{res['final_um'] * 1e3:.1f} nm", (arr["t_min"][-1], res["final_um"] * 1e3), xytext=(-6, -14),
                 textcoords="offset points", ha="right", fontsize=9, color=BLUE)
    ax2.legend(handles=[Patch(color=AMBIENT_TINT[a], label=AMBIENT_LABEL[a]) for a in ("inert", "dry", "wet")],
               loc="upper left")
    ax1.set_title(title, loc="left", pad=16)
    finish(fig, outdir, "fig06_furnace_recipe.png",
           f"Recipe: examples/example_wet_1000C.yaml (illustrative). Sets: dry {sets['oxidation.dg.dry']['name']}, "
           f"wet {sets['oxidation.dg.wet']['name']}, thin {sets['oxidation.thin']['name']} (cross-source, D-4). "
           "(100), 1 atm.")
    nums = {"final thickness um": res["final_um"], "silicon consumed um": res["silicon_consumed_um"],
            "boron Dt total cm2": res["thermal_budget"]["boron"]["total_cm2"]}
    for s in res["segments"]:
        nums[f"growth {s['name']} nm"] = s["growth_um"] * 1e3
    return "fig06_furnace_recipe.png", title, nums


def fig07(outdir):
    title = "Design chart: oxide thickness against time, dry and wet"
    temps = [800.0, 900.0, 1000.0, 1100.0, 1200.0]
    colors = [PURPLE, BLUE, TEAL, AMBER, RED]
    t_wet = np.logspace(0.0, 3.0, 200)
    t_dry = np.logspace(0.0, 3.0, 25)
    nums = {}
    fig, ax = plt.subplots(figsize=(7.0, 5.0))
    for c, T in zip(colors, temps):
        B, _, A = rate_constants(T, "wet")
        cold = T < WET_TABLE_VALID_MIN_C
        ax.loglog(t_wet, dg_thickness_analytic(t_wet, B, A), color=c, ls=":" if cold else "--",
                  alpha=0.6 if cold else 1.0)
        x_dry = np.array([simulate_isothermal(tt, T, "dry", thin_set="icf_massoud", n_pts=2)[1][-1] for tt in t_dry])
        ax.loglog(t_dry, x_dry, color=c)
        nums[f"wet {T:g} C at 60 min um"] = dg_thickness_analytic(60.0, B, A)
        nums[f"dry {T:g} C at 60 min um"] = simulate_isothermal(60.0, T, "dry", thin_set="icf_massoud", n_pts=2)[1][-1]
    leg1 = ax.legend(handles=[Line2D([], [], color=c, label=f"{T:.0f} °C") for c, T in zip(colors, temps)],
                     loc="upper left", title="temperature", title_fontsize=9)
    ax.add_artist(leg1)
    ax.legend(handles=[Line2D([], [], color=GREY, label="dry O$_2$, thin set icf_massoud"),
                       Line2D([], [], color=GREY, ls="--", label="wet, icf"),
                       Line2D([], [], color=GREY, ls=":", alpha=0.6, label=EXTRAP_LABEL)], loc="lower right")
    ax.set_xlim(1.0, 1.0e3)
    ax.set_ylim(1.0e-3, 5.0)
    ax.set_xlabel("Oxidation time (min)")
    ax.set_ylabel("Oxide thickness (µm)")
    ax.set_title(title, loc="left")
    finish(fig, outdir, "fig07_design_chart.png",
           "Sets: icf (ICF Table 6-1) wet; icf_massoud (ICF B, B/A + Massoud 1985 C2) dry. (100), 1 atm, bare start.")
    return "fig07_design_chart.png", title, nums


def presoak_oxide_at(segments, soak_temp_c, thin_set):
    """Oxide grown before the wet step when the step before it ramps to soak_temp_c (the example recipe's pre-soak
    segments with the ramp end set to the soak temperature, as the v1 design map did)."""
    lead = []
    for s in segments:
        if s.ambient == "wet":
            break
        lead.append(Segment(s.name, s.duration_min, s.temp_start_c,
                            soak_temp_c if s.temp_end_c != s.temp_start_c else s.temp_end_c, s.ambient))
    return simulate_recipe(lead, thin_set=thin_set)["final_um"]


def fig08(outdir):
    title = "Recipe design map: final oxide against wet-soak time and temperature"
    raw, rec, segs = example_recipe()
    thin = rec["parameter_sets"]["oxidation.thin"]
    t_soak = np.logspace(np.log10(5.0), np.log10(600.0), 160)
    T_soak = np.linspace(800.0, 1200.0, 81)
    Z = np.empty((T_soak.size, t_soak.size))
    for i, T in enumerate(T_soak):
        x0 = presoak_oxide_at(segs, float(T), thin)
        B, _, A = rate_constants(T, "wet")
        Z[i] = dg_thickness_analytic(t_soak, B, A, x_init_um=x0)
    fig, ax = plt.subplots(figsize=(7.0, 4.8))
    pm = ax.pcolormesh(t_soak, T_soak, Z, cmap="viridis", shading="auto", norm=LogNorm(vmin=Z.min(), vmax=Z.max()),
                       rasterized=True)
    levels = [0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0]
    cs = ax.contour(t_soak, T_soak, Z, colors="white", linewidths=0.8, levels=levels)
    ax.clabel(cs, fmt=lambda v: f"{v * 1e3:.0f} nm" if v < 1 else f"{v:g} µm", fontsize=7.5)
    ax.axhspan(800.0, WET_TABLE_VALID_MIN_C, facecolor="none", edgecolor="white", hatch="///", lw=0, alpha=0.6)
    ax.text(5.6, 0.5 * (800.0 + WET_TABLE_VALID_MIN_C), EXTRAP_LABEL, color="white", fontsize=8, va="center")
    ax.set_xscale("log")
    cb = fig.colorbar(pm, ax=ax, pad=0.02)
    cb.set_label("Final oxide thickness (µm)")
    wet = next(s for s in segs if s.ambient == "wet")
    T0, t0 = wet.temp_start_c, wet.duration_min
    x_nom = run_recipe(EXAMPLE)["final_um"]
    ax.plot(t0, T0, "o", ms=8, mfc="white", mec="black", mew=1.4)
    ax.annotate(f"example recipe: {t0:.0f} min at {T0:.0f} °C, {x_nom * 1e3:.0f} nm", (t0, T0), xytext=(-10, 10),
                textcoords="offset points", ha="right", fontsize=8, color="white")
    ax.grid(False)
    ax.set_xlabel("Wet soak time (min)")
    ax.set_ylabel("Soak temperature (°C)")
    ax.set_title(title, loc="left")
    finish(fig, outdir, "fig08_recipe_design_map.png",
           f"Recipe: examples/example_wet_1000C.yaml with the soak time and temperature varied. Sets: wet icf, "
           f"thin {thin} in the dry ramp. (100), 1 atm.")
    nums = {"example recipe final um": x_nom, "map min um": Z.min(), "map max um": Z.max(),
            "pre-soak oxide at 1000 C um": presoak_oxide_at(segs, 1000.0, thin)}
    return "fig08_recipe_design_map.png", title, nums


# ---------------------------------------------------------------------------------------------------------------
# Monte Carlo and capability
# ---------------------------------------------------------------------------------------------------------------

SCENARIO_A_CASES = [("baseline tool", {}, 1), ("+ pressure feed-forward", {"sigma_pressure_frac": 0.001}, 2),
                    ("+ temperature sigma 0.5 °C", {"sigma_temp_c": 0.5, "sigma_pressure_frac": 0.001}, 3)]


def fig09(outdir):
    title = "Scenario A (whole recipe): thickness distributions against a ±2 % spec"
    _, _, segs = example_recipe()
    soak = next(s for s in segs if s.ambient == "wet")
    target = run_recipe(EXAMPLE)["final_um"]
    runs = []
    for name, var, seed in SCENARIO_A_CASES:
        s = recipe_monte_carlo(20000, soak.duration_min, soak.temp_start_c, variation=VariationModel(**var),
                               segments=segs, rng=np.random.default_rng(seed))
        runs.append((name, np.asarray(s) / A_TO_UM, capability(s, target, 0.02)))
    lsl, usl = runs[0][2]["lsl"] / A_TO_UM, runs[0][2]["usl"] / A_TO_UM
    lo, hi = lsl - 0.35 * (usl - lsl), usl + 0.35 * (usl - lsl)
    bins = np.linspace(lo, hi, 70)
    nums = {"target um": target}
    fig, axes = plt.subplots(3, 1, figsize=(7.0, 5.8), sharex=True)
    for ax, (name, s, cap), c in zip(axes, runs, (RED, AMBER, TEAL)):
        ax.hist(s, bins=bins, color=c, alpha=0.35, ec="white", lw=0.3)
        xs = np.linspace(lo, hi, 400)
        mu, sd = cap["mean"] / A_TO_UM, cap["sigma"] / A_TO_UM
        ax.plot(xs, s.size * (bins[1] - bins[0]) * norm.pdf(xs, mu, sd), color=c)
        for v in (lsl, usl):
            ax.axvline(v, color="black", ls="--", lw=1.0)
        ax.text(0.99, 0.85, f"{name}\nσ = {sd:.0f} Å, Cp {cap['cp']:.2f}, Cpk {cap['cpk']:.2f}", ha="right", va="top",
                transform=ax.transAxes, fontsize=8.5)
        ax.set_ylabel("count")
        nums[f"{name} Cpk"] = cap["cpk"]
        nums[f"{name} sigma A"] = sd
    axes[-1].set_xlabel("Final oxide thickness (Å)")
    axes[0].set_title(title, loc="left")
    axes[0].legend(handles=[Line2D([], [], color="black", ls="--", label="spec limits ±2 %")], loc="upper left")
    finish(fig, outdir, "fig09_monte_carlo_cpk.png",
           "Scenario A_whole_recipe: examples/example_wet_1000C.yaml, N = 20 000, seeds 1-3. Sigmas and spec are "
           "assumptions (D-11). Wet set icf.")
    return "fig09_monte_carlo_cpk.png", title, nums


CPK_SIGMAS = np.linspace(0.1, 3.0, 20)


def cpk_scenarios(sigmas=CPK_SIGMAS, n=20000):
    """Cpk against temperature sigma for both scenarios at sigma_P 1 % and 0.1 %, fixed seeds (shared with the demo).
    A: whole recipe, +/-2 % of the recipe nominal. B: isothermal soak from native oxide, +/-2.5 % of the bare-soak
    nominal (Vol I ch02 table of the two scenarios)."""
    _, _, segs = example_recipe()
    soak = next(s for s in segs if s.ambient == "wet")
    tmin, temp = soak.duration_min, soak.temp_start_c
    nom_a = run_recipe(EXAMPLE)["final_um"]
    B, _, A = rate_constants(temp, "wet")
    nom_b = float(dg_thickness_analytic(tmin, B, A))
    out = {}
    for k, sig_p in enumerate((0.01, 0.001)):
        ca, cb = [], []
        for i, st in enumerate(sigmas):
            var = VariationModel(sigma_temp_c=float(st), sigma_pressure_frac=sig_p)
            sa = recipe_monte_carlo(n, tmin, temp, variation=var, segments=segs,
                                    rng=np.random.default_rng(2000 + 100 * k + i))
            sb = monte_carlo(n, tmin, temp, "wet", variation=var, rng=np.random.default_rng(3000 + 100 * k + i))
            ca.append(capability(sa, nom_a, 0.02)["cpk"])
            cb.append(capability(sb, nom_b, 0.025)["cpk"])
        out[("A", sig_p)], out[("B", sig_p)] = np.array(ca), np.array(cb)
    return out, nom_a, nom_b


def fig10(outdir):
    title = "Cpk against furnace temperature sigma, both Monte Carlo scenarios"
    res, nom_a, nom_b = cpk_scenarios()
    fig, ax = plt.subplots()
    for (scen, sig_p), cpk in res.items():
        c = BLUE if scen == "A" else RED
        lab = (f"A_whole_recipe (±2 % of {nom_a:.4f} µm)" if scen == "A" else
               f"B_isothermal_soak (±2.5 % of {nom_b:.4f} µm)") + f", σP {100 * sig_p:g} %"
        ax.plot(CPK_SIGMAS, cpk, color=c, ls="-" if sig_p == 0.01 else "--", label=lab)
    for y in (1.33, 1.67):
        ax.axhline(y, color=GREY, ls=":", lw=1.0)
        ax.text(3.0, y + 0.03, f"Cpk {y}", ha="right", fontsize=8, color=GREY)
    ax.set_xlabel("Furnace temperature sigma (°C)")
    ax.set_ylabel("Cpk")
    ax.set_title(title, loc="left")
    ax.legend(loc="upper right", fontsize=8)
    finish(fig, outdir, "fig10_cpk_vs_temperature_sigma.png",
           "Wet 1000 °C, 150 min, (100), set icf; N = 20 000 per point, fixed seeds. All sigmas and specs are "
           "assumptions (D-11); 1.33 and 1.67 are common industry thresholds.")
    nums = {f"Cpk {s} sigmaP {100 * p:g}%": v for (s, p), v in res.items()}
    nums["sigma_T grid C"] = CPK_SIGMAS
    return "fig10_cpk_vs_temperature_sigma.png", title, nums


def fig11(outdir):
    title = "Sensitivity of the final thickness to a +1 sigma move of each input"
    _, _, segs = example_recipe()
    soak = next(s for s in segs if s.ambient == "wet")
    _, deltas = sensitivity_tornado(soak.duration_min, soak.temp_start_c, "wet", variation=VariationModel(),
                                    segments=segs)
    items = sorted(deltas.items(), key=lambda kv: abs(kv[1]))
    labels = [k.replace("degC", "°C").replace(" A", " Å") for k, _ in items]
    vals = np.array([v for _, v in items])
    fig, ax = plt.subplots(figsize=(7.0, 3.4))
    ax.barh(labels, vals, height=0.6, color=[BLUE if v >= 0 else RED for v in vals])
    span = float(np.max(np.abs(vals)))
    for y, v in enumerate(vals):
        ax.text(v + (0.02 if v >= 0 else -0.02) * span, y, f"{v:+.1f} Å", va="center",
                ha="left" if v >= 0 else "right", fontsize=8.5)
    ax.axvline(0.0, color="black", lw=0.8)
    ax.set_xlim(min(0.0, vals.min()) - 0.25 * span, max(0.0, vals.max()) + 0.25 * span)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("Shift in final oxide thickness (Å)")
    ax.set_title(title, loc="left")
    finish(fig, outdir, "fig11_sensitivity_tornado.png",
           "Wet 1000 °C, 150 min soak, set icf; sigmas from the default VariationModel (assumptions, D-11).")
    return "fig11_sensitivity_tornado.png", title, {f"delta {k} A": v for k, v in deltas.items()}


# ---------------------------------------------------------------------------------------------------------------
# Oxidation-enhanced diffusion
# ---------------------------------------------------------------------------------------------------------------

OED_SPECIES = [("phosphorus", 1000.0, BLUE), ("boron", 1000.0, RED), ("arsenic", 1090.0, PURPLE),
               ("antimony", 1100.0, TEAL)]


def fig12(outdir):
    title = "Oxidation-enhanced and retarded diffusion under a growing dry oxide"
    nums = {}
    fig, (axl, axr) = plt.subplots(1, 2, figsize=WIDE)
    t_line = np.linspace(2.0, 60.0, 30)
    for s, ls in (("massoud_1985", "-"), ("icf_massoud", "-"), ("none", "--")):
        v = [oedm.average_supersaturation(t, 1000.0, thin_set=s) for t in t_line]
        axl.plot(t_line, v, color=SET_COLOR[s], ls=ls, label=f"thin set {s}")
        nums[f"<CI/CI*> 1000 C 60 min {s}"] = oedm.average_supersaturation(60.0, 1000.0, thin_set=s)
    pts = np.array([(t, ci) for t, _, ci in oedm.TABLE_I[("phosphorus", 1000.0)]])
    axl.plot(pts[:, 0], pts[:, 1], color="black", label="AM82 Table I (P, 1000 °C)", **DATA_MARKER)
    axl.set_xlabel("Oxidation time (min)")
    axl.set_ylabel("Mean interstitial supersaturation ⟨C$_I$⟩/C$_I^*$")
    axl.set_title("Supersaturation, dry 1000 °C", loc="left")
    axl.set_ylim(0.0, 18.0)
    axl.legend(loc="lower right", fontsize=8)

    tt = np.linspace(5.0, 60.0, 16)
    for sp, T, c in OED_SPECIES:
        thin = "massoud_1985" if T <= 1000.0 else "icf_massoud"       # massoud_1985 refuses above 1000 C
        v = [oedm.average_enhancement(sp, t, T, thin_set=thin) for t in tt]
        axr.plot(tt, v, color=c, label=f"{sp} {T:.0f} °C, {thin}")
        meas = np.array([(t, d) for t, d, _ in oedm.TABLE_I[(sp, T)]])
        axr.plot(meas[:, 0], meas[:, 1], color=c, **DATA_MARKER)
        nums[f"<D/D*> {sp} {T:g} C 60 min ({thin})"] = oedm.average_enhancement(sp, 60.0, T, thin_set=thin)
    axr.axhline(1.0, color=GREY, lw=0.9, ls="-.")
    axr.set_yscale("log")
    axr.set_ylim(0.3, 12.0)
    axr.set_xlabel("Oxidation time (min)")
    axr.set_ylabel("Mean diffusivity ratio ⟨D$_A$⟩/D$_A^*$")
    axr.set_title("Dopant response (markers: AM82 Table I)", loc="left")
    axr.legend(loc="upper right", fontsize=7.5)
    fig.suptitle(title, x=0.01, ha="left", fontsize=11, fontweight="semibold")
    finish(fig, outdir, "fig12_oxidation_enhanced_diffusion.png",
           "Data: Antoniadis & Moskowitz 1982 Table I. Model: AM82 eqs 5a, 14, 15, 17 with f_I set am82; thin sets "
           "named per curve (massoud_1985 refuses above 1000 °C, so As and Sb use icf_massoud).")
    return "fig12_oxidation_enhanced_diffusion.png", title, nums


FIGURES = [fig01, fig02, fig03, fig04, fig05, fig06, fig07, fig08, fig09, fig10, fig11, fig12]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--outdir", default=str(ROOT / "docs" / "figures"))
    ap.add_argument("--only", nargs="*", help="figure ids, e.g. fig05 fig10")
    args = ap.parse_args(argv)
    Path(args.outdir).mkdir(parents=True, exist_ok=True)
    apply_style()
    print("oxidation_kinetics figure report (V5): file, title, key numbers (6 significant digits)")
    for f in FIGURES:
        if args.only and f.__name__ not in args.only:
            continue
        name, title, nums = f(args.outdir)
        print(f"\n{name}\n  {title}")
        for k, v in nums.items():
            print(f"  {k}: {g6(v)}")


if __name__ == "__main__":
    main()
