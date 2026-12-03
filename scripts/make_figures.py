"""Make every figure in docs/figures/ and print the text report that CI diffs (gate V5).

    python scripts/make_figures.py                 # writes docs/figures/figNN_*.pdf and .png, prints the report
    python scripts/make_figures.py --outdir /tmp/f # anywhere else (CI)
    python scripts/make_figures.py --only fig05    # one figure

Every plotted number is computed here by the package's public functions with a named parameter set, or read from a
sourced data file in the repository (tests/data/massoud1987_fig5_eyeread.yaml, the AM82 Table I rows in the package
data). Nothing is typed in from a paper. A combination the package refuses is not plotted. The Monte Carlo figures
use fixed seeds and the report rounds every number to 6 significant digits, so the report is stable (V5).

The figures follow journal conventions with the style in src/oxidation_kinetics/paperstyle.py, which the implant
repository shares: Computer Modern text (LaTeX when it is installed, matplotlib's own Computer Modern otherwise),
inward ticks on a full box, no titles and no footnotes inside a figure. Each figure's short caption and its source
line are printed in the report; README.md carries the full caption under the figure. The report is the same with
and without LaTeX.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))           # run from a checkout without installing

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import yaml  # noqa: E402
from matplotlib import patheffects  # noqa: E402
from matplotlib.colors import BoundaryNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from scipy.stats import norm  # noqa: E402

from oxidation_kinetics import examples, load_recipe, recipe_segments, run_recipe, validate_recipe  # noqa: E402
from oxidation_kinetics import oed as oedm  # noqa: E402
from oxidation_kinetics import paperstyle as ps  # noqa: E402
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
# Style: src/oxidation_kinetics/paperstyle.py (identical in both process repositories) plus the names used here
# ---------------------------------------------------------------------------------------------------------------
BLUE, MAGENTA, GREEN, VIOLET, SKY, GREY = ps.PALETTE
SOLID, DASHED, DASHDOT, DOTTED = ps.DASHES[:4]
PANEL_H = 2.6                          # height of a two-panel (DOUBLE wide) figure, inches

# Units and symbols written so they render with and without LaTeX.
DEGC = r"$^\circ$C"
UM = r"$\mu$m"
ANG = r"$\mathrm{\AA}$"

# One colour per named parameter set, the same in every figure and demo.
SET_COLOR = {"icf": BLUE, "pdg2000": MAGENTA, "pdg2000_h2o": VIOLET, "pdg2000_wet_o2": SKY,
             "massoud_1985": GREEN, "massoud_1985_fit": "#7CAE00", "icf_massoud": BLUE, "none": GREY,
             "time_1987": VIOLET}
# Ambient tints for recipe plots (also used by scripts/make_demos.py).
AMBIENT_TINT = {"inert": "#e6e6e6", "dry": ps.tint(MAGENTA, 0.2), "wet": ps.tint(BLUE, 0.2)}
AMBIENT_LABEL = {"inert": "inert (N$_2$)", "dry": "dry O$_2$", "wet": "wet (H$_2$O)"}
AMBIENT_SHORT = {"inert": "N$_2$", "dry": "O$_2$", "wet": "wet"}
EXTRAP = dict(color=ps.tint(GREY, 0.25), alpha=0.5, lw=0)   # wet below the icf wet table range (C-04)
EXTRAP_LABEL = f"wet table extrapolated ($T < {WET_TABLE_VALID_MIN_C:g}$" + DEGC + ")"

EXAMPLE = examples.path("example_wet_1000C.yaml")
FIG5 = ROOT / "tests" / "data" / "massoud1987_fig5_eyeread.yaml"


def apply_style():
    """The shared paper style; LaTeX text when it is installed (PAPERSTYLE_USETEX=0 forces the fallback)."""
    ps.apply()


def finish(fig, outdir, stem):
    """Save <stem>.pdf and <stem>.png and close the figure."""
    ps.save(fig, stem, outdir)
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


def frame_legend(ax_or_fig, **kw):
    """A legend in the thin black frame of the paper style."""
    return ax_or_fig.legend(**kw)


def line_points(ax):
    """Display-space points, dense along each visible line of ax (also used by scripts/check_figure_overlap.py)."""
    pts = []
    for ln in ax.get_lines():
        x, y = ln.get_xdata(orig=False), ln.get_ydata(orig=False)
        if len(x) < 2 or not ln.get_visible():
            continue
        xy = ax.transData.transform(np.column_stack([np.asarray(x, float), np.asarray(y, float)]))
        xy = xy[np.isfinite(xy).all(axis=1)]
        if len(xy) < 2:
            continue
        seg = np.hypot(*np.diff(xy, axis=0).T)
        d = np.concatenate([[0.0], np.cumsum(seg)])
        if d[-1] == 0:
            continue
        u = np.linspace(0.0, d[-1], max(int(d[-1] / 1.5), 2))
        pts.append(np.column_stack([np.interp(u, d, xy[:, 0]), np.interp(u, d, xy[:, 1])]))
    return np.vstack(pts) if pts else np.empty((0, 2))


def box_hits(bb, pts):
    if not len(pts):
        return 0
    return int(((pts[:, 0] > bb.x0) & (pts[:, 0] < bb.x1) & (pts[:, 1] > bb.y0) & (pts[:, 1] < bb.y1)).sum())


def clear_legend(ax, handles, candidates=("upper right", "upper left", "lower left", "lower right", "center right",
                                          "center left", "upper center", "lower center"), **kw):
    """A legend at the first candidate corner that no plotted line passes under (the least covered otherwise)."""
    fig = ax.figure
    fig.canvas.draw()
    pts = line_points(ax)
    rend = fig.canvas.get_renderer()
    texts = [t.get_window_extent(rend) for t in ax.texts if t.get_text()]
    best = None
    for loc in candidates:
        leg = ax.legend(handles=handles, loc=loc, **kw)
        bb = leg.get_window_extent(rend)
        n = box_hits(bb, pts) + sum(1000 for t in texts if t.overlaps(bb))
        leg.remove()
        if best is None or n < best[0]:
            best = (n, loc)
        if n == 0:
            break
    return ax.legend(handles=handles, loc=best[1], **kw)


def end_labels(ax, x, items, dx=4.0, gap=8.0, fontsize=7, leader=False):
    """Write a label at the right end (x, y) of each line, pushed apart vertically so that none touch.
    items = [(y, text, colour)]; call after the layout is final."""
    fig = ax.figure
    fig.canvas.draw()
    ys = [ax.transData.transform((x, y))[1] * 72.0 / fig.dpi for y, _, _ in items]
    placed, last = {}, -1e9
    for i in np.argsort(ys):
        placed[i] = max(ys[i], last + gap)
        last = placed[i]
    for i, (y, text, c) in enumerate(items):
        ax.annotate(text, (x, y), xytext=(dx, placed[i] - ys[i]), textcoords="offset points", ha="left",
                    va="center", fontsize=fontsize, color=c, annotation_clip=False,
                    arrowprops=dict(arrowstyle="-", color=c, lw=ps.LW_THIN, shrinkA=0, shrinkB=0)
                    if leader and abs(placed[i] - ys[i]) > 1.0 else None)


def set_and_style_legends(ax_sets, ax_style, sets, styles, fontsize=7, ncol_sets=1):
    """Two compact legends: parameter sets by colour (solid sample), ambient and shading by line style."""
    h = [Line2D([], [], color=SET_COLOR[k], ls=SOLID, lw=ps.LW, label=ps.setname(k)) for k in sets]
    kw = dict(fontsize=fontsize, handlelength=1.6, labelspacing=0.25)
    clear_legend(ax_sets, h, ncol=ncol_sets, **kw)
    clear_legend(ax_style, styles, **kw)


def style_handles(extrap=True):
    h = [Line2D([], [], color="black", ls=SOLID, lw=ps.LW, label="dry O$_2$"),
         Line2D([], [], color="black", ls=DASHED, lw=ps.LW, label="wet")]
    if extrap:
        h.append(Patch(facecolor=EXTRAP["color"], alpha=EXTRAP["alpha"], edgecolor="none", label=EXTRAP_LABEL))
    return h


# ---------------------------------------------------------------------------------------------------------------
# Deal-Grove kinetics and parameter sets
# ---------------------------------------------------------------------------------------------------------------

def fig01(outdir):
    stem = "fig01_arrhenius_rate_constants"
    caption = "Rate constants B and B/A against 1000/T for every named Deal-Grove set"
    source = ("Sets: icf = ICF Table 6-1; pdg2000* = PDG Table 6.2 (web draft); massoud_1985 = Massoud 1985 Table III "
              "nodes; massoud_1985_fit = its Arrhenius fits (800-1000 °C only). (100), 1 atm.")
    tc = np.linspace(800.0, 1200.0, 241)
    tm = np.linspace(800.0, 1000.0, 121)                 # Massoud sets: 800-1000 C only (refused outside)
    inv = lambda t: 1000.0 / (t + C_TO_K)
    curves = [("dry", "icf", SOLID), ("dry", "pdg2000", SOLID), ("wet", "icf", DASHED),
              ("wet", "pdg2000_h2o", DASHED), ("wet", "pdg2000_wet_o2", DASHED)]
    nums = {}
    fig, axes = plt.subplots(1, 2, figsize=(ps.DOUBLE, PANEL_H + 0.3))
    for k, (ax, what) in enumerate(zip(axes, ("B", "B/A"))):
        for env, s, ls in curves:
            v = rate_constants(tc, env, dg_set=s)[k]
            ax.semilogy(inv(tc), v, color=SET_COLOR[s], ls=ls, lw=ps.LW)
            nums[f"{what} {env} {s} at 1000 C"] = rate_constants(1000.0, env, dg_set=s)[k]
        for s, ls in (("massoud_1985", SOLID), ("massoud_1985_fit", SOLID)):
            v = rate_constants(tm, "dry", dg_set=s)[k]
            ax.semilogy(inv(tm), v, color=SET_COLOR[s], ls=ls, lw=ps.LW)
            nums[f"{what} dry {s} at 1000 C"] = rate_constants(1000.0, "dry", dg_set=s)[k]
        shade_wet_extrapolation(ax, inv(WET_TABLE_VALID_MIN_C), inv(800.0), label=False)
        ax.set_xlim(inv(1200.0), inv(800.0))
        ax.set_xlabel(r"Inverse temperature $1000/T$ (K$^{-1}$)")
        ax.tick_params(axis="x", which="both", top=False)
        sec = ax.secondary_xaxis("top", functions=(lambda x: 1000.0 / x - C_TO_K, lambda t: 1000.0 / (t + C_TO_K)))
        sec.set_xticks([800, 900, 1000, 1100, 1200])
        sec.minorticks_off()
        sec.set_xlabel("Temperature (" + DEGC + ")")
        for env in ("wet", "dry"):
            ax.annotate(env, (inv(1150.0), rate_constants(1150.0, env)[k]), xytext=(0, 4),
                        textcoords="offset points", ha="center", va="bottom")
        ax.set_ylim(ax.get_ylim()[0] / 8.0, ax.get_ylim()[1] * 3.0)
        ps.panel_label(ax, "ab"[k], x=0.88)
    axes[0].set_ylabel(r"Parabolic constant $B$ (" + UM + r"$^2$/min)")
    axes[1].set_ylabel(r"Linear constant $B/A$ (" + UM + "/min)")
    fig.tight_layout()
    set_and_style_legends(axes[0], axes[1], ["icf", "pdg2000", "pdg2000_h2o", "pdg2000_wet_o2", "massoud_1985",
                                             "massoud_1985_fit"], style_handles(), ncol_sets=2)
    finish(fig, outdir, stem)
    return stem, caption, source, nums


def fig02(outdir):
    stem = "fig02_kinetics_and_validation"
    caption = "Closed-form Deal-Grove against the ODE integrator at 1000 °C"
    source = "Model: icf (ICF Table 6-1), thin set none, (100), 1 atm, bare start. RK45 rtol 1e-8."
    temp = 1000.0
    nums = {}
    fig, (axl, axr) = plt.subplots(1, 2, figsize=(ps.DOUBLE, PANEL_H))
    t_line = np.linspace(0.0, 240.0, 300)
    err = 0.0
    for env, c in (("wet", MAGENTA), ("dry", BLUE)):
        B, _, A = rate_constants(temp, env)
        axl.plot(t_line, dg_thickness_analytic(t_line, B, A), color=c, label=f"{env}, closed form")
        t_ode, x_ode = simulate_isothermal(240.0, temp, env, thin_set="none", n_pts=13)
        axl.plot(t_ode, x_ode, "+", color=c, ms=5, mew=0.8, label=f"{env}, RK45")
        err = max(err, float(np.max(np.abs(x_ode - dg_thickness_analytic(t_ode, B, A)))))
        nums[f"x(240 min) {env} um"] = dg_thickness_analytic(240.0, B, A)
    nums["max |ODE - closed form| below 1e-6 um"] = err < 1e-6
    axl.set_xlim(0.0, 240.0)
    axl.set_ylim(0.0, None)
    axl.set_xlabel(r"Oxidation time $t$ (min)")
    axl.set_ylabel(r"Oxide thickness $x_\mathrm{ox}$ (" + UM + ")")
    axl.set_ylim(0.0, 1.1)
    frame_legend(axl, loc="lower right", bbox_to_anchor=(1.0, 0.16))
    ps.panel_label(axl, "a")

    B, BA, A = rate_constants(temp, "dry")
    t_char = A ** 2 / (4.0 * B)
    t_log = np.logspace(0.0, 4.0, 300)
    axr.loglog(t_log, dg_thickness_analytic(t_log, B, A), color=BLUE, label="dry, closed form")
    axr.loglog(t_log, BA * t_log, color=GREY, ls=DASHED, label=r"$x = (B/A)\,t$")
    axr.loglog(t_log, np.sqrt(B * t_log), color=GREY, ls=DOTTED, label=r"$x = \sqrt{Bt}$")
    axr.axvline(t_char, color=GREY, lw=ps.LW_THIN, ls=DASHDOT)
    axr.text(t_char * 1.2, 1.5e-3, r"$A^2/4B$", color="black")
    axr.set_xlim(1.0, 1.0e4)
    axr.set_ylim(6e-4, 3.0)
    axr.set_xlabel(r"Oxidation time $t$ (min)")
    axr.set_ylabel(r"Oxide thickness $x_\mathrm{ox}$ (" + UM + ")")
    frame_legend(axr, loc="upper left")
    ps.panel_label(axr, "b", x=0.88, y=0.12)
    nums["dry A um"], nums["dry A^2/4B min"] = A, t_char
    fig.tight_layout()
    finish(fig, outdir, stem)
    return stem, caption, source, nums


def fig03(outdir):
    stem = "fig03_parameter_set_deltas"
    caption = "Oxide after 60 min: PDG sets against the default icf set"
    source = ("Sets: icf = ICF Table 6-1; pdg2000, pdg2000_h2o, pdg2000_wet_o2 = PDG Table 6.2 (web draft). "
              "Closed-form Deal-Grove, (100), 1 atm, bare start, no thin term.")
    tc = np.linspace(800.0, 1200.0, 161)
    t = 60.0
    nums = {}
    fig, (axl, axr) = plt.subplots(1, 2, figsize=(ps.DOUBLE, PANEL_H))
    ref = {}
    for env, s, ls in (("dry", "icf", SOLID), ("dry", "pdg2000", SOLID), ("wet", "icf", DASHED),
                       ("wet", "pdg2000_h2o", DASHED), ("wet", "pdg2000_wet_o2", DASHED)):
        B, _, A = rate_constants(tc, env, dg_set=s)
        x = dg_thickness_analytic(t, B, A)
        axl.semilogy(tc, x, color=SET_COLOR[s], ls=ls, lw=ps.LW)
        if s == "icf":
            ref[env] = x
        else:
            d = 100.0 * (x / ref[env] - 1.0)
            axr.plot(tc, d, color=SET_COLOR[s], ls=ls, lw=ps.LW)
            for T in (800.0, 1000.0, 1200.0):
                i = int(np.argmin(np.abs(tc - T)))
                nums[f"{s} {env} delta % at {T:g} C"] = d[i]
    for ax in (axl, axr):
        shade_wet_extrapolation(ax, 800.0, WET_TABLE_VALID_MIN_C, label=False)
        ax.set_xlim(800.0, 1200.0)
        ax.set_xlabel("Temperature (" + DEGC + ")")
    axr.axhline(0.0, color="black", lw=ps.LW_THIN)
    axr.set_ylim(-75.0, 12.0)
    axl.set_ylim(axl.get_ylim()[0] / 3.0, axl.get_ylim()[1] * 2.0)
    axl.set_ylabel(r"Oxide thickness at 60 min (" + UM + ")")
    axr.set_ylabel(r"Difference from \texttt{icf} (\%)" if ps.usetex() else
                   r"Difference from $\mathtt{icf}$ ($\%$)")
    ps.panel_label(axl, "a")
    ps.panel_label(axr, "b")
    fig.tight_layout()
    set_and_style_legends(axl, axr, ["icf", "pdg2000", "pdg2000_h2o", "pdg2000_wet_o2"], style_handles())
    finish(fig, outdir, stem)
    return stem, caption, source, nums


def fig04(outdir):
    stem = "fig04_orientation_and_consumption"
    caption = "Orientation and substrate consumption"
    source = ("Model: icf (ICF Table 6-1, eq 6.20 orientation chain), 1 atm. Consumption: ICF ch. 6 volume ratio "
              "(0.44 below, 0.56 above).")
    nums = {}
    fig, (axl, axr) = plt.subplots(1, 2, figsize=(ps.DOUBLE, PANEL_H))
    t = np.linspace(0.0, 300.0, 300)
    for (orient, c), ls in zip((("111", BLUE), ("110", SKY), ("100", MAGENTA)), (SOLID, DASHED, DASHDOT)):
        B, BA, A = rate_constants(1000.0, "dry", orientation=orient)
        axl.plot(t, dg_thickness_analytic(t, B, A) / A_TO_UM, color=c, ls=ls, label=f"({orient})")
        nums[f"x(300 min) ({orient}) A"] = dg_thickness_analytic(300.0, B, A) / A_TO_UM
    nums["(B/A)111 / (B/A)100"] = rate_constants(1000.0, "dry", "111")[1] / rate_constants(1000.0, "dry", "100")[1]
    axl.set_xlim(0.0, 300.0)
    axl.set_ylim(0.0, None)
    axl.set_xlabel(r"Oxidation time $t$ (min)")
    axl.set_ylabel(r"Oxide thickness $x_\mathrm{ox}$ (" + ANG + ")")
    frame_legend(axl, loc="lower right")
    ps.panel_label(axl, "a")

    x_ox = np.linspace(0.0, 1.0, 200)
    eaten, above = silicon_consumed_um(x_ox)
    axr.fill_between(x_ox * 1e3, 0.0, above * 1e3, color=ps.tint(BLUE, 0.25), lw=0,
                     label="oxide above the original surface")
    axr.fill_between(x_ox * 1e3, 0.0, -eaten * 1e3, color=ps.tint(GREY, 0.25), lw=0, label="silicon consumed")
    axr.plot(x_ox * 1e3, above * 1e3, color=BLUE)
    axr.plot(x_ox * 1e3, -eaten * 1e3, color=GREY, ls=DASHED)
    axr.axhline(0.0, color="black", lw=ps.LW_THIN)
    axr.set_xlim(0.0, 1000.0)
    axr.set_ylim(-600.0, 700.0)
    axr.set_xlabel(r"Oxide grown $x_\mathrm{ox}$ (nm)")
    axr.set_ylabel("Position from original surface (nm)")
    frame_legend(axr, loc="lower left")
    ps.panel_label(axr, "b")
    nums["silicon consumed fraction"] = SI_CONSUMED_FRACTION
    fig.tight_layout()
    finish(fig, outdir, stem)
    return stem, caption, source, nums


# ---------------------------------------------------------------------------------------------------------------
# Thin regime
# ---------------------------------------------------------------------------------------------------------------

THIN_CURVES = [("none", DASHED, "none"), ("icf_massoud", DASHDOT, "icf_massoud"),
               ("massoud_1985", SOLID, "massoud_1985"), ("massoud_1985_fit", DASHED, "massoud_1985_fit"),
               ("time_1987", DOTTED, "time_1987")]


def thin_curve(name, t, temp, x0_um):
    """Dry (100) thickness (um) on the time grid t for one THIN_CURVES entry."""
    if name == "time_1987":
        return time_form_thickness(t, temp, thin_set="massoud_1985", x_native_um=x0_um)
    _, x = simulate_isothermal(float(t[-1]), temp, "dry", x_init_um=x0_um, thin_set=name, n_pts=t.size)
    return x


def fig05(outdir):
    stem = "fig05_thin_oxide_massoud"
    caption = "Thin dry oxide at 800-1000 °C: the thin-regime sets against Massoud 1987 Fig. 5"
    source = ("Data: Massoud & Plummer 1987 Fig. 5 (eye-read, ±5 Å). Models: thin sets none, icf_massoud, "
              "massoud_1985, massoud_1985_fit (C2 form) and the 1987 time form; dry (100), 1 atm, 20 Å start.")
    data = yaml.safe_load(FIG5.read_text(encoding="utf-8"))
    x0 = data["x0_A"] * A_TO_UM
    nums = {"start thickness A": data["x0_A"]}
    fig, axes = plt.subplots(1, 3, figsize=(ps.DOUBLE, PANEL_H + 0.4))
    for k, (ax, temp) in enumerate(zip(axes, (800, 900, 1000))):
        pts = np.array(data["points"][temp], dtype=float)
        t = np.linspace(0.0, pts[-1, 0] * 1.04, 200)
        for name, ls, lab in THIN_CURVES:
            x = thin_curve(name, t, float(temp), x0)
            label = (ps.setname(lab) + " form (" + ps.setname("massoud_1985") + ")" if name == "time_1987"
                     else ps.setname(lab))
            ax.plot(t, x / A_TO_UM, color=SET_COLOR[name], ls=ls, label=label)
            t_last = pts[-1, 0]
            nums[f"{name} {temp} C at {t_last:g} min A"] = thin_curve(name, np.array([0.0, t_last]), float(temp),
                                                                     x0)[-1] / A_TO_UM
        ax.plot(pts[:, 0], pts[:, 1], marker="o", color=SET_COLOR["massoud_1985"],
                label="Massoud and Plummer 1987, Fig. 5", **ps.DATA_MARKER)
        dev = [(thin_curve("massoud_1985", np.array([0.0, tt]), float(temp), x0)[-1] / A_TO_UM - xx) / xx
               for tt, xx in pts]
        nums[f"massoud_1985 {temp} C worst deviation from Fig. 5 %"] = 100.0 * max(dev, key=abs)
        ax.set_xlim(0.0, t[-1])
        ax.set_ylim(0.0, None)
        ax.text(0.95, 0.06, f"{temp} " + DEGC, transform=ax.transAxes, ha="right", va="bottom")
        ax.set_xlabel(r"Oxidation time $t$ (min)")
        ps.panel_label(ax, "abc"[k])
    axes[0].set_ylabel(r"Oxide thickness $x_\mathrm{ox}$ (" + ANG + ")")
    handles, _ = axes[0].get_legend_handles_labels()
    fig.tight_layout(rect=(0, 0.11, 1, 1))
    frame_legend(fig, handles=handles, loc="lower center", ncol=3, bbox_to_anchor=(0.5, 0.0))
    finish(fig, outdir, stem)
    return stem, caption, source, nums


# ---------------------------------------------------------------------------------------------------------------
# Recipe
# ---------------------------------------------------------------------------------------------------------------

def draw_ambient_bands(ax, segments, label_names=True, fontsize=7):
    """Shade each recipe step by its ambient; segments are run_recipe()['segments'] dicts."""
    t0 = 0.0
    for s in segments:
        t1 = t0 + s["duration_min"]
        ax.axvspan(t0, t1, color=AMBIENT_TINT[s["ambient"]], lw=0, zorder=0)
        if label_names:
            ax.text(0.5 * (t0 + t1), 1.02, ps.text(s["name"]), transform=ax.get_xaxis_transform(), ha="center",
                    va="bottom", fontsize=fontsize, clip_on=False)
        t0 = t1


def fig06(outdir):
    stem = "fig06_furnace_recipe"
    caption = "Example furnace recipe: temperature and oxide thickness"
    res = run_recipe(EXAMPLE)
    arr = res["arrays"]
    sets = res["provenance"]["parameter_sets"]
    source = (f"Recipe: examples/example_wet_1000C.yaml (illustrative). Sets: dry {sets['oxidation.dg.dry']['name']}, "
              f"wet {sets['oxidation.dg.wet']['name']}, thin {sets['oxidation.thin']['name']} (cross-source, D-4). "
              "(100), 1 atm.")
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(ps.ONEHALF, 3.0), sharex=True,
                                   gridspec_kw={"height_ratios": [1, 2]})
    for ax in (ax1, ax2):
        draw_ambient_bands(ax, res["segments"], label_names=False)
    ax1.plot(arr["t_min"], arr["temp_c"], color=MAGENTA, lw=ps.LW)
    lo, hi = float(np.min(arr["temp_c"])), float(np.max(arr["temp_c"]))
    ax1.set_ylim(lo - 0.08 * (hi - lo), hi + 0.45 * (hi - lo))
    ax1.set_ylabel("Temperature (" + DEGC + ")")
    # ambient names inside the bands, at the top of the temperature panel (adjacent steps in one ambient merge)
    bands = []
    t0 = 0.0
    for sg in res["segments"]:
        if bands and bands[-1][2] == sg["ambient"]:
            bands[-1][1] = t0 + sg["duration_min"]
        else:
            bands.append([t0, t0 + sg["duration_min"], sg["ambient"]])
        t0 += sg["duration_min"]
    for b0, b1, amb in bands:
        name = AMBIENT_LABEL[amb] if b1 - b0 > 25.0 else AMBIENT_SHORT[amb]
        ax1.text(0.5 * (b0 + b1), 0.95, name, transform=ax1.get_xaxis_transform(), ha="center", va="top", fontsize=7)
    ax2.plot(arr["t_min"], arr["x_um"] * 1e3, color=BLUE, lw=ps.LW)
    ax2.set_ylabel(r"Oxide thickness $x_\mathrm{ox}$ (nm)")
    ax2.set_xlabel(r"Time $t$ (min)")
    ax2.set_xlim(0.0, float(arr["t_min"][-1]))
    ax2.set_ylim(0.0, res["final_um"] * 1e3 * 1.18)
    ax2.annotate(f"{res['final_um'] * 1e3:.1f} nm", (0.88 * float(arr["t_min"][-1]), res["final_um"] * 1e3),
                 xytext=(0, 5), textcoords="offset points", ha="center", va="bottom", color=BLUE)
    ps.panel_label(ax1, "a", y=0.78)
    ps.panel_label(ax2, "b")
    fig.tight_layout(h_pad=0.4)
    finish(fig, outdir, stem)
    nums = {"final thickness um": res["final_um"], "silicon consumed um": res["silicon_consumed_um"],
            "boron Dt total cm2": res["thermal_budget"]["boron"]["total_cm2"]}
    for s in res["segments"]:
        nums[f"growth {s['name']} nm"] = s["growth_um"] * 1e3
    return stem, caption, source, nums


def fig07(outdir):
    stem = "fig07_design_chart"
    caption = "Design chart: oxide thickness against time, dry and wet"
    source = "Sets: icf (ICF Table 6-1) wet; icf_massoud (ICF B, B/A + Massoud 1985 C2) dry. (100), 1 atm, bare start."
    temps = [800.0, 900.0, 1000.0, 1100.0, 1200.0]
    colors = [ps.ramp_cmap()(v) for v in np.linspace(0.3, 1.0, len(temps))]
    t_wet = np.logspace(0.0, 3.0, 200)
    t_dry = np.logspace(0.0, 3.0, 25)
    nums = {}
    fig, (axd, axw) = plt.subplots(1, 2, figsize=(ps.DOUBLE, 3.0), sharey=True)
    ends = {axd: [], axw: []}
    for c, T in zip(colors, temps):
        B, _, A = rate_constants(T, "wet")
        cold = T < WET_TABLE_VALID_MIN_C
        x_wet = dg_thickness_analytic(t_wet, B, A)
        axw.loglog(t_wet, x_wet, color=c, ls=DOTTED if cold else SOLID, lw=ps.LW)
        x_dry = np.array([simulate_isothermal(tt, T, "dry", thin_set="icf_massoud", n_pts=2)[1][-1] for tt in t_dry])
        axd.loglog(t_dry, x_dry, color=c, lw=ps.LW)
        ends[axw].append((x_wet[-1], c, T))
        ends[axd].append((x_dry[-1], c, T))
        nums[f"wet {T:g} C at 60 min um"] = dg_thickness_analytic(60.0, B, A)
        nums[f"dry {T:g} C at 60 min um"] = simulate_isothermal(60.0, T, "dry", thin_set="icf_massoud", n_pts=2)[1][-1]
    for ax in (axd, axw):
        ax.set_xlim(1.0, 10.0 ** 3.9)
        ax.set_ylim(1.2e-4, 10.0)
        ax.set_xlabel(r"Oxidation time $t$ (min)")
    axd.set_ylabel(r"Oxide thickness $x_\mathrm{ox}$ (" + UM + ")")
    ps.panel_label(axd, "a")
    ps.panel_label(axw, "b")
    axd.text(0.03, 0.88, "dry O$_2$, " + ps.setname("icf_massoud"), transform=axd.transAxes, fontsize=7, va="top")
    axw.text(0.03, 0.88, "wet, " + ps.setname("icf"), transform=axw.transAxes, fontsize=7, va="top")
    axw.plot([], [], color="black", ls=DOTTED, lw=ps.LW)
    axw.text(0.97, 0.05, "dotted: " + EXTRAP_LABEL, transform=axw.transAxes, fontsize=7, ha="right", va="bottom")
    fig.tight_layout(w_pad=0.6)
    fig.canvas.draw()
    for ax, pts_ in ends.items():              # temperature written at the right end of each line
        end_labels(ax, 1000.0, [(y, f"{T:.0f} " + DEGC, c) for y, c, T in pts_])
    finish(fig, outdir, stem)
    return stem, caption, source, nums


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
    stem = "fig08_recipe_design_map"
    caption = "Recipe design map: final oxide against wet-soak time and temperature"
    raw, rec, segs = example_recipe()
    thin = rec["parameter_sets"]["oxidation.thin"]
    source = (f"Recipe: examples/example_wet_1000C.yaml with the soak time and temperature varied. Sets: wet icf, "
              f"thin {thin} in the dry ramp. (100), 1 atm.")
    t_soak = np.logspace(np.log10(5.0), np.log10(600.0), 160)
    T_soak = np.linspace(800.0, 1200.0, 81)
    Z = np.empty((T_soak.size, t_soak.size))
    for i, T in enumerate(T_soak):
        x0 = presoak_oxide_at(segs, float(T), thin)
        B, _, A = rate_constants(T, "wet")
        Z[i] = dg_thickness_analytic(t_soak, B, A, x_init_um=x0)
    fig, ax = plt.subplots(figsize=ps.figsize(ps.ONEHALF, 0.66))
    # Discrete thickness bands on a light-to-vivid ramp of the palette (sky, blue, violet, magenta).
    levels = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0]
    ramp = ps.ramp_cmap()
    bands = ax.contourf(t_soak, T_soak, Z, levels=levels, cmap=ramp, norm=BoundaryNorm(levels, ramp.N),
                        extend="neither")
    cs = ax.contour(t_soak, T_soak, Z, levels=levels[1:-1], colors="#222222", linewidths=ps.LW_THIN)
    labels = ax.clabel(cs, fmt=lambda v: f"{v * 1e3:.0f} nm" if v < 1 else f"{v:g} " + UM, fontsize=7,
                       inline_spacing=3)
    for lab in labels:
        lab.set_path_effects([patheffects.withStroke(linewidth=2.0, foreground="white")])
    # Below the wet table's valid range: greyed out, with its boundary drawn.
    ax.axhspan(800.0, WET_TABLE_VALID_MIN_C, facecolor="white", alpha=0.55, lw=0)
    ax.axhline(WET_TABLE_VALID_MIN_C, color=GREY, lw=ps.LW_THIN, ls=DASHED)
    ax.text(0.98, (WET_TABLE_VALID_MIN_C - 800.0) / 400.0 - 0.02, "wet table extrapolated", transform=ax.transAxes,
            color=GREY, fontsize=7, ha="right", va="top")
    ax.set_xscale("log")
    cb = fig.colorbar(bands, ax=ax, pad=0.02, ticks=levels)
    cb.ax.set_yticklabels([f"{v * 1e3:g} nm" if v < 1 else f"{v:g} " + UM for v in levels])
    cb.set_label(r"Final oxide thickness $x_\mathrm{ox}$")
    cb.ax.tick_params(which="both", direction="in", length=0)
    cb.ax.minorticks_off()
    cb.outline.set_linewidth(0.45)
    wet = next(s for s in segs if s.ambient == "wet")
    T0, t0 = wet.temp_start_c, wet.duration_min
    x_nom = run_recipe(EXAMPLE)["final_um"]
    ax.plot(t0, T0, "o", ms=4.5, mfc="white", mec="#222222", mew=0.7)
    txt = ax.annotate(f"example recipe, {x_nom * 1e3:.0f} nm", (t0, T0), xytext=(-6, -6), textcoords="offset points",
                      ha="right", va="top", color="#222222", fontsize=7)
    txt.set_path_effects([patheffects.withStroke(linewidth=2.0, foreground="white")])
    ax.set_xlabel(r"Wet soak time (min)")
    ax.set_ylabel("Soak temperature (" + DEGC + ")")
    fig.tight_layout()
    finish(fig, outdir, stem)
    nums = {"example recipe final um": x_nom, "map min um": Z.min(), "map max um": Z.max(),
            "pre-soak oxide at 1000 C um": presoak_oxide_at(segs, 1000.0, thin)}
    return stem, caption, source, nums


# ---------------------------------------------------------------------------------------------------------------
# Monte Carlo and capability
# ---------------------------------------------------------------------------------------------------------------

# (report name, variation, seed, plot label)
SCENARIO_A_CASES = [("baseline tool", {}, 1, "baseline tool"),
                    ("+ pressure feed-forward", {"sigma_pressure_frac": 0.001}, 2, "+ pressure feed-forward"),
                    ("+ temperature sigma 0.5 °C", {"sigma_temp_c": 0.5, "sigma_pressure_frac": 0.001}, 3,
                     r"+ temperature $\sigma_T = 0.5$" + DEGC)]


def fig09(outdir):
    stem = "fig09_monte_carlo_cpk"
    caption = "Scenario A (whole recipe): thickness distributions against a ±2 % spec"
    source = ("Scenario A_whole_recipe: examples/example_wet_1000C.yaml, N = 20 000, seeds 1-3. Sigmas and spec are "
              "assumptions (D-11). Wet set icf.")
    _, _, segs = example_recipe()
    soak = next(s for s in segs if s.ambient == "wet")
    target = run_recipe(EXAMPLE)["final_um"]
    runs = []
    for name, var, seed, plot_label in SCENARIO_A_CASES:
        s = recipe_monte_carlo(20000, soak.duration_min, soak.temp_start_c, variation=VariationModel(**var),
                               segments=segs, rng=np.random.default_rng(seed))
        runs.append((name, plot_label, np.asarray(s) / A_TO_UM, capability(s, target, 0.02)))
    lsl, usl = runs[0][3]["lsl"] / A_TO_UM, runs[0][3]["usl"] / A_TO_UM
    lo, hi = lsl - 0.35 * (usl - lsl), usl + 0.7 * (usl - lsl)
    bins = np.linspace(lo, hi, 70)
    nums = {"target um": target}
    fig, axes = plt.subplots(3, 1, figsize=(ps.ONEHALF, 3.6), sharex=True)
    for k, (ax, (name, plot_label, s, cap), c) in enumerate(zip(axes, runs, (MAGENTA, VIOLET, GREEN))):
        ax.hist(s, bins=bins, color=ps.tint(c, 0.28), lw=0)
        ax.hist(s, bins=bins, histtype="step", color=c, lw=ps.LW_THIN)
        xs = np.linspace(lo, hi, 400)
        mu, sd = cap["mean"] / A_TO_UM, cap["sigma"] / A_TO_UM
        ax.plot(xs, s.size * (bins[1] - bins[0]) * norm.pdf(xs, mu, sd), color=c, lw=ps.LW)
        for v in (lsl, usl):
            ax.axvline(v, color="black", ls=DASHED, lw=ps.LW_THIN)
        ax.set_xlim(lo, hi)
        ax.set_ylim(0.0, ax.get_ylim()[1] * 1.3)
        ax.set_ylabel("Count")
        ax.text(0.97, 0.9, ps.text(plot_label) if k else ps.text(plot_label), transform=ax.transAxes, ha="right",
                va="top", fontsize=7.5)
        ax.text(0.97, 0.72, r"$C_\mathrm{pk} = " + f"{cap['cpk']:.2f}$", transform=ax.transAxes, ha="right",
                va="top", color=c)
        if k == 0:                                   # spec limits labelled once
            ax.text(lsl, 0.5, "LSL", transform=ax.get_xaxis_transform(), ha="right", va="center", fontsize=7)
            ax.text(usl, 0.5, "USL", transform=ax.get_xaxis_transform(), ha="left", va="center", fontsize=7)
        ps.panel_label(ax, "abc"[k])
        nums[f"{name} Cpk"] = cap["cpk"]
        nums[f"{name} sigma A"] = sd
    axes[-1].set_xlabel(r"Final oxide thickness $x_\mathrm{ox}$ (" + ANG + ")")
    fig.tight_layout(h_pad=0.3)
    finish(fig, outdir, stem)
    return stem, caption, source, nums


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
    stem = "fig10_cpk_vs_temperature_sigma"
    caption = "Cpk against furnace temperature sigma; A = whole recipe, B = isothermal soak"
    source = ("Wet 1000 °C, 150 min, (100), set icf; N = 20 000 per point, fixed seeds. All sigmas and specs are "
              "assumptions (D-11); 1.33 and 1.67 are common industry thresholds.")
    res, nom_a, nom_b = cpk_scenarios()
    fig, ax = plt.subplots(figsize=ps.figsize(ps.ONEHALF, 0.62))
    ends = []
    for (scen, sig_p), cpk in res.items():
        c = BLUE if scen == "A" else MAGENTA
        ax.plot(CPK_SIGMAS, cpk, color=c, ls=SOLID if sig_p == 0.01 else DASHED, lw=ps.LW)
        ends.append((cpk[-1], scen + r", $\sigma_P = " + f"{100 * sig_p:g}" + r"\,\%$", c))
    for y in (1.33, 1.67):
        ax.axhline(y, color=GREY, ls=DOTTED, lw=ps.LW_THIN)
        ax.text(2.97, y + 0.03, f"{y}", ha="right", va="bottom", fontsize=7)
    ax.set_xlim(0.0, 4.1)
    ax.set_xticks(np.arange(0.5, 3.01, 0.5))
    ax.set_ylim(0.0, None)
    ax.set_xlabel(r"Furnace temperature sigma $\sigma_T$ (" + DEGC + ")")
    ax.set_ylabel(r"Process capability $C_\mathrm{pk}$")
    fig.tight_layout()
    end_labels(ax, CPK_SIGMAS[-1], ends, dx=5.0, gap=10.0, fontsize=7.5)
    finish(fig, outdir, stem)
    nums = {f"Cpk {s} sigmaP {100 * p:g}%": v for (s, p), v in res.items()}
    nums["sigma_T grid C"] = CPK_SIGMAS
    return stem, caption, source, nums


def tornado_label(key):
    """A sensitivity_tornado key ('Temperature +1.5 degC', 'Native oxide +5 A') as a figure label."""
    unit = {" degC": " " + DEGC, " A": " " + ANG, " %": r" $\%$"}
    for raw, tex in unit.items():
        if key.endswith(raw):
            return ps.text(key[: -len(raw)]) + tex
    return ps.text(key)


def fig11(outdir):
    stem = "fig11_sensitivity_tornado"
    caption = "Sensitivity of the final thickness to a +1 sigma move of each input"
    source = "Wet 1000 °C, 150 min soak, set icf; sigmas from the default VariationModel (assumptions, D-11)."
    _, _, segs = example_recipe()
    soak = next(s for s in segs if s.ambient == "wet")
    _, deltas = sensitivity_tornado(soak.duration_min, soak.temp_start_c, "wet", variation=VariationModel(),
                                    segments=segs)
    items = sorted(deltas.items(), key=lambda kv: abs(kv[1]))
    labels = [tornado_label(k) for k, _ in items]
    vals = np.array([v for _, v in items])
    fig, ax = plt.subplots(figsize=ps.figsize(ps.ONEHALF, 0.46))
    ax.barh(labels, vals, height=0.5, color=BLUE, lw=0)
    span = float(np.max(np.abs(vals)))
    for y, v in enumerate(vals):
        ax.text(v + (0.02 if v >= 0 else -0.02) * span, y, f"{v:+.1f}", va="center",
                ha="left" if v >= 0 else "right", fontsize=7)
    ax.axvline(0.0, color="black", lw=ps.LW_THIN)
    ax.set_xlim(min(0.0, vals.min()) - 0.05 * span, max(0.0, vals.max()) + 0.15 * span)
    ax.tick_params(axis="y", which="both", left=False, right=False)
    ax.set_xlabel(r"Shift in final oxide thickness $\Delta x_\mathrm{ox}$ (" + ANG + ")")
    fig.tight_layout()
    finish(fig, outdir, stem)
    return stem, caption, source, {f"delta {k} A": v for k, v in deltas.items()}


# ---------------------------------------------------------------------------------------------------------------
# Oxidation-enhanced diffusion
# ---------------------------------------------------------------------------------------------------------------

OED_SPECIES = [("phosphorus", 1000.0, BLUE, SOLID, "P"), ("boron", 1000.0, MAGENTA, DASHED, "B"),
               ("arsenic", 1090.0, SKY, DASHDOT, "As"), ("antimony", 1100.0, GREEN, DOTTED, "Sb")]


def fig12(outdir):
    stem = "fig12_oxidation_enhanced_diffusion"
    caption = "Oxidation-enhanced and retarded diffusion under a growing dry oxide"
    source = ("Data: Antoniadis & Moskowitz 1982 Table I. Model: AM82 eqs 5a, 14, 15, 17 with f_I set am82; thin "
              "sets named per curve (massoud_1985 refuses above 1000 °C, so As and Sb use icf_massoud).")
    nums = {}
    fig, (axl, axr) = plt.subplots(1, 2, figsize=(ps.DOUBLE, PANEL_H + 0.2))
    t_line = np.linspace(2.0, 60.0, 30)
    for s, ls in (("massoud_1985", SOLID), ("icf_massoud", DASHDOT), ("none", DASHED)):
        v = [oedm.average_supersaturation(t, 1000.0, thin_set=s) for t in t_line]
        axl.plot(t_line, v, color=SET_COLOR[s], ls=ls, label="thin set " + ps.setname(s))
        nums[f"<CI/CI*> 1000 C 60 min {s}"] = oedm.average_supersaturation(60.0, 1000.0, thin_set=s)
    pts = np.array([(t, ci) for t, _, ci in oedm.TABLE_I[("phosphorus", 1000.0)]])
    axl.plot(pts[:, 0], pts[:, 1], marker="o", color="black", label="AM82 Table I (P, 1000 " + DEGC + ")",
             **ps.DATA_MARKER)
    axl.set_xlim(0.0, 62.0)
    axl.set_ylim(0.0, 18.0)
    axl.set_xlabel(r"Oxidation time $t$ (min)")
    axl.set_ylabel(r"Supersaturation $\langle C_I\rangle/C_I^*$")
    ps.panel_label(axl, "a", x=0.88)
    clear_legend(axl, None, candidates=("upper left", "lower right", "center right", "upper center"), fontsize=7.5)

    tt = np.linspace(5.0, 60.0, 16)
    for sp, T, c, ls, sym in OED_SPECIES:
        thin = "massoud_1985" if T <= 1000.0 else "icf_massoud"       # massoud_1985 refuses above 1000 C
        v = [oedm.average_enhancement(sp, t, T, thin_set=thin) for t in tt]
        axr.plot(tt, v, color=c, ls=ls, label=f"{sym}, {T:.0f} " + DEGC + ", " + ps.setname(thin))
        meas = np.array([(t, d) for t, d, _ in oedm.TABLE_I[(sp, T)]])
        axr.plot(meas[:, 0], meas[:, 1], marker="o", color=c, **ps.DATA_MARKER)
        nums[f"<D/D*> {sp} {T:g} C 60 min ({thin})"] = oedm.average_enhancement(sp, 60.0, T, thin_set=thin)
    axr.axhline(1.0, color=GREY, lw=ps.LW_THIN, ls=DOTTED)
    axr.set_yscale("log")
    axr.set_xlim(0.0, 62.0)
    axr.set_ylim(0.2, 60.0)
    axr.set_xlabel(r"Oxidation time $t$ (min)")
    axr.set_ylabel(r"Diffusivity ratio $\langle D_A\rangle/D_A^*$")
    handles, _ = axr.get_legend_handles_labels()
    handles.append(Line2D([], [], marker="o", color="black", label="AM82 Table I", **ps.DATA_MARKER))
    ps.panel_label(axr, "b")
    clear_legend(axr, handles, candidates=("upper right", "upper left", "lower right", "lower left"), fontsize=7)
    fig.tight_layout()
    finish(fig, outdir, stem)
    return stem, caption, source, nums


FIGURES = [fig01, fig02, fig03, fig04, fig05, fig06, fig07, fig08, fig09, fig10, fig11, fig12]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--outdir", default=str(ROOT / "docs" / "figures"))
    ap.add_argument("--only", nargs="*", help="figure ids, e.g. fig05 fig10")
    args = ap.parse_args(argv)
    Path(args.outdir).mkdir(parents=True, exist_ok=True)
    apply_style()
    print("oxidation_kinetics figure report (V5): file, caption, source, key numbers (6 significant digits)")
    for f in FIGURES:
        if args.only and f.__name__ not in args.only:
            continue
        stem, caption, source, nums = f(args.outdir)
        print(f"\n{stem}.png\n  caption: {caption}\n  source: {source}")
        for k, v in nums.items():
            print(f"  {k}: {g6(v)}")


if __name__ == "__main__":
    main()
