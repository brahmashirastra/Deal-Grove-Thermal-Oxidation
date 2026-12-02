"""Figures and the text report of the v1 module (Sections 8-9 of `deal_grove_oxidation.py`), moved out of `src/` in O1
and kept unchanged as the legacy report (D-17). Run `python scripts/legacy/deal_grove_oxidation.py` (writes the eleven
v1 figures to build/legacy_figures/). Needs matplotlib. The current figures: scripts/make_figures.py."""
from __future__ import annotations

import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
sys.path[:0] = [str(ROOT / "src"), str(HERE)]

import numpy as np
from _legacy_selftests import run_self_tests  # noqa: E402

# ----------------------------------------------------------------------------
# Section 8 -- Figures
# ----------------------------------------------------------------------------
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.stats import norm

from oxidation_kinetics.legacy import *  # noqa: E402,F401,F403

# isort: split
# O2: legacy calls without segments use the example recipe file, through the adapter
from deal_grove_oxidation import (  # noqa: E402,F401
    default_recipe,
    presoak_oxide_um,
    presoak_ramp_sensitivity_um_per_min,
    recipe_monte_carlo,
    sensitivity_tornado,
)

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Bitstream Vera Serif", "serif"],
    "mathtext.fontset": "dejavuserif",
    "axes.titlesize": 12,
    "axes.titleweight": "normal",
    "axes.titlepad": 7,
    "axes.labelsize": 10.5,
    "axes.labelpad": 4,
    "axes.edgecolor": "0.3",
    "axes.linewidth": 0.8,
    "axes.axisbelow": True,
    "axes.grid": True,
    "grid.color": "0.85",
    "grid.linewidth": 0.6,
    "legend.fontsize": 8.5,
    "legend.frameon": True,
    "legend.framealpha": 0.9,
    "legend.edgecolor": "0.8",
    "legend.borderpad": 0.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "xtick.color": "0.3",
    "ytick.color": "0.3",
    "xtick.minor.visible": True,
    "ytick.minor.visible": True,
    "xtick.minor.width": 0.5,
    "ytick.minor.width": 0.5,
    "figure.facecolor": "white",
    "figure.dpi": 120,
    "savefig.dpi": 200,
    "savefig.bbox": "tight",
})

ENV_COLOR = {"dry": "#d95f02", "wet": "#1f77b4", "inert": "#8c8c8c"}
ENV_SHADE = {"dry": "#fbe3c9", "wet": "#d5e5f4", "inert": "#ececec"}

def _save(fig, path):
    """Write the figure and close it (the Agg backend keeps figures alive)."""
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)

def _fmt_um(x_um):
    """Readable thickness label: angstrom below 100 A, nm below 1 um."""
    if x_um < 0.01:
        return f"{x_um / A_TO_UM:.0f} \u00c5"
    if x_um < 1.0:
        return f"{x_um * 1e3:.4g} nm"
    return f"{x_um:.3g} \u00b5m"

def _panel_tag(ax, text):
    """Bold (a)/(b) tag just outside the top-left corner, journal style."""
    ax.annotate(text, xy=(0.0, 1.0), xycoords="axes fraction",
                xytext=(2, 6), textcoords="offset points",
                ha="left", va="bottom", fontsize=11, fontweight="normal",
                color="0.15", annotation_clip=False)

def _sci(x, sig=1):
    """Number as mathtext scientific form: 2.8e-10 -> $2.8\\times10^{-10}$."""
    if x == 0:
        return "0"
    exp = int(np.floor(np.log10(abs(x))))
    mant = x / 10.0 ** exp
    return fr"${mant:.{sig}f}\times10^{{{exp}}}$"

def fig_arrhenius(path):
    """
    Fig 01 -- Arrhenius plot of both rate constants, dry vs wet, (100) Si.

    Plotting log(rate) against 1000/T turns k = k0*exp(-Ea/kT) into a
    straight line whose slope encodes Ea, so the panels read directly as the
    Section 1 activation energies. The large vertical wet/dry offset in B is
    the ~600x solubility ratio of H2O vs O2 in SiO2; the steeper B/A lines
    reflect the ~2 eV barrier of the interface reaction.
    """
    temp_c = np.linspace(800.0, 1200.0, 300)
    inv_kk = 1000.0 / (temp_c + C_TO_K)

    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.3), sharex=True)
    for env in ("wet", "dry"):
        B, BA, _ = rate_constants(temp_c, env)
        axes[0].semilogy(inv_kk, B, color=ENV_COLOR[env], lw=2,
                         label=fr"{env.capitalize()}:  $E_a$ = "
                               fr"{ARRHENIUS[env]['EaB']:.2f} eV")
        axes[1].semilogy(inv_kk, BA, color=ENV_COLOR[env], lw=2,
                         label=fr"{env.capitalize()}:  $E_a$ = "
                               fr"{ARRHENIUS[env]['EaBA']:.2f} eV")

    axes[0].set_title("Parabolic Rate Constant $B$ (Oxidant Diffusion)")
    axes[0].set_ylabel("$B$  (\u00b5m\u00b2/min)")
    axes[1].set_title("Linear Rate Constant $B/A$ (Interface Reaction)")
    axes[1].set_ylabel("$B/A$  (\u00b5m/min)")
    axes[0].text(0.04, 0.06, "(100) Si, 1 atm", transform=axes[0].transAxes,
                 fontsize=8.5, color="0.35")
    for ax in axes:
        ax.set_xlabel("1000 / $T$  (K$^{-1}$)")
        ax.legend(loc="upper right")
        ax.grid(which="minor", color="0.92", linewidth=0.4)
        sec = ax.secondary_xaxis(
            "top", functions=(lambda ik: 1000.0 / ik - C_TO_K,
                              lambda tc: 1000.0 / (tc + C_TO_K)))
        sec.set_xticks([800, 900, 1000, 1100, 1200])
        sec.set_xlabel("Temperature  (\u00b0C)", fontsize=9)
        sec.minorticks_off()
    fig.suptitle("Arrhenius Behaviour of the Oxidation Rate Constants",
                 fontsize=13.5, y=1.02)
    fig.tight_layout()
    _save(fig, path)

def fig_kinetics_validation(path):
    """
    Fig 02 -- Growth kinetics at 1000 degC plus the numerics check.

    Left: closed-form Deal-Grove (lines) with the RK45 integration (open
    markers) on top, wet and dry -- self-test 1 shown graphically.
    Right: the dry curve on log-log axes over four decades of time. The
    slope-1 (reaction-limited) and slope-1/2 (diffusion-limited) asymptotes
    cross at the characteristic time A^2/4B, where the thickness is
    comparable to A.
    """
    temp_c = 1000.0
    fig, (axl, axr) = plt.subplots(1, 2, figsize=(9.6, 4.3))

    t_line = np.linspace(0.0, 240.0, 300)
    err_max = 0.0
    for env in ("wet", "dry"):
        B, _, A = rate_constants(temp_c, env)
        axl.plot(t_line, dg_thickness_analytic(t_line, B, A),
                 color=ENV_COLOR[env], lw=2,
                 label=f"{env.capitalize()}, closed form")
        t_ode, x_ode = simulate_isothermal(240.0, temp_c, env,
                                           use_massoud=False, n_pts=13)
        axl.plot(t_ode, x_ode, "o", ms=5.5, mfc="none",
                 color=ENV_COLOR[env], label=f"{env.capitalize()}, RK45")
        err_max = max(err_max, float(np.max(np.abs(
            x_ode - dg_thickness_analytic(t_ode, B, A)))))
    axl.set_xlabel("Oxidation Time  (min)")
    axl.set_ylabel("Oxide Thickness  (\u00b5m)")
    axl.set_title("Numerical Integration vs Closed Form")
    axl.legend(loc="upper left")
    axl.text(0.97, 0.06,
             f"max $|$ODE $-$ analytic$|$ = {_sci(err_max)} \u00b5m",
             transform=axl.transAxes, ha="right", fontsize=8.5,
             bbox=dict(boxstyle="round", fc="white", alpha=0.85))

    B, BA, A = rate_constants(temp_c, "dry")
    t_char = A ** 2 / (4.0 * B)
    t_log = np.logspace(0.0, 4.0, 300)
    axr.loglog(t_log, dg_thickness_analytic(t_log, B, A),
               color=ENV_COLOR["dry"], lw=2, label="Deal\u2013Grove, dry")
    axr.loglog(t_log, BA * t_log, "--", color="0.35", lw=1.1,
               label=r"$x = (B/A)\,t$   (slope 1)")
    axr.loglog(t_log, np.sqrt(B * t_log), ":", color="0.35", lw=1.4,
               label="$x = \\sqrt{B\\,t}$   (slope \u00bd)")
    axr.axvline(t_char, color="0.6", lw=0.9, ls="-.")
    axr.axhline(A, color="0.6", lw=0.9, ls="-.")
    axr.grid(which="minor", color="0.92", linewidth=0.4)
    axr.text(t_char * 1.12, 1.4e-3, fr"$A^2/4B$ = {t_char:.0f} min",
             rotation=90, va="bottom", fontsize=8.5, color="0.35")
    axr.text(3.5e3, A * 1.18, f"$x = A$ = {A:.2f} \u00b5m", ha="right",
             fontsize=8.5, color="0.35")
    axr.text(1.6, BA * 1.6 * 2.8, "Reaction-limited", fontsize=8.5,
             color="0.35")
    axr.text(1.0e3, np.sqrt(B * 1.0e3) * 0.40, "Diffusion-limited",
             fontsize=8.5, color="0.35")
    axr.set_ylim(6e-4, 3.0)
    axr.set_xlabel("Oxidation Time  (min)")
    axr.set_ylabel("Oxide Thickness  (\u00b5m)")
    axr.set_title("Linear and Parabolic Regimes (Dry)")
    axr.legend(loc="upper left")
    _panel_tag(axl, "(a)")
    _panel_tag(axr, "(b)")
    fig.suptitle("Growth Kinetics and Numerical Validation at 1000 \u00b0C",
                 fontsize=13.5, y=1.01)
    fig.tight_layout()
    _save(fig, path)

def fig_thin_oxide(path):
    """
    Fig 03 -- Where pure Deal-Grove fails: the thin dry regime.

    Left: dry growth at 900 degC from a bare surface. Deal-Grove alone
    (dashed) underpredicts thin-oxide growth; with the Massoud term (solid)
    the 150 A target of report item [3] is reached roughly twice as fast.
    Right: the two rate terms against current thickness. The Massoud excess
    starts well above the interface term but decays over L2 ~ 69 A, so the
    two models agree again once the film is a few hundred angstrom thick.
    """
    temp_c, env, target_a = 900.0, "dry", 150.0
    B, BA, A = rate_constants(temp_c, env)
    fig, (axl, axr) = plt.subplots(1, 2, figsize=(9.6, 4.3))

    t_end = 120.0
    t_ms, x_ms = simulate_isothermal(t_end, temp_c, env, use_massoud=True)
    axl.plot(t_ms, x_ms / A_TO_UM, color=ENV_COLOR["dry"], lw=2,
             label="With Massoud term")
    t_g = np.linspace(0.0, t_end, 300)
    axl.plot(t_g, dg_thickness_analytic(t_g, B, A) / A_TO_UM, "--",
             color="0.4", lw=1.8, label="Pure Deal\u2013Grove")
    t1 = time_for_thickness_numeric(target_a * A_TO_UM, temp_c, env)
    t2 = dg_time_for_thickness(target_a * A_TO_UM, B, A)
    axl.axhline(target_a, color="0.75", lw=0.9)
    for t_hit in (t1, t2):
        axl.vlines(t_hit, 0.0, target_a, color="0.55", lw=0.9, ls=":")
        axl.plot(t_hit, target_a, "o", ms=4.5, color="0.15", zorder=5)
    axl.text(0.03, 0.955,
             f"Time to {target_a:.0f} \u00c5:\n"
             f"{t1:.0f} min (Massoud) vs {t2:.0f} min (DG)\n"
             f"pure DG overestimates by {t2 / t1:.1f}\u00d7",
             transform=axl.transAxes, va="top", fontsize=8,
             bbox=dict(boxstyle="round", fc="white", alpha=0.85))
    axl.set_xlim(0.0, t_end)
    axl.set_ylim(0.0, None)
    axl.set_xlabel("Oxidation Time  (min)")
    axl.set_ylabel("Oxide Thickness  (\u00c5)")
    axl.set_title("Thin Dry Oxide at 900 \u00b0C")
    axl.legend(loc="lower right")

    x_a = np.linspace(0.0, 400.0, 400)
    x_um = x_a * A_TO_UM
    r_dg = (B / (2.0 * x_um + A)) / A_TO_UM
    r_ms = massoud_delta_rate(x_um, temp_c, "100") / A_TO_UM
    axr.semilogy(x_a, r_dg + r_ms, color=ENV_COLOR["dry"], lw=2,
                 label="Total")
    axr.semilogy(x_a, r_dg, "--", color="0.4", lw=1.6,
                 label="Deal\u2013Grove:  $B/(2x + A)$")
    axr.semilogy(x_a, r_ms, ":", color="#7b3294", lw=1.8,
                 label=r"Massoud:  $C_2\,e^{-x/L_2}$")
    l2_a = MASSOUD["100"]["L2_um"] / A_TO_UM
    axr.axvline(l2_a, color="0.6", lw=0.9, ls="-.")
    axr.grid(which="minor", color="0.92", linewidth=0.4)
    axr.text(l2_a + 8.0, 2.0e-2, f"$L_2$ = {l2_a:.0f} \u00c5", fontsize=8.5,
             color="0.35")
    axr.set_xlabel("Current Oxide Thickness  (\u00c5)")
    axr.set_ylabel("Growth Rate  (\u00c5/min)")
    axr.set_title("Growth-Rate Components (900 \u00b0C, Dry)")
    axr.legend(loc="upper right")
    _panel_tag(axl, "(a)")
    _panel_tag(axr, "(b)")
    fig.suptitle("Thin-Oxide Regime: The Massoud Enhancement",
                 fontsize=13.5, y=1.01)
    fig.tight_layout()
    _save(fig, path)

def fig_recipe(path, res):
    """
    Fig 04 -- The full furnace recipe of Section 4.

    Top: wafer temperature (left axis) and oxide thickness (right axis) vs
    time, with each segment's ambient shaded behind the curves. Nearly all
    growth happens in the wet soak; the dry ramp-up only seeds a thin base.
    Bottom: each segment's share of total growth against its share of the
    boron thermal budget Dt -- ramps and anneal buy almost no oxide yet
    still spend Dt, the quantitative case for fast ramps when dopant motion
    matters.
    """
    t, x = res["t"], res["x"]
    segs, bounds = res["segments"], res["boundaries"]

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8.8, 7.2),
                                   gridspec_kw={"height_ratios": [1.5, 1.0]})

    for i, seg in enumerate(segs):
        ax1.axvspan(bounds[i], bounds[i + 1], color=ENV_SHADE[seg.ambient],
                    zorder=0)
        ax1.text(0.5 * (bounds[i] + bounds[i + 1]), 1.015, seg.name.title(),
                 transform=ax1.get_xaxis_transform(), ha="left", va="bottom",
                 rotation=26, fontsize=8, color="0.3", clip_on=False)
    ax1.plot(t, res["temp_c"], color="0.15", lw=2)
    ax1.set_ylabel("Temperature  (\u00b0C)")
    ax1.set_ylim(740.0, 1075.0)
    ax1.set_xlim(t[0], t[-1])
    ax1.set_xlabel("Time  (min)")
    ax1r = ax1.twinx()
    ax1r.plot(t, x * 1.0e3, color="#2ca02c", lw=2)
    ax1r.set_ylabel("Oxide Thickness  (nm)", color="#2ca02c")
    ax1r.tick_params(axis="y", colors="#2ca02c")
    ax1r.set_ylim(0.0, res["final_um"] * 1.0e3 * 1.12)
    ax1r.grid(False)
    ax1r.minorticks_off()
    handles = [Line2D([], [], color="0.15", lw=2, label="Temperature"),
               Line2D([], [], color="#2ca02c", lw=2, label="Oxide thickness"),
               Patch(fc=ENV_SHADE["dry"], label=r"Dry $\mathrm{O_2}$"),
               Patch(fc=ENV_SHADE["wet"], label="Wet (steam)"),
               Patch(fc=ENV_SHADE["inert"], label=r"Inert $\mathrm{N_2}$")]
    ax1.legend(handles=handles, loc="center left")

    g = np.asarray(res["seg_growth_um"])
    d = np.asarray(res["seg_dt_cm2"])
    g_pct, d_pct = 100.0 * g / g.sum(), 100.0 * d / d.sum()
    xpos, w = np.arange(len(segs)), 0.38
    ax2.bar(xpos - w / 2, g_pct, w, color="#2ca02c", label="Share of growth")
    ax2.bar(xpos + w / 2, d_pct, w, color="#9467bd",
            label=r"Share of boron $Dt$")
    for xp, v, col in [*zip(xpos - w / 2, g_pct, ["#1a6b1a"] * len(segs)),
                       *zip(xpos + w / 2, d_pct, ["#5e3a8c"] * len(segs))]:
        ax2.text(xp, v + 2.0, f"{v:.0f}%" if v >= 0.5 else "<1%",
                 ha="center", fontsize=7.5, color=col)
    ax2.set_xticks(xpos)
    ax2.set_xticklabels([s.name.title() for s in segs])
    ax2.tick_params(axis="x", which="minor", bottom=False)
    ax2.set_ylim(0.0, 112.0)
    ax2.set_ylabel("Share of Recipe Total  (%)")
    ax2.legend(loc="upper left")
    fig.suptitle("Furnace Recipe: Temperature, Oxide Growth, and Thermal "
                 "Budget", fontsize=13.5, y=0.99)
    fig.tight_layout()
    _save(fig, path)

def fig_monte_carlo(path, runs, target_a):
    """
    Fig 05 -- Monte Carlo thickness distributions for the three control
    scenarios of report item [5], on a common axis against the +/-2% spec.

    Each panel is a 20,000-sample histogram with its fitted normal curve and
    capability numbers. Read top to bottom to see what each control upgrade
    buys: pressure feed-forward cheaply removes the second-largest variance
    term (see the tornado, Fig 06); tighter temperature control then
    attacks the largest.

    The samples come from recipe_monte_carlo, so they carry the dry ramp as
    well as the wet soak and the spec is set on the full-recipe thickness.
    Cpk tracks Cp in all three panels because no tool bias is set; the
    variation model can express one, and self-test 13 exercises it.
    """
    lsl_a = runs[0][2]["lsl"] / A_TO_UM
    usl_a = runs[0][2]["usl"] / A_TO_UM
    mus = [r[2]["mean"] / A_TO_UM for r in runs]
    sds = [r[2]["sigma"] / A_TO_UM for r in runs]
    lo = min(lsl_a, min(m - 4.5 * s for m, s in zip(mus, sds)))
    hi = max(usl_a, max(m + 4.5 * s for m, s in zip(mus, sds)))
    pad = 0.06 * (hi - lo)
    lo, hi = lo - pad, hi + pad
    bins = np.linspace(lo, hi, 80)
    letters = "abcdefghij"

    fig, axes = plt.subplots(len(runs), 1, figsize=(8.2, 7.2), sharex=True)
    for k, (ax, (name, s_a, cap), mu, sd) in enumerate(
            zip(axes, runs, mus, sds)):
        ax.hist(s_a, bins=bins, color="#9ecae1", ec="white", lw=0.3)
        xs = np.linspace(lo, hi, 400)
        ax.plot(xs, s_a.size * (bins[1] - bins[0]) * norm.pdf(xs, mu, sd),
                color="#08519c", lw=1.6)
        ax.axvline(lsl_a, color="#d62728", ls="--", lw=1.2)
        ax.axvline(usl_a, color="#d62728", ls="--", lw=1.2)
        ax.axvline(target_a, color="0.2", ls=":", lw=1.0)
        ppm = cap["ppm_normal"]
        ppm_txt = f"{ppm:,.0f} ppm OOS" if ppm >= 1.0 else "<1 ppm OOS"
        ax.text(0.985, 0.90,
                f"$\\sigma$ = {sd:.0f} \u00c5\n"
                f"Cp {cap['cp']:.2f}   Cpk {cap['cpk']:.2f}\n{ppm_txt}",
                transform=ax.transAxes, ha="right", va="top", fontsize=8.5,
                bbox=dict(boxstyle="round", fc="white", alpha=0.85))
        ax.set_title(f"({letters[k]})  {name}", loc="left", fontsize=10.5)
        ax.set_ylabel("Count")
        ax.tick_params(axis="x", which="minor", bottom=True)
    axes[0].legend(handles=[
        Line2D([], [], color="#d62728", ls="--", label="Spec limits (\u00b12%)"),
        Line2D([], [], color="0.2", ls=":", label="Target")],
        loc="upper left")
    axes[-1].set_xlabel("Final Oxide Thickness  (\u00c5)")
    fig.suptitle("Process Capability, Scenario A (Whole Recipe): 20,000 Samples, "
                 "Spec = Target \u00b1 2%", fontsize=13.5, y=0.99)
    fig.tight_layout()
    _save(fig, path)

def fig_tornado(path, deltas):
    """
    Fig 06 -- Tornado chart of the one-at-a-time sensitivities (Section 6).

    Each bar is the shift in final thickness when one input moves by +1
    sigma with the others held at nominal. The ranking says where control
    effort pays off. The two longest bars are exactly the knobs upgraded in
    the Fig 05 scenarios: pressure first (feed-forward compensation is
    cheap software), then temperature (controller hardware).

    The chart is also a variance budget rather than only a ranking: self-test 11
    requires the root-sum-square of these bars to match the Monte Carlo
    sigma, which holds to better than 1 percent and is what says the
    response is locally linear. The two shortest bars, native oxide and ramp
    duration, are the useful negative result: neither is worth controlling.
    """
    import re

    def _pretty(lbl):
        lbl = lbl.replace("degC", "\u00b0C")
        lbl = re.sub(r"(\d)\s*A\b", "\\1 \u00c5", lbl)
        for w in ("Soak time", "Native oxide"):
            lbl = lbl.replace(w, w.title())
        return lbl

    items = sorted(deltas.items(), key=lambda kv: abs(kv[1]))
    labels = [_pretty(k) for k, _ in items]
    vals = np.array([v for _, v in items])
    span = float(np.max(np.abs(vals))) or 1.0

    fig, ax = plt.subplots(figsize=(7.8, 3.6))
    ax.barh(labels, vals, height=0.62,
            color=["#1f77b4" if v >= 0 else "#d62728" for v in vals])
    for y, v in enumerate(vals):
        sgn = 1.0 if v >= 0 else -1.0
        ax.text(v + sgn * 0.02 * span, y, f"{v:+.1f} \u00c5", va="center",
                ha="left" if v >= 0 else "right", fontsize=8.5)
    ax.axvline(0.0, color="0.2", lw=0.8)
    ax.tick_params(axis="y", which="minor", left=False)
    ax.set_xlim(min(0.0, float(vals.min())) - 0.24 * span,
                max(0.0, float(vals.max())) + 0.24 * span)
    ax.set_xlabel("Shift in Final Oxide Thickness (\u00c5) per +1\u03c3 "
                  "Input Move")
    ax.set_title("Sensitivity of Final Oxide Thickness to Tool-Level "
                 "Variation")
    fig.tight_layout()
    _save(fig, path)

def fig_design_chart(path):
    """
    Fig 07 -- Oxidation design chart: thickness vs time for a family of
    temperatures, dry (solid, Massoud-corrected) and wet (dashed), (100) Si.

    This is the figure a process engineer actually uses: pick the target
    thickness on the y-axis, choose the ambient and temperature that fit
    the thermal budget, read the soak time off the x-axis. On log-log axes
    the linear and parabolic regimes appear as slope-1 and slope-1/2
    sections. Dry curves come from the numerical integrator, so the thin
    region includes the Massoud enhancement.
    """
    temps = [800.0, 900.0, 1000.0, 1100.0, 1200.0]
    colors = matplotlib.colormaps["plasma"](
        np.linspace(0.08, 0.78, len(temps)))
    t_wet = np.logspace(0.0, 3.0, 200)
    t_dry = np.logspace(0.0, 3.0, 25)

    fig, ax = plt.subplots(figsize=(7.8, 5.8))
    for c, T in zip(colors, temps):
        B, _, A = rate_constants(T, "wet")
        ax.loglog(t_wet, dg_thickness_analytic(t_wet, B, A), "--",
                  color=c, lw=1.7)
        x_dry = np.array([final_thickness(tt, T, "dry") for tt in t_dry])
        ax.loglog(t_dry, x_dry, "-", color=c, lw=1.7)

    temp_handles = [Line2D([], [], color=c, lw=2, label=f"{T:.0f} \u00b0C")
                    for c, T in zip(colors, temps)]
    leg1 = ax.legend(handles=temp_handles, loc="upper left",
                     title="Temperature")
    ax.add_artist(leg1)
    ax.legend(handles=[
        Line2D([], [], color="0.3", lw=1.8, ls="-",
               label=r"Dry $\mathrm{O_2}$ (with Massoud)"),
        Line2D([], [], color="0.3", lw=1.8, ls="--", label="Wet (steam)")],
        loc="lower right")
    ax.set_xlim(1.0, 1.0e3)
    ax.set_ylim(1.0e-3, 5.0)
    ax.grid(True, which="major", alpha=0.30)
    ax.grid(True, which="minor", color="0.92", linewidth=0.4)
    ax.set_xlabel("Oxidation Time  (min)")
    ax.set_ylabel("Oxide Thickness  (\u00b5m)")
    ax.set_title("Oxidation Design Chart \u2014 (100) Si, 1 atm")
    fig.tight_layout()
    _save(fig, path)

def fig_recipe_design_map(path):
    """
    Fig 08 -- Recipe design map: final thickness of the default furnace
    recipe as a function of wet-soak time and soak temperature.

    For each temperature the pre-soak segments (push + dry ramp-up) are
    integrated once to get the base oxide, then the wet soak is evaluated
    with the closed form, which is exact for the isothermal soak; the
    post-soak segments are inert and add no growth, so the map is the
    full-recipe result. Each white contour is an iso-thickness line: every
    point on it is a valid recipe for that target, trading soak time
    against thermal budget. The star marks the nominal recipe of the
    report.
    """
    t_soak = np.logspace(np.log10(5.0), np.log10(600.0), 160)
    T_soak = np.linspace(800.0, 1200.0, 90)

    Z = np.empty((T_soak.size, t_soak.size))
    for i, T in enumerate(T_soak):
        pre = default_recipe(soak_temp_c=T)[:2]
        x0 = simulate_recipe(pre)["final_um"]
        B, _, A = rate_constants(T, "wet")
        Z[i] = dg_thickness_analytic(t_soak, B, A, x_init_um=x0)

    fig, ax = plt.subplots(figsize=(8.1, 5.7))
    pm = ax.pcolormesh(t_soak, T_soak, Z, cmap="viridis", shading="auto",
                       norm=LogNorm(vmin=Z.min(), vmax=Z.max()),
                       rasterized=True)
    cs = ax.contour(t_soak, T_soak, Z, colors="white", linewidths=0.9,
                    levels=[0.01, 0.02, 0.05, 0.10, 0.20, 0.50, 1.00, 2.00])
    ax.clabel(cs, fmt=_fmt_um, fontsize=8)
    ax.set_xscale("log")
    cb = fig.colorbar(pm, ax=ax, pad=0.02)
    cb.set_label("Final Oxide Thickness  (\u00b5m)")
    cb.ax.minorticks_off()

    T0, t0 = 1000.0, 150.0
    x00 = simulate_recipe(default_recipe(soak_temp_c=T0)[:2])["final_um"]
    B0, _, A0 = rate_constants(T0, "wet")
    x_nom = float(dg_thickness_analytic(t0, B0, A0, x_init_um=x00))
    ax.plot(t0, T0, "o", ms=9, mfc="white", mec="0.1", mew=1.6, zorder=5)
    ax.annotate(f"Nominal: {t0:.0f} min @ {T0:.0f} \u00b0C "
                f"\u2192 {_fmt_um(x_nom)}", xy=(t0, T0), xytext=(-11, -14),
                textcoords="offset points", ha="right", fontsize=8.5,
                color="white")
    ax.grid(False)
    ax.minorticks_off()
    ax.set_xlabel("Wet Soak Time  (min)")
    ax.set_ylabel("Soak Temperature  (\u00b0C)")
    ax.set_title("Recipe Design Map \u2014 Default Recipe, Wet Soak, "
                 "(100) Si")
    fig.tight_layout()
    _save(fig, path)

def fig_cpk_vs_control(path, soak_min, temp_c, environment, target_um):
    """
    Fig 09 -- What temperature control is worth: Cpk (left) and predicted
    out-of-spec rate (right) vs furnace temperature sigma, with and without
    pressure feed-forward compensation.

    Each point is a fresh 20,000-sample Monte Carlo through the closed form
    against the +/-2% spec. The message for the fab: with barometric swings
    uncompensated, no realistic temperature controller reaches Cpk 1.33;
    with compensation, sub-degree control (~0.8 degC) reaches capable and
    ~0.5 degC clears the critical-process bar. Open markers are the three report
    scenarios of item [5].
    """
    sigmas = np.linspace(0.1, 3.0, 30)
    cases = [(r"$\sigma_P$ = 1% (uncompensated)", 0.010, "#d62728"),
             (r"$\sigma_P$ = 0.1% (feed-forward comp.)", 0.001, "#1f77b4")]

    fig, (axc, axp) = plt.subplots(1, 2, figsize=(9.6, 4.3), sharex=True)
    curves = {}
    for label, sig_p, color in cases:
        cpk = np.empty_like(sigmas)
        ppm = np.empty_like(sigmas)
        for i, s_t in enumerate(sigmas):
            var = VariationModel(sigma_temp_c=float(s_t),
                                 sigma_pressure_frac=sig_p)
            samples = monte_carlo(20000, soak_min, temp_c, environment,
                                  variation=var, seed=1000 + i)
            cap = capability(samples, target_um)
            cpk[i] = cap["cpk"]
            ppm[i] = max(cap["ppm_normal"], 1e-2)
        curves[sig_p] = cpk
        axc.plot(sigmas, cpk, color=color, lw=2, label=label)
        axp.semilogy(sigmas, ppm, color=color, lw=2, label=label)

    for y, txt in ((1.33, "Capable (1.33)"),
                   (1.67, "Critical process (1.67)")):
        axc.axhline(y, color="0.45", ls="--", lw=0.9)
        axc.text(2.95, y + 0.03, txt, ha="right", fontsize=8, color="0.35")
    ann_off = {"Baseline tool": (8, -12),
               "+ Pressure feed-forward": (8, 7),
               "+ Tight T control": (8, 7)}
    for s_t, sig_p, name in ((1.5, 0.010, "Baseline tool"),
                             (1.5, 0.001, "+ Pressure feed-forward"),
                             (0.5, 0.001, "+ Tight T control")):
        i = int(np.argmin(np.abs(sigmas - s_t)))
        axc.plot(sigmas[i], curves[sig_p][i], "o", ms=6.5, mfc="white",
                 mec="0.1", zorder=5)
        axc.annotate(name, (sigmas[i], curves[sig_p][i]),
                     textcoords="offset points", xytext=ann_off[name],
                     fontsize=8)
    axp.axhline(3.4, color="0.45", ls="--", lw=0.9)
    axp.text(2.95, 4.5, "3.4 ppm (6\u03c3)", ha="right", fontsize=8,
             color="0.35")
    axp.grid(which="minor", color="0.92", linewidth=0.4)
    axc.set_xlabel("Furnace Temperature $\\sigma$  (\u00b0C)")
    axc.set_ylabel("Cpk vs \u00b12% Spec")
    axc.legend(loc="upper right")
    axp.set_xlabel("Furnace Temperature $\\sigma$  (\u00b0C)")
    axp.set_ylabel("Predicted Out-of-Spec  (ppm)")
    _panel_tag(axc, "(a)")
    _panel_tag(axp, "(b)")
    fig.suptitle("Value of Furnace Temperature Control \u2014 Scenario B "
                 f"(Isothermal Soak): {environment.capitalize()}, {temp_c:.0f} \u00b0C, "
                 f"{soak_min:.0f} min, Spec \u00b1 2% of the Recipe Target",
                 fontsize=12.5, y=1.01)
    fig.tight_layout()
    _save(fig, path)

def fig_oed(path):
    """
    Fig 10 -- What the growing oxide does to dopants underneath it.

    Left: the interstitial supersaturation a growing oxide injects, against
    oxidation time, with Antoniadis and Moskowitz Table I overlaid. The
    dashed curve is the same calculation with the Massoud thin-oxide term
    switched off, which is what shows that the correction of Fig 03 is
    load-bearing here: eq 15 takes the square root of the growth rate, so
    underpredicting thin-oxide growth carries straight into the point defect
    physics.

    Right: the consequence for four dopants. Phosphorus, boron and arsenic
    diffuse by interstitials and are swept up by the injection; antimony
    diffuses by vacancies, which the excess interstitials consume, so it is
    retarded instead. The sign flip at unity is the whole point.
    """
    import oed

    fig, (axl, axr) = plt.subplots(1, 2, figsize=(9.9, 4.3))

    t_line = np.linspace(2.0, 60.0, 40)
    T = 1000.0
    s_m = [oed.average_supersaturation(t, T, use_massoud=True)
           for t in t_line]
    s_d = [oed.average_supersaturation(t, T, use_massoud=False)
           for t in t_line]
    axl.plot(t_line, s_m, color=ENV_COLOR["dry"], lw=2,
             label="This model, with Massoud term")
    axl.plot(t_line, s_d, "--", color="0.45", lw=1.6,
             label="Deal–Grove growth rate only")
    pts = [(t, ci) for t, _, ci in oed.TABLE_I[("phosphorus", 1000.0)]]
    axl.plot([p[0] for p in pts], [p[1] for p in pts], "o", ms=6.5,
             mfc="white", mec="0.1", mew=1.4, ls="none", zorder=5,
             label="Antoniadis & Moskowitz, Table I")
    axl.set_xlabel("Oxidation Time  (min)")
    axl.set_ylabel(r"$\langle C_I \rangle / C_I^*$")
    axl.set_title("Interstitial Supersaturation, Dry 1000 °C")
    axl.set_ylim(0.0, 18.0)
    axl.legend(loc="lower left")
    axl.text(0.97, 0.94,
             "eq 15:  $C_I/C_I^*$ = 1 + $(K_I/C_I^*)(dX/dt)^{1/2}$",
             transform=axl.transAxes, ha="right", va="top", fontsize=8.2,
             bbox=dict(boxstyle="round", fc="white", alpha=0.85))

    order = [("phosphorus", 1000.0, "#1f77b4"),
             ("boron", 1000.0, "#d95f02"),
             ("arsenic", 1090.0, "#7b3294"),
             ("antimony", 1100.0, "#2ca02c")]
    tt = np.linspace(5.0, 60.0, 20)
    for sp, T_sp, col in order:
        vals = [oed.average_enhancement(sp, t, T_sp) for t in tt]
        axr.plot(tt, vals, color=col, lw=2,
                 label=f"{sp.capitalize()} ({T_sp:.0f} °C, "
                       f"$f_I$ = {oed.F_I_AM82[sp]:.3f})")
        meas = [(t, d) for t, d, _ in oed.TABLE_I[(sp, T_sp)]]
        axr.plot([m[0] for m in meas], [m[1] for m in meas], "o", ms=5.0,
                 mfc="white", mec=col, mew=1.2, ls="none", zorder=5)
    axr.axhline(1.0, color="0.35", lw=1.1, ls="-.")
    axr.text(58.0, 1.06, "no effect", ha="right", fontsize=8.2,
             color="0.35")
    axr.text(58.0, 0.62, "retarded", ha="right", fontsize=8.2,
             color="0.35")
    axr.set_xlabel("Oxidation Time  (min)")
    axr.set_ylabel(r"$\langle D_A \rangle / D_A^*$")
    axr.set_title("Dopant Diffusivity Under a Growing Oxide")
    axr.set_yscale("log")
    axr.set_ylim(0.3, 12.0)
    axr.legend(loc="upper right", fontsize=8.0)
    _panel_tag(axl, "(a)")
    _panel_tag(axr, "(b)")
    fig.suptitle("Oxidation-Enhanced and Oxidation-Retarded Diffusion",
                 fontsize=13.5, y=1.01)
    fig.tight_layout()
    _save(fig, path)


def fig_orientation_and_consumption(path):
    """
    Fig 11 -- Two consequences of the interface being a reaction site rather
    than a coating.

    Left: growth on the three orientations eq 6.20 covers. The spread is
    largest early, while the interface reaction is rate limiting, and closes
    as the oxide thickens and diffusion through it takes over, because only
    B/A carries the orientation.

    Right: where the silicon goes. Oxidation consumes substrate, so 44
    percent of the final film sits below the original surface. The shaded
    band is the silicon eaten, which is what sets step height at a mask edge
    and how much of a doped layer is swallowed.
    """
    fig, (axl, axr) = plt.subplots(1, 2, figsize=(9.9, 4.3))

    t = np.linspace(0.0, 300.0, 400)
    for orient, shade, ls in (("111", "#08519c", "-"),
                              ("110", "#7b3294", "--"),
                              ("100", "#d95f02", "-")):
        B, BA, A = rate_constants(1000.0, "dry", orientation=orient)
        axl.plot(t, dg_thickness_analytic(t, B, A) / A_TO_UM, color=shade,
                 lw=2, ls=ls, label=f"({orient})   B/A = {BA:.4g} µm/min")
    axl.set_xlabel("Oxidation Time  (min)")
    axl.set_ylabel("Oxide Thickness  (Å)")
    axl.set_title("Crystal Orientation, Dry 1000 °C")
    axl.legend(loc="upper left")
    B1, BA1, _ = rate_constants(1000.0, "dry", orientation="111")
    _, BA0, _ = rate_constants(1000.0, "dry", orientation="100")
    axl.text(0.97, 0.06,
             f"eq 6.20:  $(B/A)_{{111}}$ = 1.68 $(B/A)_{{100}}$\n"
             f"ratio here {BA1 / BA0:.2f}",
             transform=axl.transAxes, ha="right", va="bottom", fontsize=8.2,
             bbox=dict(boxstyle="round", fc="white", alpha=0.85))

    x_ox = np.linspace(0.0, 1.0, 200)
    eaten, above = silicon_consumed_um(x_ox)
    axr.fill_between(x_ox * 1e3, 0.0, -eaten * 1e3, color="#cfe3f5",
                     label="Silicon consumed")
    axr.fill_between(x_ox * 1e3, 0.0, above * 1e3, color="#f5dfc9",
                     label="Oxide above original surface")
    axr.plot(x_ox * 1e3, -eaten * 1e3, color="#08519c", lw=1.6)
    axr.plot(x_ox * 1e3, above * 1e3, color="#d95f02", lw=1.6)
    axr.axhline(0.0, color="0.2", lw=1.2)
    axr.text(0.97, 0.93,
             f"{SI_CONSUMED_FRACTION:.0%} below, "
             f"{1 - SI_CONSUMED_FRACTION:.0%} above\n"
             "(2.2× volume expansion, ICF chapter 6)",
             transform=axr.transAxes, ha="right", va="top", fontsize=8.2,
             bbox=dict(boxstyle="round", fc="white", alpha=0.85))
    axr.text(0.30, 0.50, "Original silicon surface",
             transform=axr.transAxes, fontsize=8.2, color="0.25",
             va="bottom",
             bbox=dict(boxstyle="round,pad=0.22", fc="white", alpha=0.8,
                       ec="none"))
    axr.set_xlabel("Oxide Grown  (nm)")
    axr.set_ylabel("Position vs Original Surface  (nm)")
    axr.set_title("Where the Silicon Goes")
    axr.legend(loc="lower left", fontsize=8.5)
    _panel_tag(axl, "(a)")
    _panel_tag(axr, "(b)")
    fig.suptitle("Orientation Dependence and Substrate Consumption",
                 fontsize=13.5, y=1.01)
    fig.tight_layout()
    _save(fig, path)


# ----------------------------------------------------------------------------
# Section 9 -- Main Report
# ----------------------------------------------------------------------------

def main(outdir="."):
    line = "-" * 72
    print(line)
    print("EXTENDED DEAL-GROVE THERMAL OXIDATION MODEL -- ANALYSIS REPORT")
    print(line)

    # Define one nominal process and reuse it throughout the report.
    # Nominal process: wet, 1000 C, (100), 1 atm, 150 min soak
    temp_c, env, soak = 1000.0, "wet", 150.0
    B, BA, A = rate_constants(temp_c, env)
    print(f"\n[1] Nominal conditions: {env} O2/H2O, {temp_c:.0f} degC, "
          f"(100), 1 atm, {soak:.0f} min soak")
    print(f"    B = {B:.4g} um^2/min | B/A = {BA:.4g} um/min | "
          f"A = {A:.3f} um | transition time A^2/4B = {A**2/4/B:.1f} min")
    x_nom = dg_thickness_analytic(soak, B, A)
    print(f"    Closed-form final thickness: {x_nom:.4f} um "
          f"({x_nom / A_TO_UM:.0f} A)")

    print("\n[2] Self-tests (numerics + physics sanity):")
    run_self_tests()

    print("[3] Inverse (recipe) solver:")
    t_req = dg_time_for_thickness(0.300, B, A)
    print(f"    Wet {temp_c:.0f} degC, target 3000 A  ->  soak "
          f"{t_req:.1f} min (analytic)")
    t_thin = time_for_thickness_numeric(150.0 * A_TO_UM, 900.0, "dry")
    t_thin_dg = dg_time_for_thickness(150.0 * A_TO_UM,
                                      *rate_constants(900.0, "dry")[::2])
    print(f"    Dry 900 degC, target 150 A   ->  {t_thin:.1f} min with "
          f"Massoud vs {t_thin_dg:.1f} min pure DG "
          f"(DG overestimates time {t_thin_dg / t_thin:.1f}x)")

    print("\n[4] Full furnace recipe (push/ramp/soak/anneal/ramp-down/pull):")
    res = simulate_recipe(default_recipe(soak_min=soak, soak_temp_c=temp_c))
    for seg, g, d in zip(res["segments"], res["seg_growth_um"],
                         res["seg_dt_cm2"]):
        print(f"    {seg.name:<10s} {seg.duration_min:6.0f} min  "
              f"{seg.temp_start_c:5.0f}->{seg.temp_end_c:<5.0f} degC  "
              f"{seg.ambient:<6s}  growth {g * 1e3:7.2f} nm   "
              f"Dt {d:.2e} cm^2")
    print(f"    Recipe final thickness: {res['final_um']:.4f} um vs "
          f"soak-only {x_nom:.4f} um "
          f"(ramp steps add {(res['final_um'] - x_nom) * 1e4:+.0f} A)")
    eaten, proud = silicon_consumed_um(res["final_um"])
    print(f"    Silicon consumed: {eaten * 1e3:.0f} nm eaten, "
          f"{proud * 1e3:.0f} nm standing above the original surface "
          f"({SI_CONSUMED_FRACTION:.0%} / {1 - SI_CONSUMED_FRACTION:.0%} "
          f"split, ICF chapter 6)")
    dt = res["dt_total_cm2"]
    soak_dt = res["seg_dt_cm2"][2]
    print(f"    Boron thermal budget: Dt = {dt:.3e} cm^2, "
          f"sqrt(Dt) = {np.sqrt(dt) * 1e7:.0f} nm "
          f"(soak alone: {100 * soak_dt / dt:.0f}%; ramps/anneal add "
          f"{100 * (1 - soak_dt / dt):.0f}% with little growth)")

    print("\n[5] Monte Carlo process capability (n = 20,000, spec +/-2%):")
    # Three thicknesses appear above and they answer different questions.
    # The capability analysis uses the recipe one, because that is the wafer
    # that leaves the furnace.
    x_soak_only = float(dg_thickness_analytic(soak, B, A))
    x_soak_native = float(dg_thickness_analytic(
        soak, B, A, x_init_um=VariationModel().native_mean_a * A_TO_UM))
    print(f"    Nominal thickness depends on what is counted: "
          f"{x_soak_only / A_TO_UM:.0f} A for the bare-wafer soak alone, "
          f"{x_soak_native / A_TO_UM:.0f} A adding a "
          f"{VariationModel().native_mean_a:.0f} A native oxide, "
          f"{res['final_um'] / A_TO_UM:.0f} A for the full recipe. The spec "
          f"is set on the last of these.")
    scenarios = [
        ("Baseline tool", VariationModel(), 1),
        ("+ Pressure feed-forward", VariationModel(sigma_pressure_frac=0.001), 2),
        ("+ Tight T control (0.5 degC)", VariationModel(sigma_temp_c=0.5,
                                                    sigma_pressure_frac=0.001), 3),
    ]
    target = res["final_um"]
    mc_runs = []
    for name, var, seed in scenarios:
        s = recipe_monte_carlo(20000, soak, temp_c, variation=var, seed=seed)
        cap = capability(s, target)
        mc_runs.append((name, s / A_TO_UM, cap))
        print(f"    {name:<30s} mean {cap['mean'] / A_TO_UM:7.0f} A  "
              f"sigma {cap['sigma'] / A_TO_UM:5.1f} A  "
              f"Cp {cap['cp']:.2f}  Cpk {cap['cpk']:.2f}  "
              f"est. {cap['ppm_normal']:7.0f} ppm OOS")

    print("\n[6] Sensitivity (thickness shift per +1-sigma input move):")
    _, deltas = sensitivity_tornado(soak, temp_c, env,
                                    variation=scenarios[0][1])
    for k, v in sorted(deltas.items(), key=lambda kv: -abs(kv[1])):
        print(f"    {k:<24s} {v:+7.1f} A")

    print("\n[7] Writing figures...")
    os.makedirs(outdir, exist_ok=True)
    fig_arrhenius(f"{outdir}/fig01_arrhenius_rate_constants.png")
    fig_kinetics_validation(f"{outdir}/fig02_kinetics_and_validation.png")
    fig_thin_oxide(f"{outdir}/fig03_thin_oxide_massoud.png")
    fig_recipe(f"{outdir}/fig04_furnace_recipe.png", res)
    fig_monte_carlo(f"{outdir}/fig05_monte_carlo_cpk.png",
                    mc_runs, target / A_TO_UM)
    fig_tornado(f"{outdir}/fig06_sensitivity_tornado.png", deltas)
    fig_design_chart(f"{outdir}/fig07_design_chart.png")
    fig_recipe_design_map(f"{outdir}/fig08_recipe_design_map.png")
    fig_cpk_vs_control(f"{outdir}/fig09_cpk_vs_temperature_control.png",
                       soak, temp_c, env, target)
    fig_oed(f"{outdir}/fig10_oxidation_enhanced_diffusion.png")
    fig_orientation_and_consumption(
        f"{outdir}/fig11_orientation_and_consumption.png")
    print("    11 figures saved.")
    print(line)

if __name__ == "__main__":
    main(outdir=str(ROOT / "build" / "legacy_figures"))
