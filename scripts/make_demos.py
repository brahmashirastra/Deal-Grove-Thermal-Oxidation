"""Make the three animated demos in docs/figures/ (GIF, matplotlib PillowWriter; needs matplotlib and Pillow).

    python scripts/make_demos.py                  # writes docs/figures/demo_*.gif
    python scripts/make_demos.py --outdir /tmp/d  # anywhere else (CI)

Demos of the Vol I figure-and-demo plan for this repository:
  demo_recipe_growth.gif   oxide growing through examples/example_wet_1000C.yaml, with the ambient of each step
  demo_cpk_vs_sigma.gif    Cpk of both Monte Carlo scenarios as the furnace temperature sigma grows
  demo_massoud_switch.gif  dry 900 C growth with and without the Massoud C2 term as the film thickens
Every number comes from the package (same named sets as scripts/make_figures.py); seeds are fixed. The style is the
shared paper style (src/oxidation_kinetics/paperstyle.py): Computer Modern, no titles, no footnotes; the README
caption names the recipe, the sets and the assumptions.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import make_figures as mf  # noqa: E402  (palette, set colours, shared helpers; also puts src/ on the path)
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.animation import FuncAnimation, PillowWriter  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402

from oxidation_kinetics import paperstyle as ps  # noqa: E402
from oxidation_kinetics import run_recipe  # noqa: E402
from oxidation_kinetics.capability import VariationModel, capability, monte_carlo, recipe_monte_carlo  # noqa: E402
from oxidation_kinetics.kinetics import (  # noqa: E402
    A_TO_UM,
    MASSOUD,
    dg_thickness_analytic,
    rate_constants,
    silicon_consumed_um,  # noqa: E402
)
from oxidation_kinetics.thin import massoud_delta_rate, simulate_isothermal  # noqa: E402

FPS, DPI, SIZE = 12, 120, ps.figsize(ps.ONEHALF, 0.5)    # README display; each GIF stays under 1 MB
N_MC = 20000


def save(anim, fig, outdir, name):
    path = Path(outdir) / name
    anim.save(path, writer=PillowWriter(fps=FPS), dpi=DPI)
    plt.close(fig)
    return path


def demo_recipe_growth(outdir, n_frames=80):
    res = run_recipe(mf.EXAMPLE)
    t, x, temp = (np.asarray(res["arrays"][k]) for k in ("t_min", "x_um", "temp_c"))
    segs = res["segments"]
    ends = np.cumsum([s["duration_min"] for s in segs])
    frames = np.linspace(0.0, t[-1], n_frames)

    fig = plt.figure(figsize=ps.figsize(ps.ONEHALF, 0.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[3.2, 1], height_ratios=[1, 1.2])
    axT, axX, axW = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[:, 1])
    for ax in (axT, axX):
        mf.draw_ambient_bands(ax, segs, label_names=False)
        ax.set_xlim(0.0, t[-1])
    axT.plot(t, temp, color=ps.tint(mf.GREY, 0.3), lw=ps.LW)
    axX.plot(t, x * 1e3, color=ps.tint(mf.GREY, 0.3), lw=ps.LW)
    lT, = axT.plot([], [], color=mf.MAGENTA)
    lX, = axX.plot([], [], color=mf.BLUE)
    lo, hi = float(temp.min()), float(temp.max())
    axT.set_ylim(lo - 0.6 * (hi - lo), hi + 0.15 * (hi - lo))
    axX.set_ylim(0.0, 1.1e3 * float(x.max()))
    axT.set_ylabel(r"$T$ (" + mf.DEGC + ")")
    axX.set_ylabel(r"$x_\mathrm{ox}$ (nm)")
    axX.set_xlabel(r"Time $t$ (min)")
    axT.tick_params(labelbottom=False)
    banner = axT.text(0.02, 0.06, "", transform=axT.transAxes, fontsize=7, va="bottom")
    mf.frame_legend(axX, handles=[Patch(facecolor=mf.AMBIENT_TINT[a], edgecolor="none", label=mf.AMBIENT_LABEL[a])
                                  for a in ("inert", "dry", "wet")], loc="upper left", fontsize=6.5)

    eaten_f, above_f = silicon_consumed_um(res["final_um"])
    lim = 1.15e3 * max(eaten_f, above_f)
    axW.set_xlim(0, 1)
    axW.set_ylim(-lim, lim)
    axW.set_xticks([])
    axW.tick_params(axis="x", which="both", bottom=False, top=False)
    axW.axhline(0.0, color="black", lw=ps.LW_THIN, ls=mf.DASHED, zorder=4)
    axW.text(0.5, 8, "original surface", ha="center", va="bottom", fontsize=6.5, zorder=5)
    axW.set_ylabel("Position (nm)")
    si = axW.add_patch(Rectangle((0.15, -lim), 0.7, lim, color=ps.tint(mf.GREY, 0.25), lw=0))
    ox = axW.add_patch(Rectangle((0.15, 0.0), 0.7, 0.0, color=mf.BLUE, alpha=0.45, lw=0))
    lab = axW.text(0.5, -lim * 0.9, "", ha="center", fontsize=7)
    axW.text(0.5, -lim * 0.55, "Si", ha="center", fontsize=8)
    fig.tight_layout(pad=0.3, h_pad=0.3, w_pad=0.6)

    def update(k):
        tk = frames[k]
        m = t <= tk
        lT.set_data(t[m], temp[m])
        lX.set_data(t[m], x[m] * 1e3)
        i = min(int(np.searchsorted(ends, tk, side="right")), len(segs) - 1)
        s = segs[i]
        banner.set_text(ps.text(s["name"]) + ": " + mf.AMBIENT_LABEL[s["ambient"]] + ", "
                        + f"{np.interp(tk, t, temp):.0f} " + mf.DEGC)
        xk = float(np.interp(tk, t, x))
        e, a = (float(v) * 1e3 for v in silicon_consumed_um(xk))
        si.set_height(lim - e)
        ox.set_y(-e)
        ox.set_height(e + a)
        lab.set_text(f"oxide {xk * 1e3:.0f} nm")
        return lT, lX, banner, si, ox, lab

    anim = FuncAnimation(fig, update, frames=n_frames, blit=False)
    return save(anim, fig, outdir, "demo_recipe_growth.gif"), {"frames": n_frames, "final um": res["final_um"]}


def demo_cpk_vs_sigma(outdir, n_frames=60):
    _, _, segs = mf.example_recipe()
    soak = next(s for s in segs if s.ambient == "wet")
    tmin, temp = soak.duration_min, soak.temp_start_c
    nom_a = run_recipe(mf.EXAMPLE)["final_um"]
    B, _, A = rate_constants(temp, "wet")
    nom_b = float(dg_thickness_analytic(tmin, B, A))
    sigmas = np.linspace(0.1, 3.0, n_frames)
    dev_a, dev_b, cpk_a, cpk_b = [], [], [], []
    for i, st in enumerate(sigmas):
        var = VariationModel(sigma_temp_c=float(st))          # sigma_P 1 % (uncompensated)
        sa = recipe_monte_carlo(N_MC, tmin, temp, variation=var, segments=segs, rng=np.random.default_rng(4000 + i))
        sb = monte_carlo(N_MC, tmin, temp, "wet", variation=var, rng=np.random.default_rng(5000 + i))
        dev_a.append(100.0 * (np.asarray(sa) / nom_a - 1.0))
        dev_b.append(100.0 * (np.asarray(sb) / nom_b - 1.0))
        cpk_a.append(capability(sa, nom_a, 0.02)["cpk"])
        cpk_b.append(capability(sb, nom_b, 0.025)["cpk"])

    fig = plt.figure(figsize=SIZE)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.3, 1])
    axA, axB, axC = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[:, 1])
    bins = np.linspace(-6.0, 6.0, 61)
    for ax, tol, name in ((axA, 2.0, "A"), (axB, 2.5, "B")):
        for v in (-tol, tol):
            ax.axvline(v, color="black", ls=mf.DASHED, lw=ps.LW_THIN)
        ax.set_xlim(bins[0], bins[-1])
        ax.set_xticks([-4, -2, 0, 2, 4])
        ax.set_yticks([])
        ax.tick_params(axis="y", which="both", left=False, right=False)
        ax.text(0.03, 0.92, name, transform=ax.transAxes, ha="left", va="top")
    axA.tick_params(labelbottom=False)
    axB.set_xlabel(r"Deviation from target ($\%$)")
    axC.plot(sigmas, cpk_a, color=mf.BLUE, lw=ps.LW, alpha=0.4)
    axC.plot(sigmas, cpk_b, color=mf.MAGENTA, lw=ps.LW, ls=mf.DASHED, alpha=0.4)
    mA, = axC.plot([], [], "o", ms=4, color=mf.BLUE, label=ps.setname("A_whole_recipe"))
    mB, = axC.plot([], [], "s", ms=4, color=mf.MAGENTA, label=ps.setname("B_isothermal_soak"))
    axC.axhline(1.33, color=mf.GREY, ls=mf.DOTTED, lw=ps.LW)
    axC.set_xlim(0.0, 3.1)
    axC.set_ylim(0.0, 1.6)
    axC.set_xlabel(r"$\sigma_T$ (" + mf.DEGC + ")")
    axC.set_ylabel(r"$C_\mathrm{pk}$")
    mf.frame_legend(axC, loc="upper right", fontsize=6.5)
    label = axC.text(0.05, 0.05, "", transform=axC.transAxes, ha="left", va="bottom", fontsize=7)
    fig.tight_layout(pad=0.3, h_pad=0.2, w_pad=0.6)
    hists = {}

    def update(k):
        for ax, d, c in ((axA, dev_a[k], mf.BLUE), (axB, dev_b[k], mf.MAGENTA)):
            if ax in hists:
                for p in hists[ax]:
                    p.remove()
            _, _, hists[ax] = ax.hist(d, bins=bins, color=c, alpha=0.5)
            ax.set_ylim(0, N_MC * 0.2)
        mA.set_data([sigmas[k]], [cpk_a[k]])
        mB.set_data([sigmas[k]], [cpk_b[k]])
        label.set_text(r"$\sigma_T = " + f"{sigmas[k]:.2f}$ " + mf.DEGC)
        return mA, mB, label

    anim = FuncAnimation(fig, update, frames=n_frames, blit=False)
    return save(anim, fig, outdir, "demo_cpk_vs_sigma.gif"), {
        "frames": n_frames, "Cpk A at 1.5 C": float(np.interp(1.5, sigmas, cpk_a)),
        "Cpk B at 3.0 C": cpk_b[-1]}


def demo_massoud_switch(outdir, n_frames=72):
    temp, t_end = 900.0, 120.0
    t = np.linspace(0.0, t_end, 400)
    _, x_dg = simulate_isothermal(t_end, temp, "dry", thin_set="none", n_pts=t.size)
    _, x_c2 = simulate_isothermal(t_end, temp, "dry", thin_set="icf_massoud", n_pts=t.size)
    B, _, A = rate_constants(temp, "dry")                     # icf: the same B, B/A in both runs
    xs = np.linspace(0.0, 1.05 * x_c2[-1], 300)
    r_dg = B / (2.0 * xs + A) / A_TO_UM
    r_c2 = massoud_delta_rate(xs, temp, "100") / A_TO_UM
    frames = np.linspace(0.0, t_end, n_frames)

    fig, (axl, axr) = plt.subplots(1, 2, figsize=SIZE)
    axl.plot(t, x_dg / A_TO_UM, color=ps.tint(mf.GREY, 0.3), lw=ps.LW)
    axl.plot(t, x_c2 / A_TO_UM, color=ps.tint(mf.GREY, 0.3), lw=ps.LW)
    lD, = axl.plot([], [], color=mf.SET_COLOR["none"], ls=mf.DASHED, label=ps.setname("none"))
    lC, = axl.plot([], [], color=mf.SET_COLOR["icf_massoud"], label=ps.setname("icf_massoud"))
    axl.set_xlim(0.0, t_end)
    axl.set_ylim(0.0, 1.1 * x_c2[-1] / A_TO_UM)
    axl.set_xlabel(r"Time $t$ (min)")
    axl.set_ylabel(r"$x_\mathrm{ox}$ (" + mf.ANG + ")")
    mf.frame_legend(axl, loc="upper left", fontsize=6.5)
    clock = axl.text(0.95, 0.06, "", transform=axl.transAxes, ha="right", va="bottom", fontsize=7)
    axr.semilogy(xs / A_TO_UM, r_dg, color=mf.GREY, ls=mf.DASHED, label=r"$B/(2x + A)$")
    axr.semilogy(xs / A_TO_UM, r_c2, color=mf.SKY, ls=mf.DOTTED, label=r"$C_2\,e^{-x/L_2}$")
    axr.semilogy(xs / A_TO_UM, r_dg + r_c2, color=mf.BLUE, label="total")
    axr.axvline(MASSOUD["100"]["L2_um"] / A_TO_UM, color=mf.GREY, lw=ps.LW_THIN, ls=mf.DASHDOT)
    vline = axr.axvline(0.0, color="black", lw=ps.LW)
    axr.set_xlim(0.0, xs[-1] / A_TO_UM)
    axr.set_ylim(min(r_c2) * 0.05, max(r_dg + r_c2) * 1.5)
    axr.set_xlabel(r"Oxide thickness $x$ (" + mf.ANG + ")")
    axr.set_ylabel(r"$dx/dt$ (" + mf.ANG + "/min)")
    mf.frame_legend(axr, loc="lower center", bbox_to_anchor=(0.62, 0.0), fontsize=6.5)
    fig.tight_layout(pad=0.3, w_pad=0.8)

    def update(k):
        m = t <= frames[k]
        lD.set_data(t[m], x_dg[m] / A_TO_UM)
        lC.set_data(t[m], x_c2[m] / A_TO_UM)
        xk = float(np.interp(frames[k], t, x_c2))
        rd = float(B / (2.0 * xk + A))
        rc = float(massoud_delta_rate(xk, temp, "100"))
        vline.set_xdata([xk / A_TO_UM, xk / A_TO_UM])
        clock.set_text(f"$t = {frames[k]:.0f}$ min\n" + r"$C_2$ term: " + f"{100.0 * rc / (rd + rc):.0f}"
                       + r"$\,\%$ of rate")
        return lD, lC, vline, clock

    anim = FuncAnimation(fig, update, frames=n_frames, blit=False)
    return save(anim, fig, outdir, "demo_massoud_switch.gif"), {
        "frames": n_frames, "x(120 min) none A": x_dg[-1] / A_TO_UM, "x(120 min) icf_massoud A": x_c2[-1] / A_TO_UM}


DEMOS = [demo_recipe_growth, demo_cpk_vs_sigma, demo_massoud_switch]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--outdir", default=str(HERE.parent / "docs" / "figures"))
    args = ap.parse_args(argv)
    Path(args.outdir).mkdir(parents=True, exist_ok=True)
    mf.apply_style()
    for d in DEMOS:
        path, nums = d(args.outdir)
        detail = ", ".join(f"{k} {mf.g6(v)}" for k, v in nums.items())
        print(f"{path.name}: {path.stat().st_size / 1e6:.2f} MB, {detail}")


if __name__ == "__main__":
    main()
