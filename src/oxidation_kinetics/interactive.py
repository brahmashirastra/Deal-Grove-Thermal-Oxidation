"""Plot functions for the notebooks (examples/notebooks/) and for quick looks: each takes plain slider values and
returns a matplotlib Figure. Needs the `plot` or `interactive` extra; matplotlib is imported inside each function, so
importing this module costs nothing and the rest of the package never needs matplotlib.

Every number drawn comes from the package with the named parameter set shown in the figure. A combination the package
refuses (for example a Massoud set above 1000 C) returns a figure that states the refusal instead of raising, so a
slider can be dragged anywhere.

Each function applies the shared paper style (paperstyle.py) without LaTeX, so a notebook on Colab or Binder gets the
look of the figures in docs/ with matplotlib's own Computer Modern and stays fast while a slider moves.

    from oxidation_kinetics import interactive
    interactive.growth_curve(temp_c=900.0, ambient="dry", thin_set="massoud_1985").savefig("growth.png")
"""
from __future__ import annotations

import copy
import warnings

import numpy as np

from . import examples
from . import paperstyle as ps
from .capability import VariationModel, capability, monte_carlo, recipe_monte_carlo
from .errors import ExtrapolationWarning, RefusalError
from .kinetics import A_TO_UM, dg_thickness_analytic, rate_constants
from .parameter_sets import REGISTRY
from .recipe_io import load_recipe, recipe_segments, run_recipe
from .thin import THIN_SETS, dry_dg_set_for, massoud_delta_rate, simulate_isothermal

PALETTE = ps.PALETTE
SET_COLOR = {"icf": PALETTE[0], "pdg2000": PALETTE[1], "pdg2000_h2o": PALETTE[3], "pdg2000_wet_o2": PALETTE[4],
             "massoud_1985": PALETTE[2], "massoud_1985_fit": "#7CAE00", "icf_massoud": PALETTE[0], "none": PALETTE[5]}
DASHED, DOTTED = ps.DASHES[1], ps.DASHES[3]
DEGC, UM, ANG = r"$^\circ$C", r"$\mu$m", r"$\mathrm{\AA}$"
EXAMPLE_RECIPE = "example_wet_1000C.yaml"
AMBIENT_TINT = {"inert": "#e6e6e6", "dry": ps.tint(PALETTE[1], 0.2), "wet": ps.tint(PALETTE[0], 0.2)}
REFUSED = (RefusalError, ValueError)


def _figure(nrows=1, ncols=1, figsize=None):
    """A Figure not registered with pyplot (no global state; notebooks display the returned object)."""
    from matplotlib.figure import Figure

    fig = Figure(figsize=figsize or ps.figsize(ps.ONEHALF))
    axes = fig.subplots(nrows, ncols, squeeze=False)
    return fig, axes


def _styled(fn):
    """Apply the paper style without LaTeX (notebooks, Colab and Binder have none), then run the plot function."""
    def wrapper(*args, **kwargs):
        ps.apply(usetex=False)
        return fn(*args, **kwargs)
    wrapper.__name__, wrapper.__doc__ = fn.__name__, fn.__doc__
    return wrapper


def refusal_figure(message: str):
    """A figure that states why the package refused the combination (used instead of raising)."""
    ps.apply(usetex=False)
    fig, ax = _figure(figsize=(ps.DOUBLE, 1.4))
    ax = ax[0, 0]
    ax.axis("off")
    ax.text(0.0, 0.9, "Refused by the package", fontsize=10, va="top", transform=ax.transAxes)
    ax.text(0.0, 0.62, ps.text(_wrap(message)), fontsize=8, va="top", transform=ax.transAxes)
    fig.refusal = message
    return fig


def _wrap(text, width=95):
    import textwrap
    return "\n".join(textwrap.wrap(str(text), width))


@_styled
def growth_curve(temp_c=1000.0, ambient="dry", minutes=120.0, thin_set="massoud_1985", dg_set="icf",
                 orientation="100", initial_oxide_nm=0.0):
    """Oxide thickness against time at one temperature, with the chosen thin set and Deal-Grove alone for reference.
    Wet growth has no thin term (the package applies it in dry O2 only)."""
    try:
        x0 = float(initial_oxide_nm) * 1e-3
        t, x = simulate_isothermal(float(minutes), float(temp_c), ambient, orientation=orientation, x_init_um=x0,
                                   thin_set=thin_set, dg_set=dg_set, n_pts=200)
        t_r, x_r = simulate_isothermal(float(minutes), float(temp_c), ambient, orientation=orientation,
                                       x_init_um=x0, thin_set="none", dg_set=dg_set, n_pts=200)
    except REFUSED as exc:
        return refusal_figure(exc)
    fig, ax = _figure()
    ax = ax[0, 0]
    used = ps.setname(thin_set) if ambient == "dry" else ps.setname("none") + " (wet)"
    ax.plot(t, x * 1e3, color=SET_COLOR.get(thin_set if ambient == "dry" else dg_set, PALETTE[0]),
            label=f"thin set {used}, {ambient} set {ps.setname(dg_set)}: {x[-1] * 1e3:.2f} nm")
    if ambient == "dry" and thin_set != "none":
        ax.plot(t_r, x_r * 1e3, color=PALETTE[5], ls=DASHED,
                label=f"Deal-Grove only ({ps.setname('none')}, {ps.setname(dg_set)})")
    _wet_note(ax, ambient, temp_c, dg_set)
    ax.set_xlim(0.0, float(minutes))
    ax.set_xlabel(r"Oxidation time $t$ (min)")
    ax.set_ylabel(r"Oxide thickness $x_\mathrm{ox}$ (nm)")
    ax.text(0.97, 0.05, f"{ambient}, {float(temp_c):g} " + DEGC + f", ({orientation})", transform=ax.transAxes,
            ha="right", va="bottom")
    ax.legend(loc="upper left")
    fig.tight_layout()
    return fig


def _wet_note(ax, ambient, temp_c, dg_set):
    lo = REGISTRY["oxidation.dg.wet"].get(dg_set, {}).get("valid_min_c") if ambient == "wet" else None
    if lo is not None and float(temp_c) < lo:
        ax.text(0.97, 0.14, "extrapolation: the " + ps.setname(dg_set) + f" wet table is used below {lo:g} " + DEGC
                + " (C-04)", ha="right", va="bottom", fontsize=7, color=PALETTE[1], transform=ax.transAxes)


@_styled
def compare_sets(temp_c=1000.0, ambient="dry", minutes=120.0, orientation="100"):
    """Thickness against time for every registered set of one ambient (dry: Deal-Grove sets and thin sets; wet:
    Deal-Grove sets). Sets the package refuses at these conditions are listed, not drawn."""
    if ambient not in ("dry", "wet"):
        return refusal_figure(f"ambient must be 'dry' or 'wet', got {ambient!r}")
    if ambient == "wet":
        runs = [(f"wet {s}", "wet " + ps.setname(s), dict(thin_set="none", dg_set=s), s, "-")
                for s in REGISTRY["oxidation.dg.wet"]]
    else:
        runs = [(f"dry {s}, thin none", "dry " + ps.setname(s) + ", thin " + ps.setname("none"),
                 dict(thin_set="none", dg_set=s), s, DASHED) for s in REGISTRY["oxidation.dg.dry"]]
        runs += [(f"thin {s}", "thin " + ps.setname(s), dict(thin_set=s), s, "-") for s in THIN_SETS if s != "none"]
    fig, ax = _figure()
    ax = ax[0, 0]
    refused = []
    for label, shown, kw, name, ls in runs:
        try:
            t, x = simulate_isothermal(float(minutes), float(temp_c), ambient, orientation=orientation, n_pts=150,
                                       **kw)
        except REFUSED as exc:
            refused.append(f"{label}: {exc}")
            continue
        ax.plot(t, x * 1e3, color=SET_COLOR.get(name, PALETTE[5]), ls=ls, label=f"{shown}: {x[-1] * 1e3:.2f} nm")
    _wet_note(ax, ambient, temp_c, "icf")
    ax.set_xlim(0.0, float(minutes))
    ax.set_xlabel(r"Oxidation time $t$ (min)")
    ax.set_ylabel(r"Oxide thickness $x_\mathrm{ox}$ (nm)")
    ax.text(0.97, 0.05, f"{ambient}, {float(temp_c):g} " + DEGC + f", ({orientation})", transform=ax.transAxes,
            ha="right", va="bottom")
    ax.legend(loc="upper left", fontsize=7)
    if refused:
        fig.text(0.01, 0.005, ps.text(_wrap("Refused: " + " | ".join(refused), 110)), fontsize=6)
    fig.tight_layout(rect=(0, 0.08 if refused else 0, 1, 1))
    fig.refused = refused
    return fig


@_styled
def thin_regime(temp_c=900.0, minutes=120.0, thin_set="massoud_1985", initial_oxide_nm=0.0):
    """Dry growth with and without the thin-regime term (same B, B/A), and the two rate terms against thickness."""
    try:
        if thin_set == "none":
            raise RefusalError("choose a thin set other than 'none' to see the thin-regime term")
        x0 = float(initial_oxide_nm) * 1e-3
        dg = dry_dg_set_for(thin_set)
        t, x = simulate_isothermal(float(minutes), float(temp_c), "dry", x_init_um=x0, thin_set=thin_set, n_pts=200)
        B, _, A = rate_constants(float(temp_c), "dry", dg_set=dg)
        x_dg = dg_thickness_analytic(t, B, A, x_init_um=x0)
        xs = np.linspace(x0, max(float(x[-1]), x0 + 1e-4), 200)
        r_dg = B / (2.0 * xs + A) / A_TO_UM
        r_c2 = massoud_delta_rate(xs, float(temp_c), "100") / A_TO_UM
    except REFUSED as exc:
        return refusal_figure(exc)
    fig, axes = _figure(1, 2, figsize=(ps.DOUBLE, 2.8))
    axl, axr = axes[0]
    axl.plot(t, x / A_TO_UM, color=SET_COLOR[thin_set], label=ps.setname(thin_set) + r": $B$, $B/A$ + $C_2$")
    axl.plot(t, x_dg / A_TO_UM, color=PALETTE[5], ls=DASHED,
             label=r"same $B$, $B/A$ (" + ps.setname(dg) + r") without $C_2$")
    axl.set_xlim(0.0, float(minutes))
    axl.set_xlabel(r"Oxidation time $t$ (min)")
    axl.set_ylabel(r"Oxide thickness $x_\mathrm{ox}$ (" + ANG + ")")
    axl.text(0.97, 0.05, f"dry, {float(temp_c):g} " + DEGC + ", (100)", transform=axl.transAxes, ha="right",
             va="bottom")
    axl.legend(loc="upper left")
    axr.semilogy(xs / A_TO_UM, r_dg, color=PALETTE[5], ls=DASHED, label=r"$B/(2x + A)$")
    axr.semilogy(xs / A_TO_UM, r_c2, color=PALETTE[4], ls=DOTTED, label=r"$C_2\,e^{-x/L_2}$")
    axr.semilogy(xs / A_TO_UM, r_dg + r_c2, color=SET_COLOR[thin_set], label="total")
    axr.set_xlabel(r"Oxide thickness $x$ (" + ANG + ")")
    axr.set_ylabel(r"Growth rate $dx/dt$ (" + ANG + "/min)")
    axr.legend(loc="upper right")
    fig.tight_layout()
    return fig


def example_recipe_variant(soak_temp_c=None, soak_min=None, thin_set=None) -> dict:
    """The shipped example recipe with its soak temperature (every temperature equal to the wet step's), its wet-step
    duration and its thin set replaced; None keeps the file's value."""
    raw = copy.deepcopy(load_recipe(examples.path(EXAMPLE_RECIPE)))
    wet = next(s for s in raw["steps"] if s["ambient"] == "wet")
    t_old = wet["temp"]
    for s in raw["steps"]:
        for k in ("temp", "temp_from", "temp_to"):
            if soak_temp_c is not None and s.get(k) == t_old:
                s[k] = float(soak_temp_c)
    if soak_min is not None:
        wet["duration"] = float(soak_min)
    if thin_set is not None:
        raw.setdefault("parameter_sets", {})["oxidation.thin"] = thin_set
    return raw


@_styled
def recipe_profile(soak_temp_c=None, soak_min=None, thin_set=None):
    """Temperature and oxide thickness through the example recipe, with soak temperature, soak time and thin set
    adjustable (None keeps the value in examples/example_wet_1000C.yaml)."""
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", ExtrapolationWarning)
            res = run_recipe(example_recipe_variant(soak_temp_c, soak_min, thin_set))
    except REFUSED as exc:
        return refusal_figure(exc)
    arr = res["arrays"]
    fig, axes = _figure(2, 1, figsize=(ps.ONEHALF, 3.8))
    ax1, ax2 = axes[0, 0], axes[1, 0]
    t0 = 0.0
    for s in res["segments"]:
        for ax in (ax1, ax2):
            ax.axvspan(t0, t0 + s["duration_min"], color=AMBIENT_TINT[s["ambient"]], lw=0, zorder=0)
        t0 += s["duration_min"]
    sets = res["provenance"]["parameter_sets"]
    ax1.plot(arr["t_min"], arr["temp_c"], color="black")
    ax1.set_ylabel("Temperature (" + DEGC + ")")
    ax2.plot(arr["t_min"], arr["x_um"] * 1e3, color=PALETTE[0],
             label=f"final {res['final_um'] * 1e3:.1f} nm; thin set " + ps.setname(sets["oxidation.thin"]["name"])
             + ", wet set " + ps.setname(sets["oxidation.dg.wet"]["name"]))
    ax2.set_ylabel(r"Oxide thickness $x_\mathrm{ox}$ (nm)")
    ax2.set_xlabel(r"Time $t$ (min)")
    for ax in (ax1, ax2):
        ax.set_xlim(0.0, float(arr["t_min"][-1]))
    ax2.legend(loc="lower right", fontsize=7)
    if caught or res["warnings"]:
        ax2.text(0.02, 0.95, ps.text(_wrap("; ".join(res["warnings"]) or str(caught[0].message), 70)), ha="left",
                 va="top", fontsize=7, color=PALETTE[1], transform=ax2.transAxes)
    fig.tight_layout()
    fig.result = res
    return fig


@_styled
def cpk_vs_sigma(sigma_temp_c=1.5, sigma_pressure_pct=1.0, n=5000, seed=1):
    """Monte Carlo thickness distributions for both labelled scenarios at one furnace temperature sigma: A, the whole
    example recipe against +/-2 % of its nominal; B, the isothermal soak from native oxide against +/-2.5 % of the
    bare-soak nominal. Sigmas and spec limits are assumptions (DECISIONS D-11)."""
    try:
        raw = load_recipe(examples.path(EXAMPLE_RECIPE))
        segs = recipe_segments(raw)
        soak = next(s for s in segs if s.ambient == "wet")
        var = VariationModel(sigma_temp_c=float(sigma_temp_c), sigma_pressure_frac=float(sigma_pressure_pct) / 100.0)
        nom_a = run_recipe(raw)["final_um"]
        B, _, A = rate_constants(soak.temp_start_c, "wet")
        nom_b = float(dg_thickness_analytic(soak.duration_min, B, A))
        sa = recipe_monte_carlo(int(n), soak.duration_min, soak.temp_start_c, variation=var, segments=segs,
                                rng=np.random.default_rng(int(seed)))
        sb = monte_carlo(int(n), soak.duration_min, soak.temp_start_c, "wet", variation=var,
                         rng=np.random.default_rng(int(seed) + 1))
        ca, cb = capability(sa, nom_a, 0.02), capability(sb, nom_b, 0.025)
    except REFUSED as exc:
        return refusal_figure(exc)
    fig, axes = _figure(1, 2, figsize=(ps.DOUBLE, 2.6))
    bins = np.linspace(-6.0, 6.0, 61)
    for ax, s, nom, tol, cap, c in ((axes[0, 0], sa, nom_a, 2.0, ca, PALETTE[0]),
                                    (axes[0, 1], sb, nom_b, 2.5, cb, PALETTE[1])):
        _, _, bars = ax.hist(100.0 * (np.asarray(s) / nom - 1.0), bins=bins, color=c, alpha=0.5)
        for v in (-tol, tol):
            spec = ax.axvline(v, color="black", ls=DASHED, lw=0.8)
        bars[0].set_label(ps.setname(cap["scenario"]) + r", $C_\mathrm{pk} = " + f"{cap['cpk']:.2f}$")
        spec.set_label(r"spec $\pm" + f"{tol:g}" + r"\,\%$ of " + f"{nom:.4f} " + UM)
        ax.set_xlim(bins[0], bins[-1])
        ax.set_ylim(0.0, ax.get_ylim()[1] * 1.45)
        ax.set_xlabel(r"Deviation from target ($\%$)")
        ax.set_yticks([])
        ax.tick_params(axis="y", which="both", left=False, right=False)
        ax.legend(loc="upper center", fontsize=7)
    fig.tight_layout()
    fig.capability = {"A": ca, "B": cb}
    return fig


FUNCTIONS = ("growth_curve", "compare_sets", "thin_regime", "recipe_profile", "cpk_vs_sigma")
