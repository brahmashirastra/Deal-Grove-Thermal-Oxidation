"""Plot functions for the notebooks (examples/notebooks/) and for quick looks: each takes plain slider values and
returns a matplotlib Figure. Needs the `plot` or `interactive` extra; matplotlib is imported inside each function, so
importing this module costs nothing and the rest of the package never needs matplotlib.

Every number drawn comes from the package with the named parameter set shown in the figure. A combination the package
refuses (for example a Massoud set above 1000 C) returns a figure that states the refusal instead of raising, so a
slider can be dragged anywhere.

    from oxidation_kinetics import interactive
    interactive.growth_curve(temp_c=900.0, ambient="dry", thin_set="massoud_1985").savefig("growth.png")
"""
from __future__ import annotations

import copy
import warnings

import numpy as np

from . import examples
from .capability import VariationModel, capability, monte_carlo, recipe_monte_carlo
from .errors import ExtrapolationWarning, RefusalError
from .kinetics import A_TO_UM, dg_thickness_analytic, rate_constants
from .parameter_sets import REGISTRY
from .recipe_io import load_recipe, recipe_segments, run_recipe
from .thin import THIN_SETS, dry_dg_set_for, massoud_delta_rate, simulate_isothermal

# Same values as STYLE / PALETTE in scripts/make_figures.py (tests/test_interactive.py keeps them equal).
STYLE = {
    "figure.figsize": (7.0, 4.3), "figure.dpi": 110, "savefig.dpi": 160, "savefig.bbox": "tight",
    "font.family": "DejaVu Sans", "font.size": 10, "axes.titlesize": 11, "axes.titleweight": "semibold",
    "axes.titlelocation": "left", "axes.labelsize": 10, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": "#d9d9d9", "grid.linewidth": 0.6, "grid.alpha": 1.0,
    "legend.frameon": False, "legend.fontsize": 9, "lines.linewidth": 1.8, "lines.markersize": 5,
    "xtick.labelsize": 9, "ytick.labelsize": 9,
}
PALETTE = ["#1f5fa8", "#d1495b", "#2a9d8f", "#e9a03b", "#6c4f9e", "#5c5c5c"]
SET_COLOR = {"icf": PALETTE[0], "pdg2000": PALETTE[1], "pdg2000_h2o": PALETTE[1], "pdg2000_wet_o2": PALETTE[3],
             "massoud_1985": PALETTE[2], "massoud_1985_fit": PALETTE[4], "icf_massoud": PALETTE[0], "none": PALETTE[5]}
EXAMPLE_RECIPE = "example_wet_1000C.yaml"
AMBIENT_TINT = {"inert": "#ececec", "dry": "#fbe7c6", "wet": "#d6e4f2"}
REFUSED = (RefusalError, ValueError)


def _figure(nrows=1, ncols=1, figsize=None):
    """A Figure not registered with pyplot (no global state; notebooks display the returned object)."""
    import logging

    import matplotlib
    from matplotlib.figure import Figure

    logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)   # DejaVu has no semibold; 700 is used
    with matplotlib.rc_context(STYLE):
        fig = Figure(figsize=figsize or STYLE["figure.figsize"], dpi=STYLE["figure.dpi"])
        axes = fig.subplots(nrows, ncols, squeeze=False)
    return fig, axes


def _styled(fn):
    """Run a plot function inside the shared style so later calls (labels, legends) pick it up too."""
    def wrapper(*args, **kwargs):
        import matplotlib
        with matplotlib.rc_context(STYLE):
            return fn(*args, **kwargs)
    wrapper.__name__, wrapper.__doc__ = fn.__name__, fn.__doc__
    return wrapper


def refusal_figure(message: str):
    """A figure that states why the package refused the combination (used instead of raising)."""
    fig, ax = _figure(figsize=(7.0, 2.2))
    ax = ax[0, 0]
    ax.axis("off")
    ax.text(0.0, 0.9, "Refused by the package", fontsize=11, fontweight="semibold", va="top", transform=ax.transAxes)
    ax.text(0.0, 0.62, _wrap(message), fontsize=9, va="top", transform=ax.transAxes)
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
    used = thin_set if ambient == "dry" else "none (wet)"
    ax.plot(t, x * 1e3, color=SET_COLOR.get(thin_set if ambient == "dry" else dg_set, PALETTE[0]),
            label=f"thin set {used}, {ambient} set {dg_set}")
    if ambient == "dry" and thin_set != "none":
        ax.plot(t_r, x_r * 1e3, color=PALETTE[5], ls="--", label=f"Deal-Grove only (none, {dg_set})")
    _wet_note(ax, ambient, temp_c, dg_set)
    ax.set_xlabel("Oxidation time (min)")
    ax.set_ylabel("Oxide thickness (nm)")
    ax.set_title(f"{ambient} oxidation at {float(temp_c):g} °C, ({orientation}): {x[-1] * 1e3:.2f} nm at "
                 f"{float(minutes):g} min")
    ax.legend(loc="upper left")
    fig.tight_layout()
    return fig


def _wet_note(ax, ambient, temp_c, dg_set):
    lo = REGISTRY["oxidation.dg.wet"].get(dg_set, {}).get("valid_min_c") if ambient == "wet" else None
    if lo is not None and float(temp_c) < lo:
        ax.text(0.99, 0.03, f"extrapolation: the {dg_set} wet table is used below {lo:g} °C (C-04)", ha="right",
                va="bottom", fontsize=8, color=PALETTE[1], transform=ax.transAxes)


@_styled
def compare_sets(temp_c=1000.0, ambient="dry", minutes=120.0, orientation="100"):
    """Thickness against time for every registered set of one ambient (dry: Deal-Grove sets and thin sets; wet:
    Deal-Grove sets). Sets the package refuses at these conditions are listed, not drawn."""
    if ambient not in ("dry", "wet"):
        return refusal_figure(f"ambient must be 'dry' or 'wet', got {ambient!r}")
    if ambient == "wet":
        runs = [(f"wet {s}", dict(thin_set="none", dg_set=s), s, "-") for s in REGISTRY["oxidation.dg.wet"]]
    else:
        runs = [(f"dry {s}, thin none", dict(thin_set="none", dg_set=s), s, "--") for s in REGISTRY["oxidation.dg.dry"]]
        runs += [(f"thin {s}", dict(thin_set=s), s, "-") for s in THIN_SETS if s != "none"]
    fig, ax = _figure()
    ax = ax[0, 0]
    refused = []
    for label, kw, name, ls in runs:
        try:
            t, x = simulate_isothermal(float(minutes), float(temp_c), ambient, orientation=orientation, n_pts=150,
                                       **kw)
        except REFUSED as exc:
            refused.append(f"{label}: {exc}")
            continue
        ax.plot(t, x * 1e3, color=SET_COLOR.get(name, PALETTE[5]), ls=ls, label=f"{label}: {x[-1] * 1e3:.2f} nm")
    _wet_note(ax, ambient, temp_c, "icf")
    ax.set_xlabel("Oxidation time (min)")
    ax.set_ylabel("Oxide thickness (nm)")
    ax.set_title(f"Every registered {ambient} set at {float(temp_c):g} °C, ({orientation})")
    ax.legend(loc="upper left", fontsize=8)
    if refused:
        fig.text(0.01, 0.005, _wrap("Refused: " + " | ".join(refused), 140), fontsize=6.5, color=PALETTE[5])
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
    fig, axes = _figure(1, 2, figsize=(10.0, 4.0))
    axl, axr = axes[0]
    axl.plot(t, x / A_TO_UM, color=SET_COLOR[thin_set], label=f"{thin_set}: B, B/A + C2")
    axl.plot(t, x_dg / A_TO_UM, color=PALETTE[5], ls="--", label=f"same B, B/A ({dg}) without C2")
    axl.set_xlabel("Oxidation time (min)")
    axl.set_ylabel("Oxide thickness (Å)")
    axl.set_title(f"Dry {float(temp_c):g} °C, (100)")
    axl.legend(loc="upper left")
    axr.semilogy(xs / A_TO_UM, r_dg, color=PALETTE[5], ls="--", label="B/(2x + A)")
    axr.semilogy(xs / A_TO_UM, r_c2, color=PALETTE[4], ls=":", label="C2 exp(-x/L2)")
    axr.semilogy(xs / A_TO_UM, r_dg + r_c2, color=SET_COLOR[thin_set], label="total")
    axr.set_xlabel("Oxide thickness (Å)")
    axr.set_ylabel("Growth rate (Å/min)")
    axr.set_title("Rate terms")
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
    fig, axes = _figure(2, 1, figsize=(7.0, 5.0))
    ax1, ax2 = axes[0, 0], axes[1, 0]
    t0 = 0.0
    for s in res["segments"]:
        for ax in (ax1, ax2):
            ax.axvspan(t0, t0 + s["duration_min"], color=AMBIENT_TINT[s["ambient"]], lw=0, zorder=0)
        t0 += s["duration_min"]
    ax1.plot(arr["t_min"], arr["temp_c"], color="black")
    ax1.set_ylabel("Temperature (°C)")
    ax2.plot(arr["t_min"], arr["x_um"] * 1e3, color=PALETTE[0])
    ax2.set_ylabel("Oxide thickness (nm)")
    ax2.set_xlabel("Time (min)")
    sets = res["provenance"]["parameter_sets"]
    ax1.set_title(f"Final oxide {res['final_um'] * 1e3:.1f} nm; thin set {sets['oxidation.thin']['name']}, "
                  f"wet set {sets['oxidation.dg.wet']['name']}")
    if caught or res["warnings"]:
        ax2.text(0.01, 0.95, _wrap("; ".join(res["warnings"]) or str(caught[0].message), 70), ha="left", va="top",
                 fontsize=7.5, color=PALETTE[1], transform=ax2.transAxes)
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
    fig, axes = _figure(1, 2, figsize=(10.0, 3.8))
    bins = np.linspace(-6.0, 6.0, 61)
    for ax, s, nom, tol, cap, c in ((axes[0, 0], sa, nom_a, 2.0, ca, PALETTE[0]),
                                    (axes[0, 1], sb, nom_b, 2.5, cb, PALETTE[1])):
        ax.hist(100.0 * (np.asarray(s) / nom - 1.0), bins=bins, color=c, alpha=0.5)
        for v in (-tol, tol):
            ax.axvline(v, color="black", ls="--", lw=0.9)
        ax.set_title(f"{cap['scenario']}: Cpk {cap['cpk']:.2f} (spec ±{tol:g} % of {nom:.4f} µm)", fontsize=9.5)
        ax.set_xlabel("Deviation from target (%)")
        ax.set_yticks([])
    fig.tight_layout()
    fig.capability = {"A": ca, "B": cb}
    return fig


FUNCTIONS = ("growth_curve", "compare_sets", "thin_regime", "recipe_profile", "cpk_vs_sigma")
