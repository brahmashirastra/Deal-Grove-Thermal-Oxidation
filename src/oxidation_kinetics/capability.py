"""Monte Carlo variability and process capability (v1 Section 5, moved unchanged in O1)."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.stats import norm

from .kinetics import *  # noqa: F401,F403
from .recipe import *  # noqa: F401,F403
from .thin import *  # noqa: F401,F403

# ----------------------------------------------------------------------------
# Section 5 -- Monte Carlo Variability and Process Capability
# ----------------------------------------------------------------------------

# O7 (C-24): every Cpk carries the scenario it describes. A whole-recipe number and an isothermal-soak number
# describe different processes and are never quoted under one label.
SCENARIOS = ("A_whole_recipe", "B_isothermal_soak")


class ScenarioSamples(np.ndarray):
    """Monte Carlo thickness samples (um) that remember their scenario label; behaves as a plain ndarray."""

    def __new__(cls, values, scenario):
        if scenario not in SCENARIOS:
            raise ValueError(f"unknown scenario {scenario!r}; registered: {', '.join(SCENARIOS)}")
        obj = np.asarray(values, dtype=float).view(cls)
        obj.scenario = scenario
        return obj

    def __array_finalize__(self, obj):
        self.scenario = getattr(obj, "scenario", None)


def _generator(rng, seed):
    """O7: the sampler takes an explicit numpy Generator; v1 `seed` builds one locally (never a global seed)."""
    if rng is not None:
        if not isinstance(rng, np.random.Generator):
            raise TypeError("rng must be a numpy.random.Generator (no global seeding)")
        return rng
    return np.random.default_rng(seed)


def _check_inputs(n, variation):
    if int(n) < 1:
        raise ValueError(f"n must be >= 1, got {n}")
    for name in ("sigma_temp_c", "sigma_time_min", "sigma_pressure_frac", "native_sigma_a", "sigma_ramp_min"):
        if getattr(variation, name) < 0:
            raise ValueError(f"{name} must be >= 0, got {getattr(variation, name)}")

@dataclass(frozen=True)
class VariationModel:
    """
    1-sigma tool-level variation model for an atmospheric oxidation furnace.

    These are probable ranges of variation in the furnace's temperature, duration,
    and pressure. Each is a 1-sigma standard deviation. The Monte Carlo perturbs
    all of them simultaneously to simulate the combined effect of tool-level variation
    on the final oxide thickness.
    """
    sigma_temp_c       : float = 1.5    # Furnace controller / zone error
    sigma_time_min     : float = 0.5    # Automation and push/pull jitter
    sigma_pressure_frac: float = 0.01   # Barometric swing
    native_mean_a      : float = 15.0   # Native oxide on incoming wafers, angstrom
    native_sigma_a     : float = 5.0    # Wafer-to-wafer variation of native oxide
    # A systematic offset rather than scatter: a furnace whose thermocouple
    # reads low
    # runs every wafer at the wrong temperature. Zero by default, so the
    # baseline result is unchanged. Setting it is what lets Cpk fall below Cp,
    # since a centred process has nothing for Cpk to catch.
    bias_temp_c        : float = 0.0
    # Ramp duration jitter. The dry ramp seeds about 100 A before the steam
    # is turned on, so a longer ramp starts the soak from a thicker film.
    # Included for completeness of the variance budget; the tornado shows it
    # is the smallest term.
    sigma_ramp_min     : float = 1.0

def monte_carlo(n, soak_min, temp_c, environment, orientation="100",
                pressure_atm=1.0, variation: VariationModel = VariationModel(),
                seed=42, rng=None):
    """
    Vectorized Monte Carlo over an isothermal soak, using the closed form.

    Draw n random values for each input at once and push all n through the
    vectorized closed-form solution in a single call, which is much faster
    than looping n times.

    This samples the soak alone, from a native oxide. The report's capability
    analysis uses recipe_monte_carlo instead, which starts the soak from the
    oxide the dry ramp actually leaves and so describes the same process the
    recipe section does. The two differ by about 22 A. This one is kept
    because it isolates the soak, and self-test 14 uses the difference.

    Ramp duration is not sampled here, since there is no ramp in an
    isothermal soak.

    Scenario B (`B_isothermal_soak`, O7): the samples carry that label.
    """
    _check_inputs(n, variation)
    rng = _generator(rng, seed)  # explicit Generator, or one seeded locally from `seed`
    # Draw n samples of each varying input from a normal distribution. The
    # temperature bias shifts every draw together, so it moves the mean
    # without widening the distribution: Cp is untouched, Cpk falls.
    T = rng.normal(temp_c + variation.bias_temp_c,
                   variation.sigma_temp_c, n)
    t = rng.normal(soak_min, variation.sigma_time_min, n)
    P = pressure_atm * rng.normal(1.0, variation.sigma_pressure_frac, n)
    # Native oxide can't be negative, clip at 0. Convert angstrom to um.
    xi = np.clip(rng.normal(variation.native_mean_a,
                            variation.native_sigma_a, n), 0.0, None) * A_TO_UM
    # rate_constants and dg_thickness_analytic are vectorized, so T and P being
    # length-n arrays yields length-n B, A, and finally length-n thicknesses.
    B, _, A = rate_constants(T, environment, orientation, P)
    return ScenarioSamples(dg_thickness_analytic(t, B, A, x_init_um=xi), "B_isothermal_soak")


def _need_segments(segments):
    """O2: no recipe lives in code, so the pre-soak helpers need the recipe's segments passed in."""
    if segments is None:
        raise ValueError("segments required (O2: no recipe in code); e.g. "
                         "recipe_segments(load_recipe('examples/example_wet_1000C.yaml'))")
    return segments

def presoak_oxide_um(soak_temp_c, segments=None, orientation="100",
                     pressure_atm=1.0, x_init_um=0.0, n_temp=9):
    """
    Oxide already on the wafer when the wet soak begins, against soak
    temperature, as an interpolating function.

    Everything before the soak in the example recipe is a push in inert
    ambient, which grows nothing, and a dry ramp that ends at the soak
    temperature, which grows about 100 A. That ramp contribution is
    deterministic once the soak temperature is fixed, so it can be tabulated
    on a small grid and interpolated rather than integrated per sample. This
    is what lets the Monte Carlo run the whole recipe at closed-form speed.

    Returns a callable mapping soak temperature in C to pre-soak oxide in um.
    """
    segs = _need_segments(segments)
    pre = [s for s in segs if s.ambient.lower() != "wet"]  # noqa: F841  (v1 line kept unchanged in O1)
    # Keep only the segments that run before the first wet step.
    lead = []
    for s in segs:
        if s.ambient.lower() == "wet":
            break
        lead.append(s)

    lo, hi = float(soak_temp_c) - 8.0, float(soak_temp_c) + 8.0
    grid = np.linspace(lo, hi, n_temp)
    vals = np.empty_like(grid)
    for i, T in enumerate(grid):
        rebuilt = [Segment(s.name, s.duration_min,
                           s.temp_start_c,
                           T if s.temp_end_c != s.temp_start_c else s.temp_end_c,
                           s.ambient) for s in lead]
        vals[i] = simulate_recipe(rebuilt, orientation=orientation,
                                  pressure_atm=pressure_atm,
                                  x_init_um=x_init_um)["final_um"]

    def f(temp_c):
        return np.interp(np.asarray(temp_c, dtype=float), grid, vals)

    return f


def presoak_ramp_sensitivity_um_per_min(soak_temp_c, segments=None,
                                        orientation="100",
                                        pressure_atm=1.0):
    """
    How much pre-soak oxide one extra minute of dry ramp is worth, um/min.

    The ramp contribution is close to linear in its duration over the small
    excursions a furnace actually shows, so one slope is enough and the
    Monte Carlo does not need a second interpolation axis.
    """
    segs = _need_segments(segments)
    lead = []
    for s in segs:
        if s.ambient.lower() == "wet":
            break
        lead.append(s)
    ramp_i = max(range(len(lead)), key=lambda i: lead[i].duration_min
                 if lead[i].ambient.lower() != "inert" else -1.0)

    def presoak(delta):
        rebuilt = list(lead)
        r = rebuilt[ramp_i]
        rebuilt[ramp_i] = Segment(r.name, r.duration_min + delta,
                                  r.temp_start_c, r.temp_end_c, r.ambient)
        return simulate_recipe(rebuilt, orientation=orientation,
                               pressure_atm=pressure_atm)["final_um"]

    h = 1.0
    return (presoak(h) - presoak(-h)) / (2.0 * h)


def recipe_monte_carlo(n, soak_min, temp_c, orientation="100",
                       pressure_atm=1.0,
                       variation: VariationModel = VariationModel(),
                       seed=42, segments=None, rng=None):
    """
    Monte Carlo over the whole recipe rather than the soak alone.

    `monte_carlo` pushes samples through an isothermal soak from a native
    oxide. That understates the process the recipe section models, which also
    carries a dry ramp seeding about 100 A before the steam is turned on. The
    two therefore describe different processes and land about 25 A apart,
    which is a sixth of the spec half width.

    This version keeps the closed form for the wet soak, which is where the
    time and pressure variation acts, and starts it from the pre-soak
    thickness the ramp actually leaves, interpolated against the sampled
    temperature. The inert segments grow nothing, so nothing is lost.

    Pressure is applied to the soak but not to the ramp. A one percent
    barometric swing moves the roughly 100 A ramp oxide by under 2 A, against
    45 A on the soak, so the omission is smaller than the grid this model is
    plotted on. Stated rather than hidden.

    Scenario A (`A_whole_recipe`, O7): the samples carry that label.
    """
    _check_inputs(n, variation)
    rng = _generator(rng, seed)
    T = rng.normal(temp_c + variation.bias_temp_c,
                   variation.sigma_temp_c, n)
    t = rng.normal(soak_min, variation.sigma_time_min, n)
    P = pressure_atm * rng.normal(1.0, variation.sigma_pressure_frac, n)
    native = np.clip(rng.normal(variation.native_mean_a,
                                variation.native_sigma_a, n),
                     0.0, None) * A_TO_UM
    d_ramp = rng.normal(0.0, variation.sigma_ramp_min, n)

    pre = presoak_oxide_um(temp_c, segments=segments,
                           orientation=orientation,
                           pressure_atm=pressure_atm)
    slope = presoak_ramp_sensitivity_um_per_min(
        temp_c, segments=segments, orientation=orientation,
        pressure_atm=pressure_atm)
    # Each wafer enters the ramp with its own native oxide, so the pre-soak
    # curve is offset by it. The ramp adds far more than the native layer, so
    # treating the two as additive is accurate to well under an angstrom.
    x_start = np.maximum(pre(T) + slope * d_ramp + native, 0.0)

    B, _, A = rate_constants(T, "wet", orientation, P)
    return ScenarioSamples(dg_thickness_analytic(t, B, A, x_init_um=x_start), "A_whole_recipe")


def capability(samples_um, target_um, tol_frac=0.02, scenario=None):
    """
    Cp, Cpk, and out-of-spec estimate against target +/- tol_frac.

    Process capability estimates the ability of a process to produce output
    within specification limits. Cp measures spread relative to the spec width,
    while Cpk measures how centered the process is within the spec.
    Cpk >= 1.33 is generally taken as capable, >= 1.67 for critical steps (common industry values, design choice).

    O7 (C-24): the result carries `scenario`, taken from the samples (monte_carlo / recipe_monte_carlo label them)
    or given explicitly; samples with no scenario are refused rather than returned as an unlabelled Cpk.
    """
    label = getattr(samples_um, "scenario", None)
    if scenario is not None and label is not None and scenario != label:
        raise ValueError(f"samples are {label!r}, not {scenario!r}")
    scenario = scenario or label
    if scenario not in SCENARIOS:
        raise ValueError(f"capability needs a scenario label ({', '.join(SCENARIOS)}); refusing an unlabelled Cpk")
    if not tol_frac > 0:
        raise ValueError(f"tol_frac must be > 0, got {tol_frac}")
    samples_um = np.asarray(samples_um, dtype=float)
    # Lower/upper spec limits (+/- 2% of target).
    lsl, usl = target_um * (1 - tol_frac), target_um * (1 + tol_frac)
    mu, s = float(np.mean(samples_um)), float(np.std(samples_um, ddof=1))   # Sample mean and standard deviation
    n_out = int(np.sum((samples_um < lsl) | (samples_um > usl)))            # Count of out-of-spec samples
    if s == 0.0:    # Degenerate zero-variance input (guard)
        inside = lsl <= mu <= usl
        val = float("inf") if inside else 0.0
        return {"lsl": lsl, "usl": usl, "mean": mu, "sigma": 0.0,
                "cp": val, "cpk": val, "scenario": scenario,
                "ppm_normal": 0.0 if inside else 1e6,
                "ppm_observed": 1e6 * n_out / samples_um.size}
    cp = (usl - lsl) / (6.0 * s)                # Spec width / 6-sigma spread
    cpk = min(usl - mu, mu - lsl) / (3.0 * s)   # Distance to nearest limit / 3-sigma
    # Predicted out-of-spec parts-per-million assuming a normal distribution:
    # area of both tails beyond the spec limits.
    ppm_normal = 1e6 * (norm.cdf((lsl - mu) / s) + norm.sf((usl - mu) / s))
    return {"lsl": lsl, "usl": usl, "mean": mu, "sigma": s,
            "cp": cp, "cpk": cpk, "scenario": scenario, "ppm_normal": ppm_normal,
            "ppm_observed": 1e6 * n_out / samples_um.size}   # Observed ppm out-of-spec from the actual samples
