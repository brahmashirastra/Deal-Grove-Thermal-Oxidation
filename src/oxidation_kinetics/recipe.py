"""Non-isothermal furnace recipes (v1 Section 4, moved unchanged in O1)."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp

from .constants import C_TO_K, K_B
from .kinetics import *  # noqa: F401,F403
from .thin import *  # noqa: F401,F403

# ----------------------------------------------------------------------------
# Section 4 -- Non-Isothermal Furnace Recipes
# ----------------------------------------------------------------------------

@dataclass(frozen=True)
class Segment:
    """
    One furnace recipe segment with a linear temperature ramp and an ambient.

    A real oxide is grown through a sequence of steps at different temperatures.
    Each step is one Segment, defined by a start and end temperature, a duration,
    and an ambient (dry or wet).
    """
    name        : str
    duration_min: float
    temp_start_c: float
    temp_end_c  : float
    ambient     : str    # 'inert', 'dry', or 'wet'

def default_recipe(soak_min=150.0, soak_temp_c=1000.0):
    """
    A representative atmospheric-furnace wet-oxidation recipe.

    push     : load wafers into cooler furnace (no oxidation yet)
    ramp up  : heat to soak temperature under dry O2 (thin base oxide forms)
    wet soak : main oxidation step in steam
    N2 anneal: densify the oxide in inert N2 (no further growth)
    ramp down: cool furnace (inert)
    pull     : unload wafers
    """
    return [
        Segment("push",      10.0,  800.0,  800.0, "inert"),
        Segment("ramp up",   20.0,  800.0, soak_temp_c, "dry"),
        Segment("wet soak",  soak_min, soak_temp_c, soak_temp_c, "wet"),
        Segment("N2 anneal", 10.0, soak_temp_c, soak_temp_c, "inert"),
        Segment("ramp down", 40.0, soak_temp_c, 800.0, "inert"),
        Segment("pull",      10.0,  800.0,  800.0, "inert"),
    ]

def simulate_recipe(segments, orientation="100", pressure_atm=1.0, x_init_um=0.0,
                    use_massoud=True, pts_per_segment=150):
    """
    Integrate the oxide growth over a multi-segment furnace recipe.
    The oxide thickness x is the state variable, so it carries correctly
    from one segment to the next (across ambient changes).

    Returns dict with t, x, temp_c arrays, per-segment growth and Dt,
    and segment boundaries for plotting.
    """
    # Initialize arrays to hold the time, thickness, temperature, and segment boundaries.
    t_all = [np.array([0.0])]
    x_all = [np.array([x_init_um])]
    T_all = [np.array([segments[0].temp_start_c])]
    seg_growth, seg_dt_cm2, boundaries = [], [], [0.0]

    t0, x0 = 0.0, x_init_um
    for seg in segments:
        # Local time array for this segment, and the corresponding linear temperature ramp.
        tt = np.linspace(0.0, seg.duration_min, pts_per_segment)
        Tc = seg.temp_start_c + (seg.temp_end_c - seg.temp_start_c) * (
            tt / seg.duration_min)

        if seg.ambient.lower() == "inert":
            # No oxidant, no growth. The oxide thickness remains constant.
            xx = np.full_like(tt, x0)
        else:
            # Growing segment: integrate the ODE, but temperature changes with time, so
            # rhs uses t unlike the isothermal case.
            def rhs(t_loc, y, seg=seg):
                T_loc = seg.temp_start_c + (seg.temp_end_c - seg.temp_start_c) * (
                    t_loc / seg.duration_min)
                B, _, A = rate_constants(T_loc, seg.ambient, orientation, pressure_atm)
                rate = B / (2.0 * y[0] + A)
                if use_massoud and seg.ambient.lower() == "dry":
                    rate += massoud_delta_rate(y[0], T_loc, orientation)
                return [rate]

            # Start segment from the current thickness x0, integrate over the segment duration.
            sol = solve_ivp(rhs, (0.0, seg.duration_min), [x0], t_eval=tt,
                            method="RK45", rtol=1e-8, atol=1e-12,
                            max_step=max(seg.duration_min / 100.0, 1e-3))
            if not sol.success:
                raise RuntimeError(f"ODE solver failed in segment {seg.name}: {sol.message}")
            xx = sol.y[0]

        # Boron diffusion: integrate D(t) over the segment to get the diffusion length squared.
        # This runs even for inert steps because boron diffusion occurs regardless of the ambient.
        # D in cm^2/s, tt in min, so multiply by 60 to convert to seconds for the integral.
        D = BORON["D0_cm2_s"] * np.exp(-BORON["Ea_eV"] / (K_B * (Tc + C_TO_K)))
        seg_dt_cm2.append(np.trapezoid(D, tt * 60.0))

        seg_growth.append(xx[-1] - x0)  # Growth in this segment
        # Append everything except the first point to avoid duplicates at segment boundaries.
        t_all.append(t0 + tt[1:])
        x_all.append(xx[1:])
        T_all.append(Tc[1:])
        t0 += seg.duration_min          # Advance running time
        x0 = xx[-1]                     # Hand final thickness to next segment
        boundaries.append(t0)           # Segment edge, for plotting

    # Stitch all segments into single arrays for output.
    return {
        "t"            : np.concatenate(t_all),
        "x"            : np.concatenate(x_all),
        "temp_c"       : np.concatenate(T_all),
        "segments"     : segments,
        "seg_growth_um": seg_growth,             # Per-segment oxide grown
        "seg_dt_cm2"   : seg_dt_cm2,             # Per-segment thermal budget
        "boundaries"   : boundaries,
        "final_um"     : x0,                     # Final oxide thickness
        "dt_total_cm2" : float(sum(seg_dt_cm2)), # Total boron thermal budget
    }
