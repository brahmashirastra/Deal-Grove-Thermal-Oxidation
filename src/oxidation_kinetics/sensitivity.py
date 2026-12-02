"""One-at-a-time sensitivity (v1 Section 6, moved unchanged in O1)."""
from __future__ import annotations

from .capability import *  # noqa: F401,F403
from .kinetics import *  # noqa: F401,F403
from .thin import *  # noqa: F401,F403

# ----------------------------------------------------------------------------
# Section 6 -- one-at-a-time sensitivity (per 1-sigma perturbation)
# ----------------------------------------------------------------------------

def sensitivity_tornado(soak_min, temp_c, environment, orientation="100",
                        pressure_atm=1.0,
                        variation: VariationModel = VariationModel(), segments=None):
    """Delta thickness (angstrom) for a +1-sigma move of each input.

    Unlike the Monte Carlo, this moves one input by its 1-sigma while holding
    the rest fixed, to rank which input has the largest effect on the final thickness.
    That ranking justifies where to spend control effort.
    """
    # Helper: thickness for a given set of input values.
    def x_of(T, t, P, xi_a):
        B, _, A = rate_constants(T, environment, orientation, P)
        return dg_thickness_analytic(t, B, A, x_init_um=xi_a * A_TO_UM)

    # Baseline thickness with every input at its nominal value.
    x0 = x_of(temp_c, soak_min, pressure_atm, variation.native_mean_a)
    # For each input, recompute with only that input bumped by +1 sigma, and
    # report the change from baseline.
    deltas = {
        f"Temperature +{variation.sigma_temp_c:g} degC":
            x_of(temp_c + variation.sigma_temp_c, soak_min, pressure_atm,
                 variation.native_mean_a) - x0,
        f"Soak time +{variation.sigma_time_min:g} min":
            x_of(temp_c, soak_min + variation.sigma_time_min, pressure_atm,
                 variation.native_mean_a) - x0,
        f"Pressure +{100 * variation.sigma_pressure_frac:g} %":
            x_of(temp_c, soak_min,
                 pressure_atm * (1 + variation.sigma_pressure_frac),
                 variation.native_mean_a) - x0,
        f"Native oxide +{variation.native_sigma_a:g} A":
            x_of(temp_c, soak_min, pressure_atm,
                 variation.native_mean_a + variation.native_sigma_a) - x0,
        f"Ramp duration +{variation.sigma_ramp_min:g} min":
            x_of(temp_c, soak_min, pressure_atm,
                 variation.native_mean_a
                 + presoak_ramp_sensitivity_um_per_min(temp_c, segments=segments)
                 * variation.sigma_ramp_min / A_TO_UM) - x0,
    }
    # Return baseline and the deltas converted um to angstrom for readability.
    return x0, {k: v / A_TO_UM for k, v in deltas.items()}
