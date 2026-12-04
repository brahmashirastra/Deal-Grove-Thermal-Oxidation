"""Uncertainty from the sources (rigor layer R1, item 5).

Each sourced number's record in data/provenance.yaml says what its source states about its uncertainty: `stated`
(with the printed value), `not_stated` (the page image was checked and prints none) or `not_read`. Results here
carry first-order (linear) propagation of the stated ones plus any process-input sigmas the caller gives, and list
every input whose uncertainty is not stated or not read, so a result says how sure it is and what it leaves out.
A sigma of zero with a long `unknown` list is not a claim of precision.
"""
from __future__ import annotations

from dataclasses import dataclass, field

from . import kinetics, paramdata, provenance

_KEYS = ("B0", "EaB", "BA0", "EaBA")


@dataclass
class Uncertain:
    value: float
    sigma: float
    units: str
    contributions: dict = field(default_factory=dict)   # input -> 1-sigma contribution to the result
    unknown: dict = field(default_factory=dict)         # input -> not_stated | not_read | untraced

    @property
    def relative(self) -> float:
        return self.sigma / abs(self.value) if self.value else float("inf")

    def summary(self) -> str:
        s = f"{self.value:.6g} +/- {self.sigma:.3g} {self.units} (1 sigma, first order)"
        if self.unknown:
            s += f"; no published uncertainty for {len(self.unknown)} of {len(self.unknown) + len(self.contributions)}" \
                 f" inputs ({', '.join(sorted(self.unknown))})"
        return s


def propagate(f, inputs: dict, units: str = "") -> Uncertain:
    """First-order propagation. inputs: {name: (value, sigma_absolute or None, status)}; f takes the same names."""
    nominal = {k: v[0] for k, v in inputs.items()}
    y0 = float(f(**nominal))
    var, contrib, unknown = 0.0, {}, {}
    for name, (v, sig, status) in inputs.items():
        if not sig:
            unknown[name] = status
            continue
        h = sig * 1e-3
        up, dn = dict(nominal, **{name: v + h}), dict(nominal, **{name: v - h})
        d = (float(f(**up)) - float(f(**dn))) / (2 * h)
        contrib[name] = abs(d * sig)
        var += (d * sig) ** 2
    return Uncertain(y0, var ** 0.5, units, contrib, unknown)


def dg_thickness(t_min, temp_c, environment, orientation="100", dg_set="icf", pressure_atm=1.0, x_init_um=0.0,
                 sigma_temp_c=None, sigma_time_min=None) -> Uncertain:
    """Deal-Grove thickness (um) with the named set's published parameter uncertainties and optional process sigmas.

    Massoud sets (tables and fits) are not propagated here; they refuse with ValueError.
    """
    if dg_set in kinetics.MASSOUD_DG_SETS:
        raise ValueError(f"uncertainty propagation covers the Deal-Grove sets only, not {dg_set!r}")
    env = environment.lower()
    base = paramdata.dg_set(env, dg_set)
    inputs = {}
    for k in _KEYS:
        site = f"data/oxidation_dg.yaml#/{env}/{dg_set}/{k}"
        rel, status = provenance.relative_sigma(site, base[k])
        inputs[k] = (base[k], rel * abs(base[k]) or None, status)
    if orientation != "111":
        key = "ratio_111_over_100" if orientation == "100" else "ratio_111_over_110"
        ratio = paramdata.load("oxidation_dg")["orientation"][key]
        rel, status = provenance.relative_sigma(f"data/oxidation_dg.yaml#/orientation/{key}", ratio)
        inputs["orientation_ratio"] = (ratio, rel * ratio or None, status)
    inputs["temp_c"] = (float(temp_c), sigma_temp_c, "not given")
    inputs["t_min"] = (float(t_min), sigma_time_min, "not given")
    ratio0 = inputs.get("orientation_ratio", (1.0,))[0]

    def f(B0, EaB, BA0, EaBA, temp_c, t_min, orientation_ratio=ratio0):
        B, BA, _ = kinetics.rate_constants(temp_c, env, orientation, pressure_atm, dg_set,
                                           params={"B0": B0, "EaB": EaB, "BA0": BA0, "EaBA": EaBA})
        BA = BA * ratio0 / orientation_ratio
        return kinetics.dg_thickness_analytic(t_min, B, B / BA, x_init_um)

    out = propagate(f, inputs, "um")
    for k in ("temp_c", "t_min"):
        out.unknown.pop(k, None)      # process inputs the caller did not give are not source gaps
    return out
