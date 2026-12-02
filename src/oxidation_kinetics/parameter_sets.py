"""Registry of named parameter sets the recipe engine accepts (O2; Vol I ch01 parameter-set registry, ch02 sets).

A set is one source; sets are never mixed inside a kind. `icf_massoud` is the one labelled cross-source pairing
(Massoud C2 term on ICF B, B/A), kept as the legacy regression (decision D-4). O3 and O4 add their sets here.
"""
from __future__ import annotations

ALL_ORIENTATIONS = ("100", "110", "111")

REGISTRY: dict[str, dict[str, dict]] = {
    "oxidation.dg.dry": {
        "icf": {"source": "plummer2023icf Table 6-1 (dry O2), eq 6.20 orientation factors",
                "orientations": ALL_ORIENTATIONS},
    },
    "oxidation.dg.wet": {
        "icf": {"source": "plummer2023icf Table 6-1 (H2O), eq 6.20 orientation factors",
                "orientations": ALL_ORIENTATIONS, "valid_min_c": 900.0},
    },
    "oxidation.thin": {
        "icf_massoud": {"source": "massoud1985b_part1 Table I C2 and L2 on plummer2023icf Table 6-1 B, B/A "
                                  "(cross-source pairing, legacy regression)",
                        "orientations": ("100", "111"), "atmospheric_only": True, "use_massoud": True},
        "none": {"source": "no thin-regime term (Deal-Grove only)", "orientations": ALL_ORIENTATIONS,
                 "atmospheric_only": False, "use_massoud": False},
    },
    "diffusivity.boron": {
        "icf": {"source": "plummer2023icf Table 7.2 (PDF p.321): D0 = 1.0 cm^2/s, Ea = 3.5 eV"},
    },
}

# Defaults when a recipe omits a kind. The thin default moves to massoud_1985 when O4 registers it (D-4);
# until then the legacy pairing is the only thin set with C2 data in the engine.
DEFAULTS: dict[str, str] = {
    "oxidation.dg.dry": "icf",
    "oxidation.dg.wet": "icf",
    "oxidation.thin": "icf_massoud",
    "diffusivity.boron": "icf",
}


def get_set(kind: str, name: str) -> dict:
    """Return the registry entry; an unknown kind or name raises ValueError listing the registered names."""
    if kind not in REGISTRY:
        raise ValueError(f"unknown parameter-set kind {kind!r}; registered kinds: {', '.join(sorted(REGISTRY))}")
    sets = REGISTRY[kind]
    if name not in sets:
        raise ValueError(f"parameter set {name!r} is not registered for {kind!r}; registered: {', '.join(sorted(sets))}")
    return sets[name]
