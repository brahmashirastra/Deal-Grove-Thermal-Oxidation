"""Registry of named parameter sets the recipe engine accepts (O2; Vol I ch01 parameter-set registry, ch02 sets).

A set is one source; sets are never mixed inside a kind. `icf_massoud` is the one labelled cross-source pairing
(Massoud C2 term on ICF B, B/A), kept as the legacy regression (decision D-4). Pairing rule (ch02): a massoud_1985*
thin set supplies the dry B, B/A as well as C2, so a recipe that names one must not also name `oxidation.dg.dry`.
Values live in `data/oxidation_dg.yaml` and `data/massoud.yaml`; this module only names and describes the sets.
"""
from __future__ import annotations

ALL_ORIENTATIONS = ("100", "110", "111")

REGISTRY: dict[str, dict[str, dict]] = {
    "oxidation.dg.dry": {
        "icf": {"source": "plummer2023icf Table 6-1 (dry O2), eq 6.20 orientation factors",
                "orientations": ALL_ORIENTATIONS},
        "pdg2000": {"source": "plummer2000vlsi Table 6.2 (dry O2; 1999 web draft, C-05)", "orientations": ALL_ORIENTATIONS},
    },
    "oxidation.dg.wet": {
        "icf": {"source": "plummer2023icf Table 6-1 (H2O), eq 6.20 orientation factors",
                "orientations": ALL_ORIENTATIONS, "valid_min_c": 900.0},
        "pdg2000_h2o": {"source": "plummer2000vlsi Table 6.2 (H2O; ICF wet is 1.088 / 1.086 times this, C-03)",
                        "orientations": ALL_ORIENTATIONS},
        "pdg2000_wet_o2": {"source": "plummer2000vlsi Table 6.2 (wet O2, 95 C bubbler)",
                           "orientations": ALL_ORIENTATIONS},
    },
    "oxidation.thin": {
        "massoud_1985": {"source": "massoud1985a_kinetics Table III B, B/A (nodes, log-linear in 1/T) with "
                                   "massoud1985b_part1 Table I C2, L2", "orientations": ("100", "111"),
                         "atmospheric_only": True, "range_c": (800.0, 1000.0), "pairs_dry": True},
        "massoud_1985_fit": {"source": "massoud1985a_kinetics p.1751 Arrhenius fits with massoud1985b_part1 Table I C2",
                             "orientations": ("100",), "atmospheric_only": True, "range_c": (800.0, 1000.0),
                             "pairs_dry": True},
        "icf_massoud": {"source": "massoud1985b_part1 Table I C2 and L2 on plummer2023icf Table 6-1 B, B/A "
                                  "(cross-source pairing, legacy regression)",
                        "orientations": ("100", "111"), "atmospheric_only": True, "pairs_dry": False},
        "none": {"source": "no thin-regime term (Deal-Grove only)", "orientations": ALL_ORIENTATIONS,
                 "atmospheric_only": False, "pairs_dry": False},
    },
    "oxidation.thin_form": {
        "c2": {"source": "massoud1985b_part1 eq 9 without the C1 term (p.2689); ICF eqs 6.15-6.16 form"},
        "time_1987": {"source": "massoud1987 eqs 5 and 9, Table I (isothermal API only, refused in recipes)"},
    },
    "diffusivity.boron": {
        "icf": {"source": "plummer2023icf Table 7.2 (PDF p.321): D0 = 1.0 cm^2/s, Ea = 3.5 eV"},
    },
}

# Defaults when a recipe omits a kind (thin default massoud_1985: decision D-4).
DEFAULTS: dict[str, str] = {
    "oxidation.dg.dry": "icf",
    "oxidation.dg.wet": "icf",
    "oxidation.thin": "massoud_1985",
    "oxidation.thin_form": "c2",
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
