"""The v1 `python oed.py` report block, moved out of the library in O1 (src/ must not print). Content unchanged."""
from __future__ import annotations

import numpy as np  # noqa: F401

from oxidation_kinetics.oed import *  # noqa: F401,F403
from oxidation_kinetics.oed import KI_OVER_CI_STAR, TABLE_I, TAU_V_S  # noqa: F401


def main():
        print("Oxidation-enhanced diffusion, Antoniadis and Moskowitz 1982")
        print("-" * 68)

        # 1) Eq 15 limits. No growth is equilibrium; faster growth injects more.
        assert interstitial_supersaturation(0.0, 1000.0) == 1.0
        s_slow = interstitial_supersaturation(1e-4, 1000.0)
        s_fast = interstitial_supersaturation(1e-2, 1000.0)
        assert 1.0 < s_slow < s_fast
        print(f"(1) eq 15: no growth gives exactly 1; 1e-4 um/min gives "
              f"{s_slow:.2f} and 1e-2 gives {s_fast:.2f}, as the square root of "
              f"the rate")

        # 2) Table I, the interstitial column. AM82 took its growth rates from
        #    measured curves for these short oxidations, which is the regime
        #    Deal-Grove alone underpredicts. Running the comparison both ways
        #    measures what the thin-oxide correction is worth here.
        print("(2) AM82 Table I, average interstitial supersaturation:")
        worst_m = worst_d = 0.0
        for (sp, T), rows in TABLE_I.items():
            if sp != "phosphorus" and T == 1000.0:
                continue                       # P and B share the 1000 C column
            for t_min, _, want_ci in rows:
                got_m = average_supersaturation(t_min, T, use_massoud=True)
                got_d = average_supersaturation(t_min, T, use_massoud=False)
                worst_m = max(worst_m, abs(got_m - want_ci) / want_ci)
                worst_d = max(worst_d, abs(got_d - want_ci) / want_ci)
        print(f"    with the Massoud term, worst error {worst_m:.0%}; "
              f"without it, {worst_d:.0%}")
        assert worst_m < 0.15
        assert worst_d > 2.0 * worst_m

        # 3) The vacancy side. It must start at equilibrium, fall under the
        #    interstitial excess, and approach the ICF eq 7.60 steady state
        #    1/(C_I/C*_I) from above rather than sitting on it.
        tt, cv = vacancy_response(60.0, 1000.0)
        _, _, rate = growth_history(60.0, 1000.0)
        ci = interstitial_supersaturation(rate, 1000.0)
        assert abs(cv[0] - 1.0) < 1e-9
        assert cv[-1] < cv[0]
        assert np.all(cv > 1.0 / ci)
        print(f"(3) eq 14: C_V/C*_V starts at 1.000, falls to {cv[-1]:.3f} over "
              f"60 min, and stays above the eq 7.60 steady state "
              f"{1.0 / ci[-1]:.3f}, which is the lag the paper argues for")

        # 4) Enhancement and retardation, the sign of the effect. Phosphorus,
        #    boron and arsenic are enhanced; antimony is retarded, because at
        #    f_I = 0.015 it diffuses by vacancies and the injection starves it.
        vals = {}
        for (sp, T) in TABLE_I:
            vals[sp] = average_enhancement(sp, 60.0, T)
        print("(4) 60 min dry oxidation: " + ", ".join(
            f"{s} {v:.2f}" for s, v in vals.items()))
        assert vals["phosphorus"] > 1.0 and vals["boron"] > 1.0
        assert vals["arsenic"] > 1.0
        assert vals["antimony"] < 1.0
        print("    the three interstitial diffusers are enhanced and antimony "
              "is retarded, which is the paper's central observation")

        # 5) Table I, the diffusivity column, through eq 17.
        print("(5) AM82 Table I, average diffusivity enhancement:")
        for (sp, T), rows in TABLE_I.items():
            gaps = []
            for t_min, want_d, _ in rows:
                got = average_enhancement(sp, t_min, T)
                gaps.append(abs(got - want_d) / want_d)
            print(f"    {sp:<11s} {T:.0f} C   worst error {max(gaps):.0%} "
                  f"over 5 to 60 min")
            assert max(gaps) < 0.45

        # 6) The f_I disagreement, stated rather than hidden. ICF Table 7.4 gives
        #    boron and phosphorus as purely interstitial; AM82 measures a third.
        icf = {"boron": 1.0, "phosphorus": 1.0, "arsenic": 0.4, "antimony": 0.02}
        print("(6) fractional interstitialcy, two sources: " + ", ".join(
            f"{s} AM82 {F_I_AM82[s]:.3f} against ICF {icf[s]:.2f}"
            for s in ("boron", "phosphorus", "arsenic", "antimony")))
        assert abs(F_I_AM82["arsenic"] - icf["arsenic"]) < 0.1
        assert F_I_AM82["boron"] < 0.5 < icf["boron"]

        print("-" * 68)
        print("Self-tests passed. The oxidation model supplies dX/dt; AM82 turns "
              "it into a dopant diffusivity.")
