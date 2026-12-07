"""Reference for the DR4 comparison (user, 2026-12-07): at the TRUTH of the 25 G < 16 mocks (own family, bar_frac 1, S 1), the
bar-aligned A2/A0 (1-4 kpc rings, |z| < 3) of the potential's baryon surface density, measured about the potential's OWN bar axis
(the mock files hold the bar at -27 deg: stacked_orbit_bar_by_mode.files_bar_angle_deg), against the tracers' A2: observed
(selected, distance errors), true positions of the selected tracers, and their stacked orbits (stationarity_ratio_at_truth_suite json).
Also, for t = 7 and Au18, the unselected parent sample (stationarity_ratio_decomposition_mocks.csv), to test whether the selection
that matches the Miras' spatial distribution changes the tracers' bar.
Replaces the first version of 2026-12-07 (inline, WITHDRAWN), which measured the mock potentials along x, i.e. x cos 54 = 0.59.
Usage: python potential_vs_tracer_bar_strength_at_truth_suite.py -> results/potential_vs_tracer_bar_strength_at_truth_suite.{csv,txt}
"""
import json

import numpy as np
import pandas as pd

import stacked_orbit_bar_by_mode as so
from stationarity_reward_test import SEL
from stationarity_ratio_at_truth_suite import GALAXIES, OUT, short
from common import RESULTS_DIR


def main():
    rows = []
    for g in GALAXIES:
        r = json.load(open(OUT / f"{g}.json"))
        a_pot = float(np.mean(so.model_a2(so.baryons(g, 1.0, 1.0), so.files_bar_angle_deg(g))[SEL]))
        rows.append(dict(galaxy=g, kind=r["kind"], A2_potential=a_pot, A2_tracers_obs=r["A_data_obs"], A2_tracers_true=r["A_data_true"],
                         A2_orbits_obs=r["A_lib_C"], potential_over_tracers_obs=a_pot / r["A_data_obs"],
                         potential_over_tracers_true=a_pot / r["A_data_true"]))
        print(f"{short(g):7s}: potential {a_pot:.3f} | tracers observed {r['A_data_obs']:.3f}, true {r['A_data_true']:.3f} | stacked orbits {r['A_lib_C']:.3f} "
              f"| potential / tracers: observed {a_pot / r['A_data_obs']:.2f}, true {a_pot / r['A_data_true']:.2f}", flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(RESULTS_DIR / "potential_vs_tracer_bar_strength_at_truth_suite.csv", index=False)
    for col in ("potential_over_tracers_obs", "potential_over_tracers_true"):
        for kind, x in (("all", d), ("N-body", d[d.kind == "N-body"]), ("Auriga", d[d.kind == "Auriga"])):
            v = x[col].values
            print(f"{col} at the truth, {kind} ({len(v)}): median {np.median(v):.2f}, 16-84% {np.percentile(v, 16):.2f}-{np.percentile(v, 84):.2f}, "
                  f"range {v.min():.2f}-{v.max():.2f}")
    dec = pd.read_csv(RESULTS_DIR / "stationarity_ratio_decomposition_mocks.csv")
    for case in ("t7", "au18"):
        x = dec[dec.case == case].set_index("test")
        par = x.loc["0 no selection, no errors (parent sample)", "A_data"]
        sel = x.loc["A selection only (true 6D, unobserved library)", "A_data"]
        obs = x.loc["C pipeline (orbits from observed 6D, observed)", "A_data"]
        pot = d.set_index("galaxy").loc["nbody" if case == "t7" else "au18", "A2_potential"]
        print(f"{case}: A2 potential {pot:.3f} | all star particles (no selection) {par:.3f} | selected tracers, true {sel:.3f} | observed {obs:.3f} "
              f"-> selection changes the tracers' bar by {sel / par - 1:+.1%}; potential / unselected stars {pot / par:.2f}")


if __name__ == "__main__":
    main()
