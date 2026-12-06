"""Adopted x1 pipeline (user, 2026-12-06): is the length insensitive to the percentile once the second apocentre peak is gone?
p99.5 / p99 / p98 / p95 of R_apo of the filtered x1 orbits (bar candidates |Omega_R/Omega_x - 2| <= 0.1 with complex signals over
10 Gyr, r_apo < 7, Valluri drift <= -1.2, Petersen apocentre test, second peak removed) at the 11 posterior-carrying design points;
weighted summary with weights exp(-dlnL).
Usage: python x1_filter_percentile_check.py -> results/<run>/x1_filter_percentile_check.csv
"""
import numpy as np
import pandas as pd

import dr4_h24_bar_and_frame_search as fr
import bar_x1_regular_and_shape_filter_dr4_frame8 as bx
from x1_main_body import main_body_cut
from x1_filter_second_peak_and_shape_stats import wq

PCTS = (99.5, 99, 98, 95)


def main():
    s = pd.read_csv(fr.OUT / "x1_filter_summary.csv")
    s = s[s.variant.str.startswith("default")].set_index("idx").sort_values("dlnL")
    rows = []
    for idx in s.index:
        d = np.load(fr.RUNS / f"x1_filter_{idx:04d}.npz")
        cand, reg, x1, g = bx.classify(d["table"], list(d["cols"]))
        Ra = g("R_apo")[x1]
        Ra = Ra[Ra < main_body_cut(Ra)[0]]
        r = dict(idx=idx, dlnL=s.loc[idx, "dlnL"], n=len(Ra), **{f"p{q:g}": np.percentile(Ra, q) for q in PCTS})
        rows.append(r)
        print(f"{idx:4d} dlnL {r['dlnL']:.2f} n {r['n']:4d}: " + ", ".join(f"p{q:g} {r[f'p{q:g}']:.2f}" for q in PCTS) +
              f" | p99.5 - p98 {r['p99.5'] - r['p98']:.2f}")
    df = pd.DataFrame(rows)
    df.to_csv(fr.OUT / "x1_filter_percentile_check.csv", index=False)
    w = np.exp(-df.dlnL.values)
    for q in PCTS:
        v = wq(df[f"p{q:g}"].values, w)
        print(f"weighted over {len(df)} points: p{q:g}: {v[1]:.2f} (16-84% {v[0]:.2f}-{v[2]:.2f})")
    print(f"median over points of p99.5 - p98: {np.median(df['p99.5'] - df['p98']):.2f} kpc, max {np.max(df['p99.5'] - df['p98']):.2f}")


if __name__ == "__main__":
    main()
