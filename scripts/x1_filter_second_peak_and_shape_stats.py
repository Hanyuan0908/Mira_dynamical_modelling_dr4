"""Follow-up of bar_x1_regular_and_shape_filter_dr4_frame8.py (2026-12-06): (1) the user's standing second-apocentre-peak rule
(x1_main_body.main_body_cut, default) applied to the FILTERED x1 sets; (2) independent shape statistics of the x1 orbits vs
the regular candidates rejected by the shape test vs the chaotic candidates: y_max/x_max, apocentre alignment <cos 2 phi>,
leading-line amplitude ratio A_y/A_x; (3) x1 share of the regular candidates (Zhang et al. 2024, Milky Way: 625 of 1997).
Weighted summary over the 11 points with weights exp(-dlnL) (geometric 20 rings, kinematics + stationarity tau 0.1).
Usage: python x1_filter_second_peak_and_shape_stats.py -> results/<run>/x1_filter_second_peak_and_shape_stats.csv
"""
import numpy as np
import pandas as pd

import dr4_h24_bar_and_frame_search as fr
import bar_x1_regular_and_shape_filter_dr4_frame8 as bx
from x1_main_body import main_body_cut


def wq(v, w, qs=(0.16, 0.5, 0.84)):
    o = np.argsort(v)
    cw = np.cumsum(w[o]) / w.sum()
    return [float(v[o][min(np.searchsorted(cw, q), len(v) - 1)]) for q in qs]


def main():
    s = pd.read_csv(fr.OUT / "x1_filter_summary.csv")
    s = s[s.variant.str.startswith("default")].set_index("idx")
    rows = []
    print("idx dlnL | x1 / regular | x1 p99.5 -> second peak removed (cut at, n removed), max -> | median y/x, <cos2phi>, A_y/A_x: x1 | rejected regular | chaotic")
    for idx in s.sort_values("dlnL").index:
        d = np.load(fr.RUNS / f"x1_filter_{idx:04d}.npz")
        cand, reg, x1, g = bx.classify(d["table"], list(d["cols"]))
        Ra = g("R_apo")
        rc, nrem = main_body_cut(Ra[x1])
        kept = Ra[x1][Ra[x1] < rc]
        st = lambda m: (np.nanmedian(g("y_over_x")[m]), np.nanmedian(g("apo_align")[m]), np.nanmedian(g("A_y_over_A_x")[m]))
        a, b, c = st(x1), st(reg & ~x1), st(cand & ~reg)
        r = dict(idx=idx, dlnL=s.loc[idx, "dlnL"], n_x1=int(x1.sum()), n_reg=int(reg.sum()), x1_p995=np.percentile(Ra[x1], 99.5),
                 x1_cut=rc, x1_nrem=nrem, x1_main_p995=np.percentile(kept, 99.5), x1_main_max=kept.max(), x1_max=Ra[x1].max(),
                 yx_x1=a[0], align_x1=a[1], AyAx_x1=a[2], yx_rej=b[0], align_rej=b[1], AyAx_rej=b[2], yx_chaos=c[0], align_chaos=c[1], AyAx_chaos=c[2])
        rows.append(r)
        print(f"{idx:4d} {r['dlnL']:.2f} | {r['n_x1']} / {r['n_reg']} ({r['n_x1'] / r['n_reg']:.2f}) | {r['x1_p995']:.2f} -> {r['x1_main_p995']:.2f} "
              f"({rc:.1f}, {nrem}), max {r['x1_max']:.2f} -> {r['x1_main_max']:.2f} | {a[0]:.2f}, {a[1]:.2f}, {a[2]:.2f} | {b[0]:.2f}, {b[1]:.2f}, {b[2]:.2f} | "
              f"{c[0]:.2f}, {c[1]:.2f}, {c[2]:.2f}")
    df = pd.DataFrame(rows)
    df.to_csv(fr.OUT / "x1_filter_second_peak_and_shape_stats.csv", index=False)
    w = np.exp(-df.dlnL.values)
    for k in ("x1_p995", "x1_main_p995", "x1_max", "x1_main_max"):
        q = wq(df[k].values, w)
        print(f"weighted over {len(df)} points: {k}: median {q[1]:.2f}, 16-84% {q[0]:.2f}-{q[2]:.2f}, range {df[k].min():.2f}-{df[k].max():.2f}")


if __name__ == "__main__":
    main()
