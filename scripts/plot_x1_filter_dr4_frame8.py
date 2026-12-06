"""Verification figures for the x1 regularity + shape filter (bar_x1_regular_and_shape_filter_dr4_frame8.py; user, 2026-12-06).

(1) figures/dr4_mira_hunter24_x1_regularity_and_shape_filter_stacked_density.png -- for the given design points (default
    192 423 506 744), one row each: R_apo histograms of bar candidates (|Omega_R/Omega_x - 2| <= 0.1, complex signals,
    10 Gyr, r_apo < 7), regular candidates (Valluri drift <= -1.2) and x1 (Petersen shape test), p99.5 and max marked; then
    the stacked face-on density (saved 50 Myr trajectories, t 0.30-1.0 Gyr, bar frame, square pixels, log scale from 0.5) of
    the x1 orbits, of the regular candidates REJECTED by the shape test, and of the CHAOTIC candidates.
(2) figures/dr4_mira_hunter24_x1_regularity_and_shape_filter_lengths_by_point.png -- per design point (ordered by dlnL):
    p99.5 and max R_apo of x1 for each filter variant, against the unfiltered 1 Gyr tol 0.2 value.
Usage: python plot_x1_filter_dr4_frame8.py [IDX ...]
"""
import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

import steady_state_likelihood as ssl
import dr4_h24_bar_and_frame_search as fr
import bar_x1_regular_and_shape_filter_dr4_frame8 as bx
from common import set_style, savefig, INK, INK_2, ACCENT, BLUE_RAMP, CMAP_SEQ_W

LIM, PIX = 8.0, 0.1


def stacked(a, fig, xy, title, rad=None):
    e = np.arange(-LIM, LIM + 1e-9, PIX)
    if len(xy):
        H, _, _ = np.histogram2d(xy[:, 0], xy[:, 1], bins=[e, e])
        im = a.imshow(np.ma.masked_equal(H, 0).T, origin="lower", extent=[-LIM, LIM, -LIM, LIM], cmap=CMAP_SEQ_W,
                      norm=LogNorm(0.5, max(H.max(), 2)), interpolation="nearest")
        fig.colorbar(im, ax=a, shrink=0.8, label="samples per pixel")
    if rad:
        a.add_patch(plt.Circle((0, 0), rad, fill=False, color=INK, lw=1.2, ls="--"))
    a.set(xlabel="x [kpc] (bar major axis)", ylabel="y [kpc]", aspect="equal", xlim=(-LIM, LIM), ylim=(-LIM, LIM))
    a.set_title(title, fontsize=9)


def main(pts):
    set_style()
    design = pd.read_csv(fr.OUT / "design.csv").set_index("idx")
    fig, ax = plt.subplots(len(pts), 4, figsize=(21, 4.9 * len(pts)), layout="constrained", squeeze=False)
    eh = np.round(np.arange(0, 7.01, 0.1), 3)
    for row, idx in enumerate(pts):
        d = np.load(fr.RUNS / f"x1_filter_{idx:04d}.npz")
        T, c = d["table"], list(d["cols"])
        cand, reg, x1, g = bx.classify(T, c)
        star = g("star").astype(int)
        Ra = g("R_apo")
        p = design.loc[idx]
        a = ax[row, 0]
        for m, col, lab in ((cand, INK_2, "bar candidates"), (reg, BLUE_RAMP[3], "regular candidates"), (x1, ACCENT, "x1 (regular + shape)")):
            if m.sum() < 20:
                continue
            a.hist(Ra[m], bins=eh, histtype="step", color=col, lw=1.6,
                   label=f"{lab}: {m.sum()}, p99.5 {np.percentile(Ra[m], 99.5):.2f}, max {Ra[m].max():.2f} kpc")
        a.set(yscale="log", xlim=(0, 7), xlabel="R_apo over 10 Gyr [kpc]", ylabel="orbits per 0.1 kpc")
        a.set_title(f"design point {idx}: Ω_b {p.Omega_abs:.1f}, S {np.exp(p.lnS):.2f}, bar_frac {np.exp(p.lnf):.2f}", fontsize=9, loc="left")
        a.legend(frameon=False, fontsize=7.5, loc="upper right")
        tr = np.load(fr.RUNS / f"traj_{idx:04d}.npy", mmap_mode="r")
        snaps = np.flatnonzero(ssl.times_for_traj(tr) >= ssl.T_MIN_GYR - 1e-9)
        xy = lambda m: np.asarray(tr[np.sort(star[m])][:, snaps, :2], dtype=float).reshape(-1, 2)
        stacked(ax[row, 1], fig, xy(x1), f"x1: {x1.sum()} orbits; circle = p99.5", np.percentile(Ra[x1], 99.5) if x1.sum() >= 20 else None)
        stacked(ax[row, 2], fig, xy(reg & ~x1), f"regular candidates rejected by the shape test: {(reg & ~x1).sum()}")
        stacked(ax[row, 3], fig, xy(cand & ~reg), f"chaotic candidates (drift > −1.2): {(cand & ~reg).sum()}")
    fig.suptitle("Gaia DR4 Miras (log P ≤ 2.6), Hunter+24 fit: x1 = bar candidates (|Ω_R/Ω_x − 2| ≤ 0.1, complex signals, 10 Gyr) that are "
                 "regular (Valluri et al. drift ≤ −1.2) and pass the Petersen et al. (2021) apocentre test; stacked t 0.30–1.0 Gyr, bar frame",
                 fontsize=11, x=0.01, ha="left")
    savefig(fig, "dr4_mira_hunter24_x1_regularity_and_shape_filter_stacked_density")
    plt.close(fig)

    df = pd.read_csv(fr.OUT / "x1_filter_summary.csv")
    order = df[df.variant.str.startswith("default")].sort_values("dlnL").idx.tolist()
    fig, ax = plt.subplots(1, 2, figsize=(17, 6.5), layout="constrained")
    vs = list(dict.fromkeys(df.variant))
    cols = [ACCENT] + [BLUE_RAMP[k] for k in (6, 5, 4, 3, 2, 1)] + [INK_2]
    for a, stat, lab in ((ax[0], "x1_p995", "p99.5 of R_apo of x1 [kpc]"), (ax[1], "x1_max", "max R_apo of x1 [kpc]")):
        for k, v in enumerate(vs):
            dv = df[df.variant == v].set_index("idx").loc[order]
            a.plot(np.arange(len(order)) + 0.07 * (k - 3.5), dv[stat], "o", ms=5 if k else 7, color=cols[k % len(cols)], label=v)
        base = df[df.variant == vs[0]].set_index("idx").loc[order]
        a.plot(np.arange(len(order)), base.L995_1gyr_tol02, "x", ms=8, color=INK, label="before: 1 Gyr, tol 0.2, no filter (p99.5)")
        a.set_xticks(range(len(order)), [f"{i}\nΔlnL {base.loc[i, 'dlnL']:.1f}" for i in order], fontsize=7.5)
        a.set(ylabel=lab, xlabel="design point (ordered by fit, geometric 20 rings, kinematics + stationarity τ 0.1)")
    ax[0].legend(frameon=False, fontsize=7, loc="upper center", bbox_to_anchor=(1.0, -0.16), ncol=3)
    fig.suptitle("x1 length per design point and how it depends on the filter thresholds", fontsize=11, x=0.01, ha="left")
    savefig(fig, "dr4_mira_hunter24_x1_regularity_and_shape_filter_lengths_by_point")


if __name__ == "__main__":
    main([int(a) for a in sys.argv[1:]] or [192, 423, 506, 744])
