"""Verification of the second-apocentre-peak removal (user, 2026-12-06: "remove all the stars in the second peak if there is
a discontinuity"): per design point of gaia_dr4_mira_lmcw0686_hunter24_frame8 (log P <= 2.6 Miras; x1 = |Omega_R/Omega_x - 2|
<= 0.2 with the _withv frequencies, r_apo < 7 kpc), one row: (1) R_apo of the x1 orbits, kept (blue) and removed beyond the
first discontinuity (orange; x1_main_body.main_body_cut, default rule), p99.5 before and after; (2) stacked face-on density of
the KEPT x1 orbits (t 0.30-1.0 Gyr, bar frame, bar along x, square pixels, log scale from 0.5 so single samples show), circle at the new p99.5; (3) the same for
the REMOVED orbits.
Usage: python plot_x1_orbits_main_body_dr4_frame8.py IDX [IDX ...]
 -> figures/dr4_mira_hunter24_x1_orbits_kept_and_removed_second_apocentre_peak.png
"""
import sys

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

import steady_state_likelihood as ssl
import dr4_h24_bar_and_frame_search as fr
from x1_main_body import main_body_cut
from common import set_style, savefig, INK, INK_2, ACCENT, BLUE_RAMP, CMAP_SEQ_W

LIM, PIX = 8.0, 0.1


def main(points):
    keep = np.load(fr.MASK)
    design = fr.pd.read_csv(fr.OUT / "design.csv").set_index("idx")
    set_style()
    fig, ax = plt.subplots(len(points), 3, figsize=(16, 4.9 * len(points)), layout="constrained", squeeze=False)
    e2 = np.arange(-LIM, LIM + 1e-9, PIX)
    eh = np.round(np.arange(0, 7.01, 0.1), 3)
    for row, idx in enumerate(points):
        p = design.loc[idx]
        d = np.load(fr.RUNS / f"freq_{idx:04d}.npz")
        c, T = list(d["cols"]), d["table"][keep].astype(float)
        g = lambda k: T[:, c.index(k)]
        x1 = (np.abs(g("Omega_R_withv") / g("Omega_x_withv") - 2) <= 0.2) & (g("r_apo") < 7)
        Ra_all = g("R_apo")
        rc, nrem = main_body_cut(Ra_all[x1])
        kept, gone = x1 & (Ra_all < rc), x1 & (Ra_all >= rc)
        L_before, L_after = np.percentile(Ra_all[x1], 99.5), np.percentile(Ra_all[kept], 99.5)
        tr = np.load(fr.RUNS / f"traj_{idx:04d}.npy", mmap_mode="r")
        snaps = np.flatnonzero(ssl.times_for_traj(tr) >= ssl.T_MIN_GYR - 1e-9)
        tr = np.asarray(tr[keep][:, snaps, :2], dtype=float)
        a = ax[row, 0]
        a.hist(Ra_all[kept], bins=eh, color=BLUE_RAMP[4], histtype="stepfilled", alpha=0.8, label=f"kept: {kept.sum()} orbits, p99.5 {L_after:.2f} kpc")
        if gone.any():
            a.hist(Ra_all[gone], bins=eh, color=ACCENT, histtype="stepfilled", alpha=0.9, label=f"removed (R_apo ≥ {rc:.1f} kpc): {gone.sum()} orbits")
        a.axvline(L_before, color=INK_2, ls=":", lw=1.3, label=f"before: p99.5 {L_before:.2f} kpc")
        a.axvline(L_after, color=INK, ls="--", lw=1.2)
        a.set(xlabel="R_apo of x1 orbits [kpc]", ylabel="orbits per 0.1 kpc", yscale="log", xlim=(0, 7))
        a.set_title(f"design point {idx}: Ω_b {p.Omega_abs:.1f}, φ_b {p.phi_b_deg:.1f}, S {np.exp(p.lnS):.2f}, bar_frac {np.exp(p.lnf):.2f}, R0 {p.R0:.2f}",
                    fontsize=9, loc="left")
        a.legend(frameon=False, fontsize=8, loc="upper right")
        for k, (m, t, rad) in enumerate(((kept, "kept x1 orbits", L_after), (gone, "removed x1 orbits (second peak)", None))):
            a = ax[row, k + 1]
            if m.any():
                xy = tr[m].reshape(-1, 2)
                H, _, _ = np.histogram2d(xy[:, 0], xy[:, 1], bins=[e2, e2])
                im = a.imshow(np.ma.masked_equal(H, 0).T, origin="lower", extent=[-LIM, LIM, -LIM, LIM], cmap=CMAP_SEQ_W,
                              norm=LogNorm(0.5, max(H.max(), 2)), interpolation="nearest")
                fig.colorbar(im, ax=a, shrink=0.8, label="samples per pixel")
            else:
                a.text(0, 0, "no discontinuity:\nnothing removed", ha="center", va="center", fontsize=10, color=INK_2)
            if rad:
                a.add_patch(plt.Circle((0, 0), rad, fill=False, color=INK, lw=1.2, ls="--"))
            a.set(xlabel="x [kpc] (bar major axis)", ylabel="y [kpc]", aspect="equal", xlim=(-LIM, LIM), ylim=(-LIM, LIM))
            a.set_title(f"{t}: {m.sum()}" + (f"; circle = p99.5 {rad:.2f} kpc" if rad else ""), fontsize=9)
    fig.suptitle("Gaia DR4 Miras (log P ≤ 2.6), Hunter+24, bar + solar frame free: x1 orbits kept and removed by the discontinuity cut "
                 "(stacked t 0.30–1.0 Gyr, bar frame)", fontsize=11, x=0.01, ha="left")
    savefig(fig, "dr4_mira_hunter24_x1_orbits_kept_and_removed_second_apocentre_peak")


if __name__ == "__main__":
    main([int(a) for a in sys.argv[1:]])
