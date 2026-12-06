"""Verification of the x1 orbits behind the dynamical bar length (user, 2026-12-06: "show me the apocentric radius distribution
of the x1 orbits; and if we constrain the Omega_R / Omega_x tolerance to 0.1? Show the stacked orbit density of all the x1
orbits for verification").

Run gaia_dr4_mira_lmcw0686_hunter24_frame8 (DR4 Miras, Hunter+24, bar + solar frame free), log P <= 2.6 stars. x1 as Zhang et
al. (2024): |Omega_R / Omega_x - 2| <= tol (Omega_*_withv, bar frame), r_apo < 7 kpc; tol = 0.2 and 0.1. Four design points:
  idx 192  best with the stationarity term (geo20)       idx 423, 506  good fits whose p99.5 R_apo lands at 6.1-6.8 kpc
  idx 221  best of the kinematics-only (slow / weak) mode
Per point, one row: (1) R_apo of the x1 orbits for both tolerances, p99.5 marked; (2) stacked face-on density of all x1 orbits
(tol 0.2) over the saved snapshots t 0.30-1.0 Gyr, bar frame (bar along x), square pixels, log scale from 0.5 (fixed 2026-12-06:
the colour scale started at 1 = white, hiding pixels with a single sample), circle at p99.5;
(3) the same for tol 0.1; (4) only the x1 orbits with R_apo > 6 kpc (tol 0.2) -- are the tail orbits bar orbits?
Usage: python plot_x1_orbits_dr4_frame8.py  -> figures/dr4_mira_hunter24_x1_orbits_apocentres_and_stacked_density.png
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

import steady_state_likelihood as ssl
import dr4_h24_bar_and_frame_search as fr
from common import set_style, savefig, INK, INK_2, ACCENT, BLUE_RAMP, CMAP_SEQ_W

POINTS = [(192, "best with the stationarity term"), (423, "good fit, long p99.5"), (506, "good fit, long p99.5, S 1.65"),
          (221, "best kinematics-only (slow / weak)")]
LIM, PIX = 8.0, 0.1


def main():
    keep = np.load(fr.MASK)
    design = fr.pd.read_csv(fr.OUT / "design.csv").set_index("idx")
    set_style()
    fig, ax = plt.subplots(len(POINTS), 4, figsize=(21, 5.0 * len(POINTS)), layout="constrained")
    e = np.arange(-LIM, LIM + 1e-9, PIX)
    for row, (idx, lab) in enumerate(POINTS):
        p = design.loc[idx]
        d = np.load(fr.RUNS / f"freq_{idx:04d}.npz")
        c, T = list(d["cols"]), d["table"][keep].astype(float)
        g = lambda k: T[:, c.index(k)]
        ratio = g("Omega_R_withv") / g("Omega_x_withv")
        Ra = g("R_apo")
        tr = np.load(fr.RUNS / f"traj_{idx:04d}.npy", mmap_mode="r")
        snaps = np.flatnonzero(ssl.times_for_traj(tr) >= ssl.T_MIN_GYR - 1e-9)
        tr = np.asarray(tr[keep][:, snaps, :2], dtype=float)
        sel = {tol: (np.abs(ratio - 2) <= tol) & (g("r_apo") < 7) for tol in (0.2, 0.1)}
        title = (f"design point {idx} ({lab}): Ω_b {p.Omega_abs:.1f}, φ_b {p.phi_b_deg:.1f}, S {np.exp(p.lnS):.2f}, bar_frac {np.exp(p.lnf):.2f}, "
                 f"R0 {p.R0:.2f}")
        a = ax[row, 0]
        for tol, col in ((0.2, BLUE_RAMP[4]), (0.1, ACCENT)):
            v = Ra[sel[tol]]
            p995 = np.percentile(v, 99.5)
            a.hist(v, bins=np.arange(0, 7.01, 0.1), histtype="step", color=col, lw=1.8,
                   label=f"tol {tol}: n {sel[tol].sum()} ({100 * sel[tol].mean():.1f}%), p95 {np.percentile(v, 95):.2f}, p99.5 {p995:.2f} kpc")
            a.axvline(p995, color=col, ls="--", lw=1.2)
        a.set(xlabel="R_apo of x1 orbits [kpc]", ylabel="orbits per 0.1 kpc", yscale="log", xlim=(0, 7))
        a.set_title(title, fontsize=9, loc="left")
        a.legend(frameon=False, fontsize=8, loc="upper right")
        panels = [(sel[0.2], "all x1 orbits, tol 0.2", np.percentile(Ra[sel[0.2]], 99.5)),
                  (sel[0.1], "all x1 orbits, tol 0.1", np.percentile(Ra[sel[0.1]], 99.5)),
                  (sel[0.2] & (Ra > 6), "x1 orbits with R_apo > 6 kpc only (tol 0.2)", None)]
        for k, (m, t, rad) in enumerate(panels):
            a = ax[row, k + 1]
            xy = tr[m].reshape(-1, 2)
            H, _, _ = np.histogram2d(xy[:, 0], xy[:, 1], bins=[e, e])
            if H.max() > 0:
                im = a.imshow(np.ma.masked_equal(H, 0).T, origin="lower", extent=[-LIM, LIM, -LIM, LIM], cmap=CMAP_SEQ_W,
                              norm=LogNorm(0.5, max(H.max(), 2)), interpolation="nearest")
                fig.colorbar(im, ax=a, shrink=0.8, label="samples per pixel")
            if rad:
                a.add_patch(plt.Circle((0, 0), rad, fill=False, color=INK, lw=1.2, ls="--"))
            a.set(xlabel="x [kpc] (bar major axis)", ylabel="y [kpc]", aspect="equal", xlim=(-LIM, LIM), ylim=(-LIM, LIM))
            a.set_title(f"{t}: {m.sum()} orbit{'' if m.sum() == 1 else 's'}" + (f"; circle = p99.5 {rad:.2f} kpc" if rad else ""), fontsize=9)
    fig.suptitle("Gaia DR4 Miras (log P ≤ 2.6), Hunter+24, bar + solar frame free: x1 orbits (|Ω_R/Ω_x − 2| ≤ tol, r_apo < 7 kpc; "
                 "Zhang et al. 2024) — apocentre distribution and stacked density (t 0.30–1.0 Gyr, bar frame)", fontsize=11, x=0.01, ha="left")
    savefig(fig, "dr4_mira_hunter24_x1_orbits_apocentres_and_stacked_density")


if __name__ == "__main__":
    main()
