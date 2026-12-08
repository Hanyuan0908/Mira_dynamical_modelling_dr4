"""Is the positive v_R tail on the far side of the publication map (x ~ 2-7, y ~ 1-6 kpc) made by the smoothing? (user, 2026-12-08: "Is the
smooth too big? The positive vR tail at the far side is huge")

Same stars as plot_dr4_mira_bar_kinematic_maps_publication.py (adopted catalogue, |z| < 3 kpc, ring level, 5-sigma kinematic outliers removed).
  1. No smoothing: mean v_R of the stars (and its standard error) in 2 x 2 kpc boxes along the tail, and in the point-symmetric boxes
     (-x, -y) on the near side, where an m = 2 bar pattern should have the same sign and size.
  2. Smoothing scale: the adaptive Gaussian bandwidth h in the tail region (current N_eff target 150), and the v_R map recomputed with targets
     N_eff 50 and 20 (h floor 0.1 kpc) and as plain 0.5 kpc pixel means (>= 5 stars): area with v_R > 15 km/s in the far-side quadrant
     (x > 0, y > 0, 3 < R < 8 kpc) and its point mirror (x < 0, y < 0).
Figure: v_R maps for the four smoothings with the +-15 km/s contours and the boxes.
  figures/paper/checks/dr4_mira_vR_map_far_side_tail_vs_smoothing_scale.png
Run: python scripts/test_mira_far_side_vR_tail_smoothing.py
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import plot_dr4_mira_bar_kinematic_maps_publication as P
from common import INK, INK_2, set_style, savefig
from plot_dr4_mira_face_on_maps_m_above_0_residuals import CAT, ring_m0
from dr4_mira_kinematic_maps_deconvolved_zhang2024 import mc_errors

BOXES = [("T1", (2, 4, 1, 3)), ("T2", (3.5, 5.5, 2.5, 4.5)), ("T3", (5, 7, 3.5, 5.5))]


def load():
    c_ = pd.read_csv(CAT, low_memory=False)
    g = c_[c_["in_galactic_6d_sample"]].reset_index(drop=True)
    err = mc_errors(g)
    s = g[g["z"].abs() < P.ZMAX].merge(err[["source_id", "e_vR"]], on="source_id", how="left", validate="one_to_one").reset_index(drop=True)
    s["e2_vR"] = s["e_vR"] ** 2
    s["frac"] = np.abs(s["vR"]) / np.hypot(s["vx"], s["vy"])
    lev, _ = ring_m0(s, "vphi", np.ones(500), "median")
    s["dvphi"] = s["vphi"] - lev
    s = s[np.isfinite(s["dvphi"])].reset_index(drop=True)
    bad = P.flag_outliers(s[["x", "y"]].to_numpy(), s["vR"].to_numpy(), s["vphi"].to_numpy())
    return s[~bad].reset_index(drop=True)


def area_above(X, Y, M, thr=15.0, step=P.STEP):
    R = np.hypot(X, Y)
    ring = (R > 3) & (R < 8) & np.isfinite(M)
    far = ring & (X > 0) & (Y > 0)
    near = ring & (X < 0) & (Y < 0)
    return (M[far] > thr).sum() * step ** 2, (M[near] > thr).sum() * step ** 2


def main():
    s = load()
    x, y, vR = s["x"].to_numpy(), s["y"].to_numpy(), s["vR"].to_numpy()
    print(f"{len(s):,} stars (|z| < {P.ZMAX:g}, outliers removed)")
    print("1. no smoothing: mean v_R in 2 x 2 kpc boxes along the far-side tail and in their point mirrors (-x, -y):")
    for name, (x0, x1, y0, y1) in BOXES:
        out = []
        for sgn, side in [(1, "far"), (-1, "near mirror")]:
            m = (sgn * x > x0) & (sgn * x < x1) & (sgn * y > y0) & (sgn * y < y1)
            out.append(f"{side} {vR[m].mean():+.1f} +- {vR[m].std() / np.sqrt(m.sum()):.1f} [{int(m.sum())}]")
        print(f"  {name} (x {x0}..{x1}, y {y0}..{y1}): " + "; ".join(out))

    c = np.arange(-P.LIM - 1, P.LIM + 1 + 1e-9, P.STEP)
    variants = {}
    for lab, neff, hmin in [("N_eff 150 (publication)", 150, 0.2), ("N_eff 50", 50, 0.1), ("N_eff 20", 20, 0.1)]:
        P.N_EFF, P.H_MIN, P.NEFF_MIN = neff, hmin, min(50, neff * 0.6)
        H = P.bandwidth_map(x, y, c)
        X, Y, mp = P.kernel_maps(s, c, H)
        R = np.hypot(X, Y)
        tail = (X > 2) & (X < 7) & (Y > 1) & (Y < 6)
        a_far, a_near = area_above(X, Y, mp["vR"])
        variants[lab] = (X, Y, mp["vR"])
        print(f"2. {lab}: h in the tail region median {np.median(H[tail]):.2f} kpc (FWHM {2.355 * np.median(H[tail]):.2f}), range "
              f"{H[tail].min():.2f}-{H[tail].max():.2f}; area with v_R > 15 km/s at 3 < R < 8: far quadrant {a_far:.1f} kpc^2, near mirror {a_near:.1f} kpc^2")
    # plain 0.5 kpc pixels
    e = (np.arange(-24, 26) - 0.5) * 0.5
    n = np.histogram2d(x, y, bins=[e, e])[0]
    sm = np.histogram2d(x, y, bins=[e, e], weights=vR)[0]
    with np.errstate(invalid="ignore", divide="ignore"):
        pix = np.where(n >= 5, sm / n, np.nan)
    cc = 0.5 * (e[1:] + e[:-1])
    Xp, Yp = np.meshgrid(cc, cc, indexing="ij")
    a_far, a_near = area_above(Xp, Yp, pix, step=0.5)
    variants["0.5 kpc pixels (no kernel)"] = (Xp, Yp, pix)
    print(f"2. 0.5 kpc pixels (>= 5 stars): area with v_R > 15 km/s at 3 < R < 8: far quadrant {a_far:.1f} kpc^2, near mirror {a_near:.1f} kpc^2")

    set_style()
    fig, axs = plt.subplots(1, 4, figsize=(17, 4.6), sharey=True)
    for ax, (lab, (X, Y, M)) in zip(axs, variants.items()):
        st = X[1, 0] - X[0, 0]
        ed = np.concatenate([X[:, 0] - st / 2, [X[-1, 0] + st / 2]])
        im = ax.pcolormesh(ed, ed, M.T, cmap=P.CMAP_DIV, vmin=-40, vmax=40, rasterized=True)
        ax.contour(X[:, 0], X[:, 0], M.T, levels=[-15, 15], colors=[P.CMAP_DIV(0.0), P.CMAP_DIV(1.0)], linewidths=1.0)
        for name, (x0, x1, y0, y1) in BOXES:
            for sgn in (1, -1):
                ax.add_patch(plt.Rectangle((min(sgn * x0, sgn * x1), min(sgn * y0, sgn * y1)), x1 - x0, y1 - y0, fill=False, ec=INK, lw=0.8))
        P.decorate(ax)
        ax.set_title(lab, fontsize=11)
        ax.set_xlabel(r"$x$ [kpc]")
    axs[0].set_ylabel(r"$y$ [kpc]")
    fig.colorbar(im, ax=axs, fraction=0.012, pad=0.01, label=r"$\langle v_R \rangle$ [km s$^{-1}$]")
    fig.text(0.01, 0.0, "Boxes: T1-T3 along the far-side tail and their point mirrors on the near side. Contours: ±15 km/s on each map as shown "
             "(no extra smoothing).", fontsize=9, color=INK_2)
    savefig(fig, "paper/checks/dr4_mira_vR_map_far_side_tail_vs_smoothing_scale")


if __name__ == "__main__":
    main()
