"""Publication version of the Mira bar kinematic maps: <v_R>, the m > 0 part of v_phi, sigma_R and <|v_R| / sqrt(v_x^2 + v_y^2)>, smoothed
with an adaptive GAUSSIAN kernel (user, 2026-12-08: "the previous smoothed version was not good as you can see little circle spots in the
maps especially sigma_R. Do we have better ways to smooth the figure?").

Why the circles (hypothesis, tested by comparing the maps): the earlier kernel (dr4_mira_kinematic_maps_deconvolved_adaptive_kernel.py) was a
top-hat of radius clip(d_50, 0.25, 0.75 kpc) - a star switches fully on or off when a node's circle crosses it, so one star with an extreme
velocity draws a ring of one kernel radius around itself, most visibly in the dispersion. Here:
  1. Outlier removal: a star is dropped if its v_R or v_phi lies more than 5 robust sd (1.4826 MAD) from the median of its 200 nearest
     neighbours in (x, y) (bad RVs / distances); the number is printed.
  2. Gaussian weights w = exp(-d^2 / 2h^2) (truncated at 3h) with a smoothly varying bandwidth (balloon estimator): h(x) = clip(sqrt(N_EFF /
     (4 pi n(x))), H_MIN, H_MAX), n(x) the star density per kpc^2 on a 0.1 kpc grid smoothed with a 0.5 kpc Gaussian; 4 pi h^2 n is the
     effective number (sum w)^2 / sum w^2 of a Gaussian kernel. N_EFF 300 (150 until 2026-12-16), H_MIN 0.2 kpc (FWHM 0.47 kpc, about the old 0.5 kpc pixel),
     H_MAX 0.8 kpc. Nodes every 0.1 kpc; nodes with N_eff < 50 are left blank.
  3. Per node: <v_R> and <v_phi - <v_phi>_{m=0}(R)> = kernel-weighted means; sigma_R deconvolved in the moment form of Zhang et al. (2024):
     sigma*^2 = Var_w(v_R) / (1 - sum w^2 / (sum w)^2) - <e_vR^2>_w (floored at 0; e_vR the Monte Carlo per-star errors of
     dr4_mira_kinematic_maps_deconvolved_zhang2024.py); <|v_R| / v_xy> = weighted mean of the per-star ratio, v_xy = sqrt(v_x^2 + v_y^2).
     Ring level <v_phi>_{m=0}(R): equal-weight mean over 24 azimuthal sectors of the sector medians per 0.5 kpc ring.
Data: the adopted catalogue (LMC W = Ks - 0.686 (J - Ks) distances) PLUS the DR4-readmitted Mira candidates (since 2026-12-16, user: "Update
the density and kinematic map plots with our new sample"; data/..._plus_dr4_readmitted.csv from make_dr4_mira_samples_plus_dr4_readmitted.py;
49,373 + 3,317 Galactic 6D stars), in_galactic_6d_sample, |z| < 3 kpc. Caches and per-star errors: files with _plus_dr4_readmitted.
Checks printed: v_R m = 2 at R 1-4 kpc from the map (as before: old pixels 20.0 km/s at -19.2 deg, top-hat kernel 20.1 at -19.7 deg); noise =
robust sd of each map's residual from a per-1-kpc-ring m = 0, 2, 4 model at R 6-10 kpc (old pixels / top-hat kernel: V_R 13.1 / 8.6,
sigma_R 12.3 / 11.1 km/s); the same for the Gaussian kernel without the outlier removal.
Figure (PNG and PDF): figures/paper/dr4_mira_bar_kinematic_maps_vR_vphi_m_above_0_sigmaR_vR_fraction_gaussian_kernel.{png,pdf}
Version with v_R contours only (user, 2026-12-08): --vr-contours writes ..._with_vR_contours.{png,pdf}, one contour at +-20 km/s on panel (a) (drawn at +-10/20, +-25, +-15 first), alpha 0.5, red
(coolwarm's top colour) for positive and blue (its bottom colour) for negative, traced on the 0.3 kpc-smoothed map; the plain version is
kept as the main file.
Contours (off by default since the user asked to remove them, 2026-12-08; DRAW_CONTOURS = True restores them) (user, 2026-12-08: "add a contour to each panel"): iso-lines of each panel's own quantity, (a), (b) +-10, +-20 km/s (negative
dashed in the first version), (c) 60, 80, 100 km/s, (d) 0.2-0.5, each line in its level's colour-map colour, darkened (L* >= 50) or lightened
(L* < 50) for contrast (user: "with colour following the corresponding colour map"; a white-edged version in the exact level colour was
invisible against the same-coloured background), traced on the map smoothed by a further 0.3 kpc Gaussian (normalised convolution that ignores
empty nodes) and marked on the colour bars; the colours are the unsmoothed maps.
Panel (d): viridis, 0.1-0.6 (user, 2026-12-08). Dotted circle: R = 5 kpc. Fonts: common.set_style (Times New Roman, larger labels). The computed maps are cached in data/dr4_mira_bar_kinematic_maps_gaussian_kernel_outliers
_removed.npz; --replot restyles from the cache.
--binning adaptive (user, 2026-12-08: "reduce the smooth ... adaptive binning that we expand the pixel size if the sample in the cell is
too sparse"): no kernel; nested pixels of 0.25 / 0.5 / 1 / 2 kpc, each 0.25 kpc pixel taking the smallest block whose <v_R> has a standard
error <= 8 km/s (and >= 20 stars; first version: a fixed 40 stars); same
outlier removal and per-block statistics (sigma_R: variance x N/(N-1) minus <e^2>). -> ..._adaptive_bins{,_with_vR_contours}.{png,pdf};
cache data/dr4_mira_bar_kinematic_maps_adaptive_bins_outliers_removed.npz.
Layout (user, 2026-12-08): the four panels in one row, colour bars below each (LAYOUT = "row"; "2x2" restores the first layout).
Run: python scripts/plot_dr4_mira_bar_kinematic_maps_publication.py [--binning gaussian | adaptive] [--replot] [--vr-contours]
"""
import argparse

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree

from common import CMAP_SIGMA, ACCENT, INK, INK_2, R0_KPC, DATA_DIR, set_style, savefig
from plot_dr4_mira_face_on_maps_m_above_0_residuals import CAT as CAT_ADOPTED, ring_m0
import dr4_mira_kinematic_maps_deconvolved_zhang2024 as ZH
from dr4_mira_kinematic_maps_deconvolved_zhang2024 import mc_errors

# the NEW sample (user, 2026-12-16: "Update the density and kinematic map plots with our new sample"): the catalogue + the DR4-readmitted
# Mira candidates (make_dr4_mira_samples_plus_dr4_readmitted.py); per-star velocity errors and computed maps in their own files so the
# caches of the original catalogue stay valid
CAT = CAT_ADOPTED.with_name(CAT_ADOPTED.stem + "_plus_dr4_readmitted.csv")
ZH.ERR_FILE = DATA_DIR / (CAT.stem + "_velocity_errors_mc.csv")
from dr4_mira_6d_and_kinematic_maps_mira_lc_vlos import robust_sd, BAR_DEG

ZMAX, LIM, STEP = 3.0, 10.0, 0.1
# N_EFF 300 (was 150; user, 2026-12-16: "There is a little red dot in the upper right quadrupole feature ... Can we remove that problem?"):
# the dot was +46.7 +- 5.9 km/s at (2.3, 1.0) kpc against +19 around it, one kernel at h = 0.20 kpc; N_EFF 300 gives h 0.28 there, the
# excess drops to 16.8, the roughness inside R 5 kpc 4.35 -> 2.69 km/s, and v_R m = 2 (R 1-4) stays 22.4 vs 22.5 km/s
# (check_kinematic_map_red_spot_kernel_bandwidth.py); H_MIN 0.3 instead also removes it but lowers m = 2 to 21.9
N_EFF, H_MIN, H_MAX, NEFF_MIN, K_OUT, OUT_SIG = 300, 0.2, 0.8, 50, 200, 5.0
CMAP_DIV = mpl.colormaps["coolwarm"].copy()
CMAP_DIV.set_bad((0, 0, 0, 0))
CMAP_FRAC = mpl.colormaps["viridis"].copy()                 # panel (d) (user, 2026-12-08: change its colour map)
CMAP_FRAC.set_bad((0, 0, 0, 0))
FRAC_RANGE = (0.1, 0.6)                                     # 0.8 tried, then reset to 0.6 (user, 2026-12-08)
CACHE = DATA_DIR / "dr4_mira_bar_kinematic_maps_gaussian_kernel_outliers_removed_plus_dr4_readmitted.npz"   # computed maps, for --replot
LAYOUT = "row"                                              # "row": 1 x 4 with colour bars below (user, 2026-12-08); "2x2": the first layout


def flag_outliers(xy, vR, vphi):
    tree = cKDTree(xy)
    _, idx = tree.query(xy, k=K_OUT + 1)
    idx = idx[:, 1:]
    bad = np.zeros(len(xy), bool)
    for v in (vR, vphi):
        nb = v[idx]
        med = np.median(nb, axis=1)
        sd = 1.4826 * np.median(np.abs(nb - med[:, None]), axis=1)
        bad |= np.abs(v - med) > OUT_SIG * sd
    return bad


def bandwidth_map(x, y, c):
    e = np.concatenate([c - STEP / 2, [c[-1] + STEP / 2]])
    n = np.histogram2d(x, y, bins=[e, e])[0] / STEP ** 2              # stars per kpc^2
    n = gaussian_filter(n, 0.5 / STEP)
    with np.errstate(divide="ignore"):
        h = np.sqrt(N_EFF / (4 * np.pi * n))
    return np.clip(np.nan_to_num(h, nan=H_MAX, posinf=H_MAX), H_MIN, H_MAX)


def kernel_maps(s, c, H):
    xy = s[["x", "y"]].to_numpy()
    tree = cKDTree(xy)
    X, Y = np.meshgrid(c, c, indexing="ij")
    out = {k: np.full(X.shape, np.nan) for k in ["neff", "vR", "dvphi", "sigR", "frac", "err_share"]}
    vR, dvp, e2, frac = (s[k].to_numpy() for k in ["vR", "dvphi", "e2_vR", "frac"])
    for i in range(X.shape[0]):
        for j in range(X.shape[1]):
            if np.hypot(X[i, j], Y[i, j]) > LIM * 1.42:
                continue
            h = H[i, j]
            idx = tree.query_ball_point((X[i, j], Y[i, j]), 3 * h)
            if len(idx) < 10:
                continue
            idx = np.asarray(idx)
            d2 = (xy[idx, 0] - X[i, j]) ** 2 + (xy[idx, 1] - Y[i, j]) ** 2
            w = np.exp(-0.5 * d2 / h ** 2)
            W, W2 = w.sum(), (w ** 2).sum()
            neff = W ** 2 / W2
            out["neff"][i, j] = neff
            if neff < NEFF_MIN:
                continue
            m = np.sum(w * vR[idx]) / W
            var = np.sum(w * (vR[idx] - m) ** 2) / W / (1 - W2 / W ** 2)
            out["vR"][i, j] = m
            me2 = np.sum(w * e2[idx]) / W
            out["sigR"][i, j] = np.sqrt(max(var - me2, 0))
            out["err_share"][i, j] = me2 / var                           # share of the observed variance due to the errors
            out["dvphi"][i, j] = np.sum(w * dvp[idx]) / W
            out["frac"][i, j] = np.sum(w * frac[idx]) / W
    return X, Y, out


def m024(X, Y, M, rlo, rhi):
    R, ph = np.hypot(X, Y), np.arctan2(Y, X)
    k = np.isfinite(M) & (R >= rlo) & (R < rhi)
    A = np.column_stack([np.ones(k.sum()), np.cos(2 * ph[k]), np.sin(2 * ph[k]), np.cos(4 * ph[k]), np.sin(4 * ph[k])])
    a = np.linalg.lstsq(A, M[k], rcond=None)[0]
    return np.hypot(a[1], a[2]), (0.5 * np.degrees(np.arctan2(a[2], a[1])) - 45 + 90) % 180 - 90


def ring_residual_sd(X, Y, M, rlo=6, rhi=10):
    R, ph = np.hypot(X, Y), np.arctan2(Y, X)
    res = []
    for lo in np.arange(rlo, rhi, 1.0):
        k = np.isfinite(M) & (R >= lo) & (R < lo + 1)
        A = np.column_stack([np.ones(k.sum()), np.cos(2 * ph[k]), np.sin(2 * ph[k]), np.cos(4 * ph[k]), np.sin(4 * ph[k])])
        res.append(M[k] - A @ np.linalg.lstsq(A, M[k], rcond=None)[0])
    return robust_sd(np.concatenate(res))


def decorate(ax):
    a = np.radians(BAR_DEG)
    ax.plot([-5 * np.cos(a), 5 * np.cos(a)], [5 * np.sin(a), -5 * np.sin(a)], color=INK, ls=(0, (5, 3)), lw=1.6, zorder=5)
    ax.plot(-R0_KPC, 0, marker="*", ms=9, color=ACCENT, mec=INK, mew=0.5, ls="none")
    ax.plot(0, 0, marker="+", ms=8, color=INK, mew=1.2, ls="none")
    ax.add_patch(plt.Circle((0, 0), 5.0, fill=False, ec=INK, lw=1.0, ls=(0, (1.5, 2))))          # R = 5 kpc (user, 2026-12-08)
    ax.set_xlim(-LIM, LIM)
    ax.set_ylim(-LIM, LIM)
    ax.set_aspect("equal")
    ax.set_xticks([-10, -5, 0, 5, 10])
    ax.set_yticks([-10, -5, 0, 5, 10])


def load_stars():
    """The stars of the maps (|z| < ZMAX, with a ring level) and the 5-sigma kinematic-outlier flag."""
    c_ = pd.read_csv(CAT, low_memory=False)
    g = c_[c_["in_galactic_6d_sample"]].reset_index(drop=True)
    err = mc_errors(g)
    s = g[g["z"].abs() < ZMAX].merge(err[["source_id", "e_vR"]], on="source_id", how="left", validate="one_to_one").reset_index(drop=True)
    s["e2_vR"] = s["e_vR"] ** 2
    s["frac"] = np.abs(s["vR"]) / np.hypot(s["vx"], s["vy"])
    lev, _ = ring_m0(s, "vphi", np.ones(500), "median")
    s["dvphi"] = s["vphi"] - lev
    s = s[np.isfinite(s["dvphi"])].reset_index(drop=True)
    xy = s[["x", "y"]].to_numpy()
    bad = flag_outliers(xy, s["vR"].to_numpy(), s["vphi"].to_numpy())
    print(f"{CAT.name}: |z| < {ZMAX:g}: {len(s):,} Miras with a ring level; kinematic outliers (> {OUT_SIG:g} robust sd from the {K_OUT} nearest "
          f"neighbours in v_R or v_phi): {int(bad.sum()):,} ({100 * bad.mean():.2f}%), median |v_R| of them {np.median(np.abs(s.loc[bad, 'vR'])):.0f} km/s")
    return s, bad


ADAPT_LEVELS = (0.25, 0.5, 1.0, 2.0)                       # nested pixel sizes (kpc) of the adaptive binning
ADAPT_NMIN = 20                                             # minimum stars in any block
ADAPT_SE_MAX = 8.0                                          # km/s: a pixel is used if the standard error of its <v_R> is <= this, else its parent
                                                            # block (first version: a fixed 40 stars, which left 0.25 kpc pixels with ~16 km/s
                                                            # errors in the bar region, where sigma_R ~ 100 km/s)
CACHE_ADAPT = DATA_DIR / "dr4_mira_bar_kinematic_maps_adaptive_bins_outliers_removed_plus_dr4_readmitted.npz"


def adaptive_maps(s):
    """Adaptive binning without a kernel (user, 2026-12-08: "reduce the smooth ... expand the pixel size if the sample in the cell is too
    sparse"): nested grids anchored at the Galactic centre's corner, edges at multiples of 0.25 / 0.5 / 1 / 2 kpc; every 0.25 kpc pixel takes
    the statistics of the smallest block containing it whose <v_R> has a standard error <= ADAPT_SE_MAX (and >= ADAPT_NMIN stars); the 2 kpc
    block is used whenever it has >= ADAPT_NMIN stars; blank otherwise."""
    x, y = s["x"].to_numpy(), s["y"].to_numpy()
    q = {"vR": s["vR"].to_numpy(), "e2": s["e2_vR"].to_numpy(), "dvphi": s["dvphi"].to_numpy(), "frac": s["frac"].to_numpy()}
    half = LIM + 2.0
    base = ADAPT_LEVELS[0]
    nb = int(round(2 * half / base))
    sums = []
    for size in ADAPT_LEVELS:
        e = np.arange(-half, half + 1e-9, size)
        h = lambda w=None: np.histogram2d(x, y, bins=[e, e], weights=w)[0]
        sums.append(dict(n=h(), vR=h(q["vR"]), vR2=h(q["vR"] ** 2), e2=h(q["e2"]), dvphi=h(q["dvphi"]), frac=h(q["frac"])))
    out = {k: np.full((nb, nb), np.nan) for k in ["vR", "dvphi", "sigR", "frac", "level", "n", "se"]}
    ib = np.arange(nb)
    I, J = np.meshgrid(ib, ib, indexing="ij")
    done = np.zeros((nb, nb), bool)
    for size, S in zip(ADAPT_LEVELS, sums):
        f = int(round(size / base))
        n = S["n"][I // f, J // f]
        with np.errstate(invalid="ignore", divide="ignore"):
            mean_ = S["vR"][I // f, J // f] / n
            se = np.sqrt((S["vR2"][I // f, J // f] / n - mean_ ** 2) / np.maximum(n - 1, 1))
        last = size == ADAPT_LEVELS[-1]
        use = (~done) & (n >= ADAPT_NMIN) & ((se <= ADAPT_SE_MAX) | last)       # the largest block is used if it has >= ADAPT_NMIN stars
        if not use.any():
            continue
        g = lambda k: S[k][I // f, J // f][use]
        nn = n[use]
        m = g("vR") / nn
        var = (g("vR2") / nn - m ** 2) * nn / (nn - 1)
        out["vR"][use] = m
        out["sigR"][use] = np.sqrt(np.maximum(var - g("e2") / nn, 0))
        out["dvphi"][use] = g("dvphi") / nn
        out["frac"][use] = g("frac") / nn
        out["level"][use] = size
        out["n"][use] = nn
        out["se"][use] = se[use]
        done |= use
    c = -half + base * (ib + 0.5)
    return c, out


def compute(binning="gaussian"):
    s, bad = load_stars()
    if binning == "adaptive":
        c, mp = adaptive_maps(s[~bad].reset_index(drop=True))
        X, Y = np.meshgrid(c, c, indexing="ij")
        R = np.hypot(X, Y)
        print(f"\nadaptive bins (SE(<v_R>) <= {ADAPT_SE_MAX:g} km/s, >= {ADAPT_NMIN} stars; sizes {ADAPT_LEVELS} kpc): pixel size used, share of the mapped area by radius:")
        for lo, hi in [(0, 2), (2, 4), (4, 6), (6, 8), (8, 10)]:
            m = np.isfinite(mp["vR"]) & (R >= lo) & (R < hi)
            print(f"  R {lo}-{hi}: " + ", ".join(f"{sz:g} kpc {100 * np.mean(mp['level'][m] == sz):.0f}%" for sz in ADAPT_LEVELS))
        for lo, hi in [(0, 2), (2, 4), (4, 6), (6, 8), (8, 10)]:
            m = np.isfinite(mp["vR"]) & (R >= lo) & (R < hi)
            print(f"    R {lo}-{hi}: stars per pixel block median {np.median(mp['n'][m]):.0f}; SE(<v_R>) median {np.median(mp['se'][m]):.1f} km/s, "
                  f"max {np.max(mp['se'][m]):.1f}")
        far = np.isfinite(mp["vR"]) & (X > 2) & (X < 7) & (Y > 1) & (Y < 6)
        print(f"  far-side tail region (x 2-7, y 1-6): pixel sizes " + ", ".join(f"{sz:g} kpc {100 * np.mean(mp['level'][far] == sz):.0f}%" for sz in ADAPT_LEVELS))
        a, nd = m024(X, Y, mp["vR"], 1, 4)
        # the Gaussian-kernel reference numbers of the SAME sample, from its cache (they were hard-coded for the original catalogue)
        gk = np.load(CACHE) if CACHE.exists() else {}
        ref_m2 = (f"Gaussian kernel: {gk['summary_m2'][0]:.1f} at {gk['summary_m2'][1]:+.1f}" if "summary_m2" in gk
                  else "Gaussian kernel: not computed for this sample")
        ref_ns = (("Gaussian kernel: " + ", ".join(f"{k} {v:.3g}" for k, v in zip(["vR", "dvphi", "sigR", "frac"], gk["summary_noise"])))
                  if "summary_noise" in gk else "Gaussian kernel: not computed for this sample")
        print(f"  V_R m = 2 at R 1-4 kpc (map): {a:.1f} km/s at {nd:+.1f} deg ({ref_m2})")
        print("  noise (robust sd of the residual from a per-ring m = 0, 2, 4 model, R 6-10 kpc): " +
              ", ".join(f"{k} {ring_residual_sd(X, Y, mp[k]):.3g}" for k in ["vR", "dvphi", "sigR", "frac"]) + f" ({ref_ns})")
        np.savez_compressed(CACHE_ADAPT, c=c, **mp)
        print(f"wrote {CACHE_ADAPT}")
        plot(c, mp, step=ADAPT_LEVELS[0], name_suffix="_adaptive_bins")
        return
    c = np.arange(-LIM - 1, LIM + 1 + 1e-9, STEP)
    res = {}
    for lab, ss in [("all stars", s), ("outliers removed", s[~bad].reset_index(drop=True))]:
        H = bandwidth_map(ss["x"].to_numpy(), ss["y"].to_numpy(), c)
        X, Y, mp = kernel_maps(ss, c, H)
        res[lab] = (X, Y, mp, H)
        R = np.hypot(X, Y)
        print(f"\n{lab}: bandwidth h median {np.median(H[R < 2]):.2f} (R < 2) / {np.median(H[(R > 4) & (R < 6)]):.2f} (R 4-6) / "
              f"{np.median(H[(R > 8) & (R < 10)]):.2f} (R 8-10) kpc; nodes with N_eff >= {NEFF_MIN}: {int(np.isfinite(mp['vR']).sum()):,}")
        a, nd = m024(X, Y, mp["vR"], 1, 4)
        print(f"  V_R m = 2 at R 1-4 kpc (map): {a:.1f} km/s at {nd:+.1f} deg; per 1 kpc ring: " +
              "; ".join(f"R {lo}-{lo + 1}: {m024(X, Y, mp['vR'], lo, lo + 1)[0]:.1f} at {m024(X, Y, mp['vR'], lo, lo + 1)[1]:+.0f}" for lo in range(0, 6)))
        print("  noise (robust sd of the residual from a per-ring m = 0, 2, 4 model, R 6-10 kpc): " +
              ", ".join(f"{k} {ring_residual_sd(X, Y, mp[k]):.3g}" for k in ["vR", "dvphi", "sigR", "frac"]))
        es = mp["err_share"]
        print("  share of the observed v_R variance due to the measurement errors, median: " +
              "; ".join(f"R {lo}-{hi}: {np.nanmedian(es[(R >= lo) & (R < hi)]):.2f}" for lo, hi in [(0, 0.5), (0.5, 1), (1, 2), (2, 4), (4, 8), (8, 10)]))
        f = np.isfinite(mp["sigR"])
        print(f"  sigma*_R: percentiles 1/50/99 {np.percentile(mp['sigR'][f], [1, 50, 99]).round(1)}; nodes at 0 (variance below the errors): "
              f"{int((mp['sigR'][f] == 0).sum())}; <|v_R|/v_xy> percentiles 2/50/98 {np.percentile(mp['frac'][f], [2, 50, 98]).round(3)}")

    X, Y, mp, H = res["outliers removed"]
    summary_m2 = np.array(m024(X, Y, mp["vR"], 1, 4))
    summary_noise = np.array([ring_residual_sd(X, Y, mp[k]) for k in ["vR", "dvphi", "sigR", "frac"]])
    np.savez_compressed(CACHE, c=c, H=H, summary_m2=summary_m2, summary_noise=summary_noise, **mp)
    print(f"wrote {CACHE}")
    plot(c, mp)


CONTOUR_LEVELS = {"(a)": [-20, -10, 10, 20], "(b)": [-20, -10, 10, 20], "(c)": [60, 80, 100], "(d)": [0.2, 0.3, 0.4, 0.5]}
CONTOUR_SMOOTH = 0.3                                        # kpc, extra Gaussian smoothing of the map used only to trace the contours
DRAW_CONTOURS = False
VR_CONTOUR_LEVELS = [-20, -10, 10, 20]                      # the v_R-contour version (user, 2026-12-08: ±25, ±15, ±20, then ±10 and ±20)                                       # contours tried and removed (user, 2026-12-08: "remove the contour")


def contrast_shade(rgba):
    """The colour-map colour of a contour level, darkened if light and lightened if dark, so the line keeps the map's hue but
    stands out from the background (which has exactly that colour along the line)."""
    rgb = np.array(rgba[:3])
    lin = np.where(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4)
    Y = lin @ [0.2126, 0.7152, 0.0722]
    Lstar = 116 * Y ** (1 / 3) - 16 if Y > 0.008856 else 903.3 * Y
    return tuple(rgb * 0.5) if Lstar >= 50 else tuple(rgb + (1 - rgb) * 0.55)


def nan_smooth(M, sig_pix):
    """Gaussian smoothing that ignores empty (NaN) nodes (normalised convolution); empty nodes stay empty."""
    ok = np.isfinite(M)
    num = gaussian_filter(np.where(ok, M, 0.0), sig_pix)
    den = gaussian_filter(ok.astype(float), sig_pix)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = num / den
    out[~ok] = np.nan
    return out


def plot(c, mp, vr_contours=False, step=STEP, name_suffix=""):
    edges = np.concatenate([c - step / 2, [c[-1] + step / 2]])
    set_style()
    # one row of four panels with the colour bars below (user, 2026-12-08); the 2 x 2 layout is kept behind LAYOUT = "2x2"
    if LAYOUT == "row":
        fig, row = plt.subplots(1, 4, figsize=(10.8, 3.9), sharex=True, sharey=True, constrained_layout=True)
        slots = list(row)
    else:
        fig, grid = plt.subplots(2, 2, figsize=(7.1, 5.9), sharex=True, sharey=True)
        slots = [grid[0, 0], grid[0, 1], grid[1, 0], grid[1, 1]]
    fr = mp["frac"][np.isfinite(mp["frac"])]
    print(f"<|v_R|/v_xy> map: min {fr.min():.3f}, 99.9% {np.percentile(fr, 99.9):.3f}, max {fr.max():.3f}; colour range {FRAC_RANGE}")
    panels = [(slots[0], mp["vR"], CMAP_DIV, (-40, 40), r"$\langle v_R \rangle$ [km s$^{-1}$]", "(a)"),
              (slots[1], mp["dvphi"], CMAP_DIV, (-40, 40), r"$\langle v_\phi \rangle - \langle v_\phi \rangle_{m=0}$ [km s$^{-1}$]", "(b)"),
              (slots[2], mp["sigR"], CMAP_SIGMA, (30, 130), r"$\sigma_R$ [km s$^{-1}$]", "(c)"),
              (slots[3], mp["frac"], CMAP_FRAC, FRAC_RANGE, r"$\langle |v_R| / v_{xy} \rangle$", "(d)")]
    for ax, M, cmap, (lo, hi), lab, tag in panels:
        im = ax.pcolormesh(edges, edges, M.T, cmap=cmap, vmin=lo, vmax=hi, rasterized=True, shading="flat")
        ext = "neither" if cmap is CMAP_DIV else ("min" if cmap is CMAP_FRAC and np.nanmax(M) <= hi else "both")
        if LAYOUT == "row":
            cb = fig.colorbar(im, ax=ax, location="bottom", aspect=22, pad=0.02, extend=ext)
            if cmap is CMAP_DIV:                               # unlabelled +-40 ends: "40" and "-40" of neighbouring bars touched; labels match the contours
                cb.set_ticks([-20, -10, 0, 10, 20])
        else:
            cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, extend=ext)
        cb.set_label(lab)
        if vr_contours and tag == "(a)":                       # v_R panel only: red positive, blue negative (user, 2026-12-08)
            Ms = nan_smooth(M, CONTOUR_SMOOTH / step)
            lv = VR_CONTOUR_LEVELS
            ok = np.isfinite(Ms) & (np.hypot(*np.meshgrid(c, c, indexing="ij")) < 5)
            print(f"smoothed v_R inside R = 5 kpc: min {np.nanmin(Ms[ok]):.1f}, max {np.nanmax(Ms[ok]):.1f} km/s; contours at {lv}")
            cs = ax.contour(c, c, Ms.T, levels=lv, colors=[CMAP_DIV(0.0) if v < 0 else CMAP_DIV(1.0) for v in lv], linewidths=1.2,
                            linestyles="solid", alpha=0.5)                # semi-transparent so the bar axis stays readable (user)
            cb.add_lines(cs)
        if DRAW_CONTOURS:
            Ms = nan_smooth(M, CONTOUR_SMOOTH / step)
            cols = [contrast_shade(cmap((lv - lo) / (hi - lo))) for lv in CONTOUR_LEVELS[tag]]
            cs = ax.contour(c, c, Ms.T, levels=CONTOUR_LEVELS[tag], colors=cols, linewidths=1.4, linestyles="solid")
            cb.add_lines(cs)
        decorate(ax)
        ax.text(0.04, 0.96, tag, transform=ax.transAxes, ha="left", va="top", fontsize=13, fontweight="bold", color=INK,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.7))
    if LAYOUT == "row":
        for ax in slots:
            ax.set_xlabel(r"$x$ [kpc]")
            ax.set_xticks([-10, -5, 0, 5, 10], ["", "$-5$", "0", "5", ""])   # unlabelled edges: "10" and "-10" of neighbours read as one string
        slots[0].set_ylabel(r"$y$ [kpc]")
    else:
        for ax in slots[2:]:
            ax.set_xlabel(r"$x$ [kpc]")
        for ax in slots[::2]:
            ax.set_ylabel(r"$y$ [kpc]")
        fig.tight_layout(h_pad=0.4, w_pad=1.6)
    base = "paper/dr4_mira_bar_kinematic_maps_vR_vphi_m_above_0_sigmaR_vR_fraction" + (name_suffix if name_suffix else "_gaussian_kernel")
    p = savefig(fig, base + ("_with_vR_contours" if vr_contours else ""))
    fig.savefig(p.with_suffix(".pdf"))
    print(f"saved {p.with_suffix('.pdf').name}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replot", action="store_true", help="restyle from the cached maps (data/...npz) without recomputing")
    ap.add_argument("--vr-contours", action="store_true", help="also write the version with +-10, +-20 km/s contours on the v_R panel only")
    ap.add_argument("--binning", choices=["gaussian", "adaptive"], default="gaussian",
                    help="gaussian: adaptive Gaussian kernel (first version); adaptive: nested 0.25-2 kpc pixels, no kernel")
    a = ap.parse_args()
    cache = CACHE if a.binning == "gaussian" else CACHE_ADAPT
    kw = {} if a.binning == "gaussian" else dict(step=ADAPT_LEVELS[0], name_suffix="_adaptive_bins")
    if a.replot and cache.exists():
        f = np.load(cache)
        mp = {k: f[k] for k in f.files if k not in ("c", "H", "summary_m2", "summary_noise")}
        plot(f["c"], mp, **kw)
        if a.vr_contours:
            plot(f["c"], mp, vr_contours=True, **kw)
    else:
        compute(a.binning)
        if a.vr_contours:
            f = np.load(cache)
            plot(f["c"], {k: f[k] for k in f.files if k not in ("c", "H", "summary_m2", "summary_noise")}, vr_contours=True, **kw)


if __name__ == "__main__":
    main()
