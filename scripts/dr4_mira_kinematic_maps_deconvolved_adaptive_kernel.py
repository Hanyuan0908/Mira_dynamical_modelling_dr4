"""Smoother Mira face-on kinematic maps: the Zhang et al. (2024) eq. 3 deconvolution evaluated with an adaptive kernel instead of fixed
0.5 kpc pixels (user, 2026-12-07: "the figure is still quite noisy ... sample more stars around a small region that doesn't affect the
pattern of the plot?").

Same data and per-star errors as dr4_mira_kinematic_maps_deconvolved_zhang2024.py (adopted catalogue, in_galactic_6d_sample, |z| < 3 kpc;
Monte Carlo velocity errors). Map nodes every 0.25 kpc; each node uses the stars within r = clip(d_K, R_MIN, R_MAX) of it in (x, y), d_K the
distance of its K-th nearest star (K = 50, R_MIN = 0.25, R_MAX = 0.75 kpc), at least N_MIN = 20 stars, else empty. Where the stars are dense
(the bar region) r stays at R_MIN, i.e. a 0.5 kpc wide aperture as the old pixels; only where they are sparse does it grow, to R_MAX at most.
Neighbouring nodes overlap (spacing 0.25 < 2 r), so adjacent values are correlated by construction.
Per node: eq. 3 maximum likelihood (Nelder-Mead) for V and sigma* of v_R, v_phi, v_z; panel (c) = V_phi minus the mean ring level of the
node's stars (ring levels as before: equal-weight mean of the 24 sector fits per 0.5 kpc ring).
Checks printed (old = the 0.5 kpc pixel maps of the earlier figure, recomputed here):
  - kernel radius by R; stars per node;
  - pattern: m = 0, 2, 4 fit of the V_R map against azimuth over the nodes/pixels at R 1-4 kpc (equal weight per area): amplitude and node,
    old vs new, and the per-star fit (test_dr4_mira_vR_quadrupole_vs_osarg.m2 at |z| < 3);
  - noise: robust sd of each map's residual from a smooth model (m = 0, 2, 4 per 1 kpc ring) at R 6-10 kpc, old vs new;
  - sigma* values below 20 km/s, old vs new.
Figure: figures/gaia_dr4_lpv/dr4_mira_face_on_kinematic_maps_deconvolved_zhang2024_adaptive_kernel_sigma_orange_coolwarm_lmc_wesenheit0686_relation_zmax3.png
Run: python scripts/dr4_mira_kinematic_maps_deconvolved_adaptive_kernel.py
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from scipy.spatial import cKDTree

from common import CMAP_SEQ, CMAP_SIGMA, INK_2, set_style, savefig
from dr4_mira_6d_and_kinematic_maps_mira_lc_vlos import decorate, BAR_DEG
from dr4_mira_kinematic_maps_deconvolved_zhang2024 import CAT, COMP, mc_errors, ml_fit, pixel_fits, ring_levels, pixel_mean_of
from plot_dr4_mira_face_on_maps_m_above_0_residuals import CMAP, NO_DATA_CW
import test_dr4_mira_vR_quadrupole_vs_osarg as q2

ZMAX, STEP, K, R_MIN, R_MAX, N_MIN = 3.0, 0.25, 50, 0.25, 0.75, 20


def kernel_maps(s, lev_vphi):
    xy = s[["x", "y"]].to_numpy()
    tree = cKDTree(xy)
    c = np.arange(-12, 12 + 1e-9, STEP)
    X, Y = np.meshgrid(c, c, indexing="ij")
    nodes = np.column_stack([X.ravel(), Y.ravel()])
    dk = tree.query(nodes, k=K)[0][:, -1]
    r = np.clip(dk, R_MIN, R_MAX)
    out = {k: np.full(len(nodes), np.nan) for k in ["N", "r", "V_vR", "S_vR", "V_vphi", "S_vphi", "V_vz", "S_vz", "lev"]}
    out["r"] = r
    vals = {q: s[q].to_numpy() for q in COMP}
    errs = {q: s[f"e_{q}"].to_numpy() for q in COMP}
    for i, (nd, rr) in enumerate(zip(nodes, r)):
        if np.hypot(*nd) > 12.2:
            continue
        idx = tree.query_ball_point(nd, rr)
        out["N"][i] = len(idx)
        if len(idx) < N_MIN:
            continue
        idx = np.asarray(idx)
        for q in COMP:
            V, S = ml_fit(vals[q][idx], errs[q][idx])
            out[f"V_{q}"][i], out[f"S_{q}"][i] = V, S
        out["lev"][i] = np.nanmean(lev_vphi[idx])
    return c, {k: v.reshape(X.shape) for k, v in out.items()}, X, Y


def m024_fit(X, Y, M, rlo, rhi):
    R, ph = np.hypot(X, Y), np.arctan2(Y, X)
    k = np.isfinite(M) & (R >= rlo) & (R < rhi)
    A = np.column_stack([np.ones(k.sum()), np.cos(2 * ph[k]), np.sin(2 * ph[k]), np.cos(4 * ph[k]), np.sin(4 * ph[k])])
    a = np.linalg.lstsq(A, M[k], rcond=None)[0]
    amp = np.hypot(a[1], a[2])
    node = (0.5 * np.degrees(np.arctan2(a[2], a[1])) - 45 + 90) % 180 - 90      # as m2(): 45 deg behind the maximum
    return amp, node, int(k.sum())


def ring_residual_sd(X, Y, M, rlo, rhi):
    R, ph = np.hypot(X, Y), np.arctan2(Y, X)
    res = []
    for lo in np.arange(rlo, rhi, 1.0):
        k = np.isfinite(M) & (R >= lo) & (R < lo + 1)
        if k.sum() < 10:
            continue
        A = np.column_stack([np.ones(k.sum()), np.cos(2 * ph[k]), np.sin(2 * ph[k]), np.cos(4 * ph[k]), np.sin(4 * ph[k])])
        a = np.linalg.lstsq(A, M[k], rcond=None)[0]
        res.append(M[k] - A @ a)
    res = np.concatenate(res)
    return 1.4826 * np.median(np.abs(res - np.median(res))), len(res)


def main():
    c = pd.read_csv(CAT, low_memory=False)
    g = c[c["in_galactic_6d_sample"]].reset_index(drop=True)
    err = mc_errors(g)
    s = g[g["z"].abs() < ZMAX].reset_index(drop=True)
    s = s.merge(err[["source_id"] + [f"e_{q}" for q in COMP]], on="source_id", how="left", validate="one_to_one")
    print(f"{CAT.name}: |z| < {ZMAX:g}: {len(s):,} Miras")
    lev, _ = ring_levels(s)
    cn, km, X, Y = kernel_maps(s, lev["V_vphi"])
    R = np.hypot(X, Y)
    ok = np.isfinite(km["V_vR"])
    print(f"adaptive kernel (K {K}, r {R_MIN}-{R_MAX} kpc, >= {N_MIN} stars): {int(ok.sum())} nodes with values")
    for lo, hi in [(0, 2), (2, 4), (4, 6), (6, 8), (8, 10), (10, 12)]:
        m = ok & (R >= lo) & (R < hi)
        if m.sum():
            print(f"  R {lo}-{hi}: kernel radius median {np.median(km['r'][m]):.2f} kpc (at R_MIN {100 * np.mean(km['r'][m] <= R_MIN + 1e-9):.0f}%, "
                  f"at R_MAX {100 * np.mean(km['r'][m] >= R_MAX - 1e-9):.0f}%); stars per node median {np.median(km['N'][m]):.0f}")
    # old 0.5 kpc pixel maps for comparison
    k0 = int(np.ceil(12 / 0.5))
    e0 = (np.arange(-k0, k0 + 2) - 0.5) * 0.5
    pf, ix, iy, okp = pixel_fits(s, e0)
    c0 = 0.5 * (e0[1:] + e0[:-1])
    X0, Y0 = np.meshgrid(c0, c0, indexing="ij")
    q2.Z_CUT = ZMAX
    st = q2.m2(s, 1, 4)
    print(f"\npattern, V_R m = 2 at R 1-4 kpc: per-star fit {st['amp']:.1f} +- {st['amp_err']:.1f} km/s at {st['node']:+.1f} deg; "
          f"old pixel map {m024_fit(X0, Y0, pf['V_vR'], 1, 4)[0]:.1f} at {m024_fit(X0, Y0, pf['V_vR'], 1, 4)[1]:+.1f} deg; "
          f"adaptive-kernel map {m024_fit(X, Y, km['V_vR'], 1, 4)[0]:.1f} at {m024_fit(X, Y, km['V_vR'], 1, 4)[1]:+.1f} deg")
    for lo, hi in [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6)]:
        a0, b0 = m024_fit(X0, Y0, pf["V_vR"], lo, hi)[:2], m024_fit(X, Y, km["V_vR"], lo, hi)[:2]
        print(f"  ring R {lo}-{hi}: old {a0[0]:5.1f} at {a0[1]:+4.0f}; new {b0[0]:5.1f} at {b0[1]:+4.0f}")
    old_vphi = pf["V_vphi"] - pixel_mean_of(s, lev["V_vphi"], ix, iy, okp, len(e0) - 1)
    new_vphi = km["V_vphi"] - km["lev"]
    print("noise, robust sd of the residual from a per-1-kpc-ring m = 0, 2, 4 model at R 6-10 kpc (old pixels | adaptive kernel):")
    for lab, mo, mn in [("V_R", pf["V_vR"], km["V_vR"]), ("V_phi m>0", old_vphi, new_vphi), ("V_z", pf["V_vz"], km["V_vz"]),
                        ("sigma*_R", pf["S_vR"], km["S_vR"]), ("sigma*_phi", pf["S_vphi"], km["S_vphi"])]:
        so, no = ring_residual_sd(X0, Y0, mo, 6, 10)
        sn, nn = ring_residual_sd(X, Y, mn, 6, 10)
        print(f"  {lab:11s}: {so:5.1f} [{no} pixels] | {sn:5.1f} [{nn} nodes] km/s")
    for q in ["vR", "vphi"]:
        fo, fn = np.isfinite(pf[f"S_{q}"]), np.isfinite(km[f"S_{q}"])
        print(f"  sigma*_{q[1:]} below 20 km/s: old {100 * np.mean(pf[f'S_{q}'][fo] < 20):.1f}% of pixels | new {100 * np.mean(km[f'S_{q}'][fn] < 20):.1f}% of nodes")

    set_style()
    fig, axs = plt.subplots(2, 3, figsize=(20.5, 13.0))
    h, _, _ = np.histogram2d(s["x"], s["y"], bins=[e0, e0])
    ax = axs[0, 0]
    im = ax.pcolormesh(e0, e0, np.ma.masked_equal(h.T, 0), cmap=CMAP_SEQ, norm=LogNorm(vmin=1, vmax=h.max()), rasterized=True)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label="stars per 0.5 × 0.5 kpc")
    ax.contour(cn, cn, np.isfinite(km["V_vR"]).T.astype(float), levels=[0.5], colors=INK_2, linewidths=1.0, linestyles=":")
    ax.contour(cn, cn, (km["r"] >= R_MAX - 1e-9).T.astype(float), levels=[0.5], colors="k", linewidths=1.0, linestyles="--")
    decorate(ax, 12)
    ax.set_title(f"(a) Miras with a reliable mira_lc velocity and full 6D, |z| < {ZMAX:g} kpc: {len(s):,}\n"
                 f"dotted: mapped area; dashed: kernel radius at its {R_MAX:g} kpc cap", loc="left")
    edges = np.concatenate([cn - STEP / 2, [cn[-1] + STEP / 2]])
    panels = [(axs[0, 1], km["V_vR"], (-60, 60), r"$V_R$ (km/s)", r"(b) $V_R$", CMAP),
              (axs[0, 2], new_vphi, (-50, 50), r"$V_\phi - V_{\phi,m=0}(R)$ (km/s)", r"(c) $V_\phi - V_{\phi,m=0}(R)$ (m > 0 part)", CMAP),
              (axs[1, 0], km["S_vR"], (20, 160), r"$\sigma^\star_R$ (km/s)", r"(d) $\sigma^\star_R$", CMAP_SIGMA),
              (axs[1, 1], km["S_vphi"], (20, 160), r"$\sigma^\star_\phi$ (km/s)", r"(e) $\sigma^\star_\phi$", CMAP_SIGMA),
              (axs[1, 2], km["V_vz"], (-30, 30), r"$V_z$ (km/s)", r"(f) $V_z$", CMAP)]
    for ax, mp, (lo, hi), lab, title, cmap in panels:
        ax.set_facecolor(NO_DATA_CW)
        im = ax.pcolormesh(edges, edges, mp.T, cmap=cmap, vmin=lo, vmax=hi, rasterized=True)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label=lab, extend="both" if cmap is CMAP_SIGMA else "neither")
        decorate(ax, 12)
        ax.set_title(f"{title}, deconvolved, adaptive kernel", loc="left")
    fig.text(0.01, 0.003, f"{CAT.name} (in_galactic_6d_sample). V and σ*: maximum likelihood with each star's measurement error deconvolved (Zhang et al. 2024 eq. 3). "
             f"Nodes every {STEP:g} kpc; each uses its {K} nearest stars, radius kept within {R_MIN:g}–{R_MAX:g} kpc (≥ {N_MIN} stars), so neighbouring\n"
             f"nodes overlap. m = 0 level of (c): per 0.5 kpc ring, the equal-weight mean over 24 azimuthal sectors. Dark grey: no value. Dashed: bar major axis "
             f"at {BAR_DEG:g}°. Sun: star; Galactic centre: plus.", fontsize=8, color=INK_2)
    fig.tight_layout(rect=(0, 0.025, 1, 1))
    savefig(fig, "gaia_dr4_lpv/dr4_mira_face_on_kinematic_maps_deconvolved_zhang2024_adaptive_kernel_sigma_orange_coolwarm_lmc_wesenheit0686_relation_zmax3")


if __name__ == "__main__":
    main()
