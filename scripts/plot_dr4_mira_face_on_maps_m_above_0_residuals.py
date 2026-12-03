"""Face-on Mira kinematic maps with the m > 0 part of v_phi, sigma_R and sigma_phi (user, 2026-12-03): a copy of
figures/gaia_dr4_lpv/dr4_mira_mira_lc_vlos_face_on_kinematic_maps_lmc_wesenheit0686_relation.png in which panels (d) and (e)
show sigma_R and sigma_phi minus their ring m = 0 term, the way panel (c) shows v_phi, and every diverging panel uses
matplotlib's coolwarm colour map.

Data: the adopted final catalogue (data/gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation.csv; LMC W = Ks - 0.686 (J - Ks)
relation), in_galactic_6d_sample, |z| < 1 kpc (the same 40,075 stars as the original figure).
m = 0 level, the same for (c), (d), (e): each 0.5 kpc ring is split into 24 azimuthal sectors (15 deg; >= 15 stars each,
    >= 8 sectors per ring); the m = 0 level is the UNWEIGHTED mean over the sectors of the sector median (c) or the sector robust
    sigma (d, e), i.e. the azimuthal average with equal weight per azimuth. With all 24 sectors this equals the m = 0 term of any
    equal-weight Fourier fit (checked: test_mira_sigma_phi_m0_estimator.py); where the ring is only partly covered (R > ~6 kpc)
    it is the mean over the covered sectors.
    Revised the same night: the first version weighted the sectors by n / sigma^2 (d, e) or fitted the stars individually (c,
    vphi_m0), which pulls the level towards the dense near side; with the far side hotter (an m = 1) the level came out low by
    up to 8-11 km/s (sigma_phi) and 8 km/s (v_phi at R 2.25), and the residual maps were red almost everywhere.
(c) per star, v_phi minus the ring's level; pixel value = median.
(d), (e) pixel value = robust sigma of the pixel minus the mean level of its stars' rings.
    Finite-sample correction: 1.4826 MAD is biased low for few stars (Gaussian Monte Carlo, printed at run time), and the map
    keeps pixels with >= 5 stars. Uncorrected, sparse pixels would show a negative residual that tracks star counts, not m > 0
    structure, so pixel and sector sigmas are both multiplied by the Monte Carlo factor c(n) = sigma / E[1.4826 MAD_n].
    Printed per ring: the level, and |m = 1|, |m = 2| with the angles of their maxima from an unweighted m = 0-4 fit to the
    sectors (rings with all 24 sectors; bar major axis at phi = -27 deg, far side phi = 0).
Colours: coolwarm for (b)-(f); empty pixels muted grey #8a8984 (coolwarm's centre #dddcdc has L* 88.0, the usual grey #c9c8c3
80.6, too close); (a) keeps the blue log-density scale.
Figure: figures/gaia_dr4_lpv/dr4_mira_face_on_kinematic_maps_m_above_0_residuals_vphi_sigmaR_sigmaphi_coolwarm_lmc_wesenheit0686_relation.png
Run: python scripts/plot_dr4_mira_face_on_maps_m_above_0_residuals.py
"""
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

from common import CMAP_SEQ, INK_2, INK_MUTED, DATA_DIR, set_style, savefig
from dr4_mira_6d_and_kinematic_maps_mira_lc_vlos import face_map, decorate, robust_sd, BAR_DEG

CAT = DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation.csv"
PIX, NMIN, ZMAX, DR, NSEC, NSEC_MIN = 0.5, 5, 1.0, 0.5, 24, 15
CMAP = mpl.colormaps["coolwarm"].copy()
CMAP.set_bad((0, 0, 0, 0))
NO_DATA_CW = INK_MUTED


def mad_correction(nmax=400, ndraw=6000, seed=3):
    """c(n) = 1 / E[1.4826 MAD_n] for unit Gaussians, n = 1..nmax (c = 1 beyond)."""
    rng = np.random.default_rng(seed)
    c = np.ones(nmax + 1)
    for n in range(2, nmax + 1):
        x = rng.normal(size=(ndraw, n))
        c[n] = 1.0 / np.mean(1.4826 * np.median(np.abs(x - np.median(x, axis=1, keepdims=True)), axis=1))
    return c


def ring_m0(df, q, cfac, stat, rmax=12.0):
    """Per ring: the m = 0 level (unweighted mean over sectors of the sector median or corrected robust sigma), and |m=1|, |m=2|
    with the angles of their maxima from an unweighted m = 0-4 fit (24 sectors only); per-star level of its ring."""
    R, phi, v = df["R"].to_numpy(), df["phi"].to_numpy(), df[q].to_numpy()
    edges = np.arange(0, rmax + 1e-9, DR)
    sec = np.linspace(-np.pi, np.pi, NSEC + 1)
    a0s = np.full(len(df), np.nan)
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (R >= lo) & (R < hi) & np.isfinite(v)
        ph, vv = [], []
        for s0, s1 in zip(sec[:-1], sec[1:]):
            k = m & (phi >= s0) & (phi < s1)
            n = int(k.sum())
            if n >= NSEC_MIN:
                ph.append(0.5 * (s0 + s1))
                vv.append(np.median(v[k]) if stat == "median" else robust_sd(v[k]) * cfac[min(n, len(cfac) - 1)])
        if len(ph) < 8:
            continue
        ph, vv = np.array(ph), np.array(vv)
        a0 = vv.mean()
        a0s[m] = a0
        a1 = p1 = a2 = p2 = np.nan
        if len(ph) == NSEC:
            X = np.column_stack([np.ones(len(ph))] + [f(mm * ph) for mm in (1, 2, 3, 4) for f in (np.cos, np.sin)])
            c = np.linalg.lstsq(X, vv, rcond=None)[0]
            a1, p1 = np.hypot(c[1], c[2]), np.degrees(np.arctan2(c[2], c[1]))
            a2, p2 = np.hypot(c[3], c[4]), np.degrees(0.5 * np.arctan2(c[4], c[3]))
        rows.append((0.5 * (lo + hi), a0, a1, p1, a2, p2, len(ph), int(m.sum())))
    return a0s, np.array(rows)


def sigma_residual_map(df, q, a0, e, cfac):
    ix, iy = np.digitize(df["x"], e) - 1, np.digitize(df["y"], e) - 1
    nb = len(e) - 1
    ok = (ix >= 0) & (ix < nb) & (iy >= 0) & (iy < nb) & np.isfinite(df[q].to_numpy()) & np.isfinite(a0)
    g = pd.DataFrame({"ix": ix[ok], "iy": iy[ok], "v": df[q].to_numpy()[ok], "a0": a0[ok]}).groupby(["ix", "iy"])
    n, sig, ref = g.size(), g["v"].agg(robust_sd), g["a0"].mean()
    res, raw_res, nmap = (np.full((nb, nb), np.nan) for _ in range(3))
    for (i, j), nn in n.items():
        if nn >= NMIN:
            res[i, j] = sig[(i, j)] * cfac[min(nn, len(cfac) - 1)] - ref[(i, j)]
            raw_res[i, j] = sig[(i, j)] - ref[(i, j)]
            nmap[i, j] = nn
    return res, raw_res, nmap


def main():
    c = pd.read_csv(CAT, low_memory=False)
    sz = c[c["in_galactic_6d_sample"] & (c["z"].abs() < ZMAX)].copy()
    print(f"{CAT.name}: in_galactic_6d_sample & |z| < {ZMAX:g}: {len(sz):,} stars")
    cfac = mad_correction()
    print("finite-sample factor c(n) = sigma / E[1.4826 MAD_n] (Gaussian): " +
          ", ".join(f"n {n}: {cfac[n]:.3f}" for n in [5, 7, 10, 15, 20, 30, 50, 100, 200]))
    k = int(np.ceil(12 / PIX))
    e = (np.arange(-k, k + 2) - 0.5) * PIX
    res = {}
    for q, lab, stat in [("vphi", "v_phi", "median"), ("vR", "sigma_R", "sigma"), ("vphi", "sigma_phi", "sigma")]:
        a0, rows = ring_m0(sz, q, cfac, stat)
        if stat == "median":
            sz["dvphi"] = sz["vphi"] - a0
            rmap, nmap = face_map(sz, "dvphi", e, "median", nmin=NMIN), None
        else:
            rmap, raw, nmap = sigma_residual_map(sz, q, a0, e, cfac)
            res[q] = rmap
        print(f"\n{lab}: ring m = 0 level (equal weight per sector); |m=1| at angle, |m=2| at angle (bar axis -27, far side 0) [sectors, N]:")
        for r in rows:
            if r[0] < 6.5:
                print(f"  R {r[0]:5.2f}: level {r[1]:6.1f}  |m=1| {r[2]:5.1f} at {r[3]:+5.0f}  |m=2| {r[4]:5.1f} at {r[5]:+4.0f}  [{int(r[6])}, {int(r[7])}]")
        f = np.isfinite(rmap)
        print(f"  map: {int(f.sum())} pixels; residual percentiles 2/16/50/84/98: {np.percentile(rmap[f], [2, 16, 50, 84, 98]).round(1)}")
        if nmap is not None:
            sparse, dense = f & (nmap < 10), f & (nmap >= 30)
            print(f"  median residual, pixels with 5-9 stars: corrected {np.median(rmap[sparse]):+.1f} (uncorrected {np.median(raw[sparse]):+.1f}) "
                  f"[{int(sparse.sum())}]; >= 30 stars: corrected {np.median(rmap[dense]):+.1f} (uncorrected {np.median(raw[dense]):+.1f}) [{int(dense.sum())}]")
        cx = 0.5 * (e[1:] + e[:-1])
        X, Y = np.meshgrid(cx, cx, indexing="ij")
        RR = np.hypot(X, Y)
        dpar = np.abs(((np.degrees(np.arctan2(Y, X)) + 27 + 90) % 180) - 90)
        for lo, hi in [(1, 3), (3, 5)]:
            r_ = f & (RR >= lo) & (RR < hi)
            print(f"  R {lo}-{hi} median residual: near {np.median(rmap[r_ & (X < 0)]):+.1f}, far {np.median(rmap[r_ & (X > 0)]):+.1f}; "
                  f"<= 30 deg from the bar axis {np.median(rmap[r_ & (dpar < 30)]):+.1f}, 60-90 deg {np.median(rmap[r_ & (dpar > 60)]):+.1f}")
    f = np.isfinite(face_map(sz, "dvphi", e, "median", nmin=NMIN))
    print(f"\nv_phi residual map: {int(f.sum())} pixels")

    set_style()
    fig, axs = plt.subplots(2, 3, figsize=(20.5, 13.0))
    h, _, _ = np.histogram2d(sz["x"], sz["y"], bins=[e, e])
    ax = axs[0, 0]
    im = ax.pcolormesh(e, e, np.ma.masked_equal(h.T, 0), cmap=CMAP_SEQ, norm=LogNorm(vmin=1, vmax=h.max()), rasterized=True)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label=f"stars per {PIX:g} × {PIX:g} kpc")
    cx = 0.5 * (e[1:] + e[:-1])
    ax.contour(cx, cx, (h.T >= NMIN).astype(float), levels=[0.5], colors=INK_2, linewidths=1.0, linestyles=":")
    decorate(ax, 12)
    ax.set_title(f"(a) Miras with a reliable mira_lc velocity and full 6D, |z| < {ZMAX:g} kpc: {len(sz):,}\n"
                 f"dotted outline: pixels with ≥ {NMIN} stars, used in (b)–(f) ({int(np.sum(h >= NMIN))} pixels, "
                 f"{100 * h[h >= NMIN].sum() / h.sum():.1f}% of the stars)", loc="left")
    maps = [(axs[0, 1], face_map(sz, "vR", e, "median", nmin=NMIN), (-60, 60), r"median $v_R$ (km/s)", r"(b) median $v_R$"),
            (axs[0, 2], face_map(sz, "dvphi", e, "median", nmin=NMIN), (-50, 50),
             r"median $v_\phi - \langle v_\phi\rangle_{m=0}(R)$ (km/s)", r"(c) $v_\phi - \langle v_\phi\rangle_{m=0}(R)$ (m > 0 part)"),
            (axs[1, 0], res["vR"], (-30, 30), r"$\sigma_R - \sigma_{R,m=0}(R)$ (km/s)", r"(d) $\sigma_R - \sigma_{R,m=0}(R)$ (m > 0 part)"),
            (axs[1, 1], res["vphi"], (-30, 30), r"$\sigma_\phi - \sigma_{\phi,m=0}(R)$ (km/s)",
             r"(e) $\sigma_\phi - \sigma_{\phi,m=0}(R)$ (m > 0 part)"),
            (axs[1, 2], face_map(sz, "vz", e, "median", nmin=NMIN), (-30, 30), r"median $v_z$ (km/s)", r"(f) median $v_z$")]
    for ax, mp, (lo, hi), lab, title in maps:
        ax.set_facecolor(NO_DATA_CW)
        im = ax.pcolormesh(e, e, mp.T, cmap=CMAP, vmin=lo, vmax=hi, rasterized=True)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label=lab)
        decorate(ax, 12)
        ax.set_title(f"{title}, {PIX:g} kpc pixels with ≥ {NMIN} stars", loc="left")
    fig.text(0.01, 0.003, f"{CAT.name} (in_galactic_6d_sample; distances from the LMC W = Ks − 0.686 (J − Ks) relation). Frame: R0 8.122 kpc, "
             f"v_sun (12.9, 245.6, 7.78) km/s. Dashed: bar major axis at {BAR_DEG:g}° (near end at y > 0). Sun: star; Galactic centre: plus. "
             f"Dark grey: pixels with < {NMIN} stars.\nm = 0 level of (c)–(e): per 0.5 kpc ring, the equal-weight mean over {NSEC} azimuthal sectors of the sector "
             f"median v_phi (c) or robust σ (d, e). (c): per star, v_phi minus its ring's level. (d), (e): pixel robust σ (1.4826 × MAD, corrected for "
             f"the pixel's star count) minus the level.", fontsize=8, color=INK_2)
    fig.tight_layout(rect=(0, 0.025, 1, 1))
    savefig(fig, "gaia_dr4_lpv/dr4_mira_face_on_kinematic_maps_m_above_0_residuals_vphi_sigmaR_sigmaphi_coolwarm_lmc_wesenheit0686_relation")


if __name__ == "__main__":
    main()
