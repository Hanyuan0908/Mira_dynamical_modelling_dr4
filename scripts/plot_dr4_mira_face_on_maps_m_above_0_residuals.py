"""Face-on Mira kinematic maps with the m > 0 part of v_phi, sigma_R and sigma_phi (user, 2026-12-03): a copy of
figures/gaia_dr4_lpv/dr4_mira_mira_lc_vlos_face_on_kinematic_maps_lmc_wesenheit0686_relation.png in which panels (d) and (e)
show sigma_R and sigma_phi minus their ring m = 0 term, the way panel (c) shows v_phi, and every diverging panel uses
matplotlib's coolwarm colour map.

Data: the adopted final catalogue (data/gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation.csv; LMC W = Ks - 0.686 (J - Ks)
relation), in_galactic_6d_sample, |z| < 1 kpc (the same 40,075 stars as the original figure).
(c) per star, v_phi minus the m = 0 term of an m = 0, 2, 4 least-squares fit to v_phi(phi) in its 0.5 kpc ring
    (dr4_mira_6d_and_kinematic_maps_mira_lc_vlos.vphi_m0, unchanged); pixel value = median.
(d), (e) a dispersion is not a per-star quantity, so in each 0.5 kpc ring the stars are split into 24 azimuthal sectors (15 deg);
    the robust sigma (1.4826 MAD) of each sector with >= 15 stars is fitted with sigma(phi) = a0 + a2 cos 2phi + b2 sin 2phi +
    a4 cos 4phi + b4 sin 4phi (weights n / sigma^2; >= 8 sectors needed), and a0 = sigma_{m=0}(R). Pixel value = robust sigma of
    the pixel minus the mean a0 of its stars' rings.
    Finite-sample correction: 1.4826 MAD is biased low for few stars (Gaussian Monte Carlo, printed at run time), and the map
    keeps pixels with >= 5 stars. Uncorrected, sparse pixels would show a negative residual that tracks star counts, not m > 0
    structure, so pixel and sector sigmas are both multiplied by the Monte Carlo factor c(n) = sigma / E[1.4826 MAD_n].
    The m = 2 amplitude and the angle of its maximum per ring are printed (bar major axis at phi = -27 deg).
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
from dr4_mira_6d_and_kinematic_maps_mira_lc_vlos import vphi_m0, face_map, decorate, robust_sd, BAR_DEG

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


def sigma_m0(df, q, cfac, rmax=12.0):
    """Per ring: a0 (m = 0 term), |m=2| and the angle of the m = 2 maximum of the sector robust sigma; per-star a0."""
    R, phi, v = df["R"].to_numpy(), df["phi"].to_numpy(), df[q].to_numpy()
    edges = np.arange(0, rmax + 1e-9, DR)
    sec = np.linspace(-np.pi, np.pi, NSEC + 1)
    a0s = np.full(len(df), np.nan)
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (R >= lo) & (R < hi) & np.isfinite(v)
        ph, vv = [], []
        ns = []
        for s0, s1 in zip(sec[:-1], sec[1:]):
            k = m & (phi >= s0) & (phi < s1)
            if k.sum() >= NSEC_MIN:
                n = int(k.sum())
                ph.append(0.5 * (s0 + s1))
                vv.append(robust_sd(v[k]) * cfac[min(n, len(cfac) - 1)])
                ns.append(n)
        if len(ph) < 8:
            continue
        ph, vv, ns = np.array(ph), np.array(vv), np.array(ns)
        X = np.column_stack([np.ones(len(ph)), np.cos(2 * ph), np.sin(2 * ph), np.cos(4 * ph), np.sin(4 * ph)])
        w = np.sqrt(ns) / vv
        c = np.linalg.lstsq(X * w[:, None], vv * w, rcond=None)[0]
        a0s[m] = c[0]
        ang = np.degrees(0.5 * np.arctan2(c[2], c[1]))           # phi of the m = 2 maximum, in (-90, 90]
        allsig = robust_sd(v[m]) * cfac[min(int(m.sum()), len(cfac) - 1)]
        rows.append((0.5 * (lo + hi), c[0], allsig, np.hypot(c[1], c[2]), ang, len(ph), int(m.sum())))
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
    a0v, rows_v = vphi_m0(sz)
    sz["dvphi"] = sz["vphi"] - a0v
    k = int(np.ceil(12 / PIX))
    e = (np.arange(-k, k + 2) - 0.5) * PIX
    res = {}
    for q, lab in [("vR", "sigma_R"), ("vphi", "sigma_phi")]:
        a0, rows = sigma_m0(sz, q, cfac)
        rmap, raw, nmap = sigma_residual_map(sz, q, a0, e, cfac)
        res[q] = (rmap, rows)
        print(f"\n{lab}: ring m = 0 term a0 vs the ring's plain robust sigma, |m=2| and angle of its maximum (bar axis -27 deg) [sectors, N]:")
        for r in rows:
            if r[0] < 8.5:
                print(f"  R {r[0]:5.2f}: a0 {r[1]:6.1f}  ring sigma {r[2]:6.1f}  |m=2| {r[3]:5.1f}  max at {r[4]:+6.1f} deg  [{int(r[5])}, {int(r[6])}]")
        f = np.isfinite(rmap)
        sparse, dense = f & (nmap < 10), f & (nmap >= 30)
        print(f"  map: {int(f.sum())} pixels; residual percentiles 2/16/50/84/98: {np.percentile(rmap[f], [2, 16, 50, 84, 98]).round(1)}")
        print(f"  median residual, pixels with 5-9 stars: corrected {np.median(rmap[sparse]):+.1f} (uncorrected {np.median(raw[sparse]):+.1f}) "
              f"[{int(sparse.sum())} pixels]; >= 30 stars: corrected {np.median(rmap[dense]):+.1f} (uncorrected {np.median(raw[dense]):+.1f}) [{int(dense.sum())}]")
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
            (axs[1, 0], res["vR"][0], (-30, 30), r"$\sigma_R - \sigma_{R,m=0}(R)$ (km/s)", r"(d) $\sigma_R - \sigma_{R,m=0}(R)$ (m > 0 part)"),
            (axs[1, 1], res["vphi"][0], (-30, 30), r"$\sigma_\phi - \sigma_{\phi,m=0}(R)$ (km/s)",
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
             f"Dark grey: pixels with < {NMIN} stars.\n(c): per star, v_phi minus the m = 0 term of an m = 0, 2, 4 Fourier fit to v_phi(phi) "
             f"in its 0.5 kpc ring. (d), (e): robust σ (1.4826 × MAD, corrected for the pixel's star count) minus the m = 0 term of an "
             f"m = 0, 2, 4 Fourier fit to the robust σ of {NSEC} azimuthal sectors in each 0.5 kpc ring.", fontsize=8, color=INK_2)
    fig.tight_layout(rect=(0, 0.025, 1, 1))
    savefig(fig, "gaia_dr4_lpv/dr4_mira_face_on_kinematic_maps_m_above_0_residuals_vphi_sigmaR_sigmaphi_coolwarm_lmc_wesenheit0686_relation")


if __name__ == "__main__":
    main()
