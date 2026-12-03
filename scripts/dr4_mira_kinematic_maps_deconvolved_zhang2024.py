"""Mira kinematic maps computed as in Zhang et al. (2024, MNRAS 533, 3395, Sect. 3.1): the per-pixel mean velocity V_i and
intrinsic dispersion sigma*_i with the measurement error of each star deconvolved, and the <|v_R / v_tot|> map (their eq. 4).
User, 2026-12-03.

Data: the adopted catalogue (data/gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation.csv), in_galactic_6d_sample,
|z| < --zmax (default 3 kpc: 48,747 stars; the first run used |z| < 1, 40,075 stars, and its figures carry no _zmax suffix).

Per-star velocity errors (Zhang+24: "uncertainties are propagated using the Monte Carlo method"): K = 100 draws of the distance
modulus (dm +- dm_err, the LMC W(0.686) scatter + 2MASS), pmra, pmdec (+- their errors; DR4 gives no pmra-pmdec correlation in
this file, so independent) and v0 (+- e_v0) for every star of in_galactic_6d_sample, each turned into Galactocentric (v_R, v_phi, v_z) with observe.to_galactocentric;
sigma_{i,j} = the standard deviation over the draws. The star's own values stay the catalogue's (nominal) ones. Cached in
data/gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation_velocity_errors_mc.csv.

Deconvolution, eq. 3 of Zhang+24: in each pixel, ln L(V_i, sigma*_i) = -1/2 sum_j [ln(sigma*_i^2 + sigma_{i,j}^2) +
(v_{i,j} - V_i)^2 / (sigma*_i^2 + sigma_{i,j}^2)], minimised with scipy's Nelder-Mead, for i = R, phi, z. The same fit gives the
sectors' values for the m = 0 levels. Printed for reference: a REML variant (V marginalised) that removes the small-N bias of the
ML dispersion; the figure uses eq. 3 as published.

Figure 1 (separate, as asked): <|v_R / v_tot|> = (1/N) sum_j |v_R,j| / v_tot,j with v_tot = sqrt(v_R^2 + v_phi^2 + v_z^2),
0.4 kpc pixels as in Zhang+24, >= 5 stars; with its m = 2 amplitude and the angle of the maximum per 0.5 kpc ring (equal-weight
mean over 24 azimuthal sectors, unweighted m = 0-4 fit; 100 bootstraps).
  figures/gaia_dr4_lpv/dr4_mira_mean_abs_vR_over_vtot_map_zhang2024_lmc_wesenheit0686_relation.png
Figure 2: face-on maps with every kinematic quantity from the eq. 3 fit: (a) density (blue log scale), (b) V_R, (c) V_phi minus its
ring level (equal-weight mean over 24 sectors), (f) V_z in coolwarm; (d), (e):
  --sigma raw (default; user, 2026-12-03: "show the sigma_R and sigma_phi themselves, with a colour bar different from the density
    plot"): sigma*_R and sigma*_phi on the orange single-hue scale common.CMAP_SIGMA, 20-160 km/s
    -> figures/gaia_dr4_lpv/dr4_mira_face_on_kinematic_maps_deconvolved_zhang2024_sigma_orange_coolwarm_lmc_wesenheit0686_relation.png
  --sigma residual: their m > 0 parts (ring level removed), coolwarm
    -> figures/gaia_dr4_lpv/dr4_mira_face_on_kinematic_maps_deconvolved_zhang2024_m_above_0_residuals_coolwarm_lmc_wesenheit0686_relation.png
Run: python scripts/dr4_mira_kinematic_maps_deconvolved_zhang2024.py [--sigma raw | residual]
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from scipy.optimize import minimize, minimize_scalar
from astropy.coordinates import SkyCoord
import astropy.units as u

import argparse

from common import CMAP_SEQ, CMAP_SIGMA, ACCENT, INK_2, BLUE_RAMP, DATA_DIR, set_style, savefig
from observe import to_galactocentric
from dr4_mira_6d_and_kinematic_maps_mira_lc_vlos import face_map, decorate, robust_sd, BAR_DEG, CMAP_SIG, NO_DATA
from plot_dr4_mira_face_on_maps_m_above_0_residuals import CAT, DR, NSEC, NSEC_MIN, CMAP, NO_DATA_CW

ERR_FILE = DATA_DIR / (CAT.stem + "_velocity_errors_mc.csv")
K_DRAW, NMIN, PIX, PIX_RATIO = 100, 5, 0.5, 0.4
COMP = ["vR", "vphi", "vz"]


def galcen_velocities(l, b, d, pml, pmb, vlos):
    x, y, z, vx, vy, vz = to_galactocentric(l, b, d, pml, pmb, vlos)
    R = np.hypot(x, y)
    return (x * vx + y * vy) / R, -(x * vy - y * vx) / R, vz


def mc_errors(s):
    if ERR_FILE.exists():
        e = pd.read_csv(ERR_FILE)
        if len(e) == len(s) and np.array_equal(e["source_id"].to_numpy(), s["source_id"].to_numpy()):
            print(f"per-star errors read from {ERR_FILE.name}")
            return e
    rng = np.random.default_rng(7)
    ra, dec = s["ra"].to_numpy() * u.deg, s["dec"].to_numpy() * u.deg
    one, zero = np.ones(len(s)) * u.mas / u.yr, np.zeros(len(s)) * u.mas / u.yr
    c1 = SkyCoord(ra=ra, dec=dec, pm_ra_cosdec=one, pm_dec=zero).galactic
    c2 = SkyCoord(ra=ra, dec=dec, pm_ra_cosdec=zero, pm_dec=one).galactic
    a11, a21 = c1.pm_l_cosb.to_value(u.mas / u.yr), c1.pm_b.to_value(u.mas / u.yr)
    a12, a22 = c2.pm_l_cosb.to_value(u.mas / u.yr), c2.pm_b.to_value(u.mas / u.yr)
    pmra, pmdec = s["pmra"].to_numpy(), s["pmdec"].to_numpy()
    print(f"pm rotation check: max |pml - catalogue| {np.max(np.abs(a11 * pmra + a12 * pmdec - s['pml'])):.1e}, "
          f"max |pmb - catalogue| {np.max(np.abs(a21 * pmra + a22 * pmdec - s['pmb'])):.1e} mas/yr")
    l, b = s["l"].to_numpy(), s["b"].to_numpy()
    nom = galcen_velocities(l, b, s["d_kpc"].to_numpy(), s["pml"].to_numpy(), s["pmb"].to_numpy(), s["v0"].to_numpy())
    print("nominal check: max |v - catalogue| " + ", ".join(f"{q} {np.max(np.abs(v - s[q])):.1e}" for q, v in zip(COMP, nom)) + " km/s")
    s1, s2 = [np.zeros(len(s)) for _ in COMP], [np.zeros(len(s)) for _ in COMP]
    for _ in range(K_DRAW):
        dm = s["dm"].to_numpy() + s["dm_err"].to_numpy() * rng.standard_normal(len(s))
        pa = pmra + s["pmra_error"].to_numpy() * rng.standard_normal(len(s))
        pd_ = pmdec + s["pmdec_error"].to_numpy() * rng.standard_normal(len(s))
        vl = s["v0"].to_numpy() + s["e_v0"].to_numpy() * rng.standard_normal(len(s))
        vv = galcen_velocities(l, b, 10 ** (dm / 5 - 2), a11 * pa + a12 * pd_, a21 * pa + a22 * pd_, vl)
        for k, v in enumerate(vv):
            s1[k] += v
            s2[k] += v * v
    e = pd.DataFrame({"source_id": s["source_id"].to_numpy()})
    for k, q in enumerate(COMP):
        m = s1[k] / K_DRAW
        e[f"e_{q}"] = np.sqrt(np.maximum(s2[k] / K_DRAW - m * m, 0))
        e[f"mcmean_minus_nominal_{q}"] = m - s[q].to_numpy()
    e.to_csv(ERR_FILE, index=False)
    print(f"wrote {ERR_FILE} ({K_DRAW} draws)")
    return e


def ml_fit(v, e):
    """Zhang+24 eq. 3: maximum-likelihood mean and intrinsic dispersion, Nelder-Mead."""
    e2 = e * e

    def nll(p):
        s2 = p[1] * p[1] + e2
        return 0.5 * np.sum(np.log(s2) + (v - p[0]) ** 2 / s2)
    s0 = np.sqrt(max(np.var(v) - np.mean(e2), 0.01 * np.var(v)) + 1e-6)
    r = minimize(nll, [np.median(v), s0], method="Nelder-Mead", options=dict(xatol=1e-3, fatol=1e-7, maxiter=4000))
    return r.x[0], abs(r.x[1])


def reml_sigma(v, e):
    e2 = e * e

    def f(sg):
        s2 = sg * sg + e2
        w = 1 / s2
        vh = np.sum(w * v) / np.sum(w)
        return np.sum(np.log(s2)) + np.log(np.sum(w)) + np.sum(w * (v - vh) ** 2)
    return minimize_scalar(f, bounds=(0, 3 * np.std(v) + 50), method="bounded").x


def pixel_fits(s, e):
    ix, iy = np.digitize(s["x"], e) - 1, np.digitize(s["y"], e) - 1
    nb = len(e) - 1
    ok = (ix >= 0) & (ix < nb) & (iy >= 0) & (iy < nb)
    groups = pd.DataFrame({"ix": ix[ok], "iy": iy[ok], "row": np.flatnonzero(ok)}).groupby(["ix", "iy"])["row"].apply(np.array)
    out = {k: np.full((nb, nb), np.nan) for k in ["N"] + [f"V_{q}" for q in COMP] + [f"S_{q}" for q in COMP] + ["S_vphi_reml", "S_vR_reml",
                                                                                                             "rsd_vR", "rsd_vphi"]}
    for (i, j), rows in groups.items():
        n = len(rows)
        out["N"][i, j] = n
        if n < NMIN:
            continue
        for q in COMP:
            V, S = ml_fit(s[q].to_numpy()[rows], s[f"e_{q}"].to_numpy()[rows])
            out[f"V_{q}"][i, j], out[f"S_{q}"][i, j] = V, S
        for q in ["vR", "vphi"]:
            out[f"S_{q}_reml"][i, j] = reml_sigma(s[q].to_numpy()[rows], s[f"e_{q}"].to_numpy()[rows])
            out[f"rsd_{q}"][i, j] = robust_sd(s[q].to_numpy()[rows])
    return out, ix, iy, ok


def ring_levels(s, rmax=12.0):
    """Per 0.5 kpc ring: eq. 3 fit in each of 24 sectors (>= 15 stars; >= 8 sectors); level = unweighted mean over sectors of
    V_phi, sigma*_R, sigma*_phi; m = 1 and m = 2 of the sector values from an unweighted m = 0-4 fit (24 sectors only)."""
    R, phi = s["R"].to_numpy(), s["phi"].to_numpy()
    sec = np.linspace(-np.pi, np.pi, NSEC + 1)
    lev = {k: np.full(len(s), np.nan) for k in ["V_vphi", "S_vR", "S_vphi"]}
    rows = []
    for lo in np.arange(0, rmax, DR):
        m = (R >= lo) & (R < lo + DR)
        ph, vals = [], []
        for s0, s1 in zip(sec[:-1], sec[1:]):
            k = np.flatnonzero(m & (phi >= s0) & (phi < s1))
            if len(k) >= NSEC_MIN:
                Vp, Sp = ml_fit(s["vphi"].to_numpy()[k], s["e_vphi"].to_numpy()[k])
                _, Sr = ml_fit(s["vR"].to_numpy()[k], s["e_vR"].to_numpy()[k])
                ph.append(0.5 * (s0 + s1))
                vals.append((Vp, Sr, Sp))
        if len(ph) < 8:
            continue
        ph, vals = np.array(ph), np.array(vals)
        row = [lo + DR / 2, len(ph), int(m.sum())]
        for c, key in enumerate(["V_vphi", "S_vR", "S_vphi"]):
            lev[key][m] = vals[:, c].mean()
            row.append(vals[:, c].mean())
            if len(ph) == NSEC:
                X = np.column_stack([np.ones(len(ph))] + [f(mm * ph) for mm in (1, 2, 3, 4) for f in (np.cos, np.sin)])
                cc = np.linalg.lstsq(X, vals[:, c], rcond=None)[0]
                row += [np.hypot(cc[1], cc[2]), np.degrees(np.arctan2(cc[2], cc[1])), np.hypot(cc[3], cc[4]), np.degrees(0.5 * np.arctan2(cc[4], cc[3]))]
            else:
                row += [np.nan] * 4
        rows.append(row)
    return lev, rows


def pixel_mean_of(s, arr, ix, iy, ok, nb):
    g = pd.DataFrame({"ix": ix[ok], "iy": iy[ok], "a": arr[ok]}).groupby(["ix", "iy"])["a"].mean()
    mp = np.full((nb, nb), np.nan)
    for (i, j), a in g.items():
        mp[i, j] = a
    return mp


def ratio_sector_phase(R, phi, q, lo, hi):
    sec = np.linspace(-np.pi, np.pi, NSEC + 1)
    ph, vals = [], []
    for s0, s1 in zip(sec[:-1], sec[1:]):
        k = (R >= lo) & (R < hi) & (phi >= s0) & (phi < s1)
        if k.sum() >= NSEC_MIN:
            ph.append(0.5 * (s0 + s1))
            vals.append(q[k].mean())
    if len(ph) < NSEC:
        return np.nan, np.nan, np.nan
    ph, vals = np.array(ph), np.array(vals)
    X = np.column_stack([np.ones(len(ph))] + [f(mm * ph) for mm in (1, 2, 3, 4) for f in (np.cos, np.sin)])
    cc = np.linalg.lstsq(X, vals, rcond=None)[0]
    return cc[0], np.hypot(cc[3], cc[4]) / cc[0], np.degrees(0.5 * np.arctan2(cc[4], cc[3]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sigma", choices=["raw", "residual"], default="raw")
    ap.add_argument("--zmax", type=float, default=3.0, help="|z| cut (kpc); default 3 (user, 2026-12-03: not only |z| < 1); outputs "
                    "get _zmax<x> unless it is 1")
    a = ap.parse_args()
    ZMAX = a.zmax
    zsuf = "" if ZMAX == 1 else f"_zmax{ZMAX:g}"
    c = pd.read_csv(CAT, low_memory=False)
    g = c[c["in_galactic_6d_sample"]].reset_index(drop=True)
    err = mc_errors(g)                      # per-star errors for the whole Galactic sample, cached once
    s = g[g["z"].abs() < ZMAX].reset_index(drop=True)
    s = s.merge(err[["source_id"] + [f"e_{q}" for q in COMP]], on="source_id", how="left", validate="one_to_one")
    assert s[[f"e_{q}" for q in COMP]].notna().all().all()
    print(f"{CAT.name}: in_galactic_6d_sample {len(g):,}; |z| < {ZMAX:g}: {len(s):,} (|z| < 1: {int((g['z'].abs() < 1).sum()):,})")
    err = err.set_index("source_id").loc[s["source_id"]].reset_index()
    X, R = s["x"].to_numpy(), s["R"].to_numpy()
    print("\nper-star velocity error (MC std), median near (x < 0) | far (x > 0):")
    for lo, hi in [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 8), (8, 12)]:
        m = (R >= lo) & (R < hi)
        print(f"  R {lo}-{hi}: " + "; ".join(f"{q} {np.median(s.loc[m & (X < 0), f'e_{q}']):5.1f} | {np.median(s.loc[m & (X > 0), f'e_{q}']):5.1f}"
                                            for q in COMP) + f"  [N {int((m & (X < 0)).sum())} | {int((m & (X > 0)).sum())}]")
    print("  MC mean minus nominal, median |.|: " + ", ".join(f"{q} {np.median(np.abs(err[f'mcmean_minus_nominal_{q}'])):.1f}" for q in COMP) + " km/s")

    # ---------------- figure 1: <|v_R / v_tot|> ----------------
    vtot = np.sqrt(s["vR"] ** 2 + s["vphi"] ** 2 + s["vz"] ** 2).to_numpy()
    s["abs_vR_over_vtot"] = np.abs(s["vR"].to_numpy()) / vtot
    k2 = int(np.ceil(8 / PIX_RATIO))
    e2 = (np.arange(-k2, k2 + 2) - 0.5) * PIX_RATIO
    rmap = face_map(s, "abs_vR_over_vtot", e2, "mean", nmin=NMIN)
    fin = rmap[np.isfinite(rmap)]
    lo_c, hi_c = np.floor(np.percentile(fin, 2) * 20) / 20, np.ceil(np.percentile(fin, 98) * 20) / 20
    print(f"\n<|v_R/v_tot|> map: {fin.size} pixels (0.4 kpc, >= {NMIN} stars); percentiles 2/50/98 {np.percentile(fin, [2, 50, 98]).round(3)}; "
          f"colour range {lo_c:.2f}-{hi_c:.2f}")
    phi = s["phi"].to_numpy()
    q = s["abs_vR_over_vtot"].to_numpy()
    rng = np.random.default_rng(11)
    rings = np.arange(0.0, 6.01, 0.5)
    ring_rows = []
    for lo in rings[:-1]:
        a0, a2, p2 = ratio_sector_phase(R, phi, q, lo, lo + 0.5)
        bs = []
        sel = np.flatnonzero((R >= lo) & (R < lo + 0.5))
        for _ in range(100):
            kk = rng.choice(sel, len(sel))
            bs.append(ratio_sector_phase(R[kk], phi[kk], q[kk], lo, lo + 0.5))
        bs = np.array(bs)
        dp = (bs[:, 2] - p2 + 90) % 180 - 90
        ring_rows.append((lo + 0.25, a0, a2, np.nanstd(bs[:, 1]), p2, np.nanstd(dp)))
    ring_rows = np.array(ring_rows)
    a0_14, a2_14, p2_14 = ratio_sector_phase(R, phi, q, 1, 4)
    bs = []
    sel = np.flatnonzero((R >= 1) & (R < 4))
    for _ in range(100):
        kk = rng.choice(sel, len(sel))
        bs.append(ratio_sector_phase(R[kk], phi[kk], q[kk], 1, 4)[2])
    p2_14_err = np.nanstd((np.array(bs) - p2_14 + 90) % 180 - 90)
    print(f"<|v_R/v_tot|> m = 2, R 1-4 kpc (24 sectors, equal weight): mean {a0_14:.3f}, A2/A0 {a2_14:.3f}, maximum at {p2_14:+.1f} +- {p2_14_err:.1f} deg "
          f"(bar axis -{BAR_DEG:g})")
    print("  per ring: " + "; ".join(f"R {r[0]:.2f}: {r[1]:.3f}, A2/A0 {r[2]:.3f} +- {r[3]:.3f}, max {r[4]:+.0f} +- {r[5]:.0f}" for r in ring_rows))
    for lo, hi in [(1, 3), (3, 5)]:
        m = (R >= lo) & (R < hi)
        print(f"  R {lo}-{hi}: mean |v_R/v_tot| near {q[m & (X < 0)].mean():.3f}, far {q[m & (X > 0)].mean():.3f}")

    set_style()
    fig, axs = plt.subplots(1, 3, figsize=(21, 6.4), gridspec_kw=dict(width_ratios=[1.25, 1, 1]))
    ax = axs[0]
    ax.set_facecolor(NO_DATA)
    im = ax.pcolormesh(e2, e2, rmap.T, cmap=CMAP_SIG, vmin=lo_c, vmax=hi_c, rasterized=True)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, extend="both", label=r"$\langle |v_R / v_{\rm tot}| \rangle$")
    decorate(ax, 8)
    ax.set_title(f"(a) " + r"$\langle |v_R / v_{\rm tot}| \rangle$" + f", {PIX_RATIO:g} kpc pixels with ≥ {NMIN} stars, |z| < {ZMAX:g} kpc ({len(s):,} Miras)",
                 loc="left")
    ax = axs[1]
    ax.errorbar(ring_rows[:, 0], ring_rows[:, 2], yerr=ring_rows[:, 3], color=ACCENT, marker="o", ms=6, capsize=2)
    ax.axhline(0, color=INK_2, lw=0.6)
    ax.set_xlabel("R (kpc; 0.5 kpc rings)")
    ax.set_ylabel(r"m = 2 amplitude / m = 0 of $\langle |v_R / v_{\rm tot}| \rangle(\phi)$")
    ax.set_title("(b) bisymmetric strength per ring", loc="left")
    ax = axs[2]
    ax.errorbar(ring_rows[:, 0], ring_rows[:, 4], yerr=ring_rows[:, 5], color=ACCENT, marker="o", ms=6, capsize=2,
                label="angle of the m = 2 maximum")
    ax.axhline(-BAR_DEG, color="k", lw=1.6, ls=(0, (6, 3)), label=f"bar major axis (−{BAR_DEG:g}°)")
    ax.axhspan(p2_14 - p2_14_err, p2_14 + p2_14_err, color=BLUE_RAMP[2], alpha=0.5, lw=0, label=f"R 1–4 kpc: {p2_14:+.1f} ± {p2_14_err:.1f}°")
    ax.set_ylim(-90, 90)
    ax.set_xlabel("R (kpc; 0.5 kpc rings)")
    ax.set_ylabel("Galactocentric azimuth of the maximum (deg)")
    ax.set_title("(c) orientation of the m = 2 maximum per ring", loc="left")
    ax.legend(fontsize=8, loc="lower right")
    fig.text(0.01, 0.003, f"{CAT.name}. Zhang et al. (2024) eq. 4: per pixel, the mean over stars of |v_R| / v_tot, v_tot = (v_R² + v_φ² + v_z²)^1/2. "
             f"(b, c): per ring, mean over {NSEC} azimuthal sectors (≥ {NSEC_MIN} stars), unweighted m = 0–4 fit; errors from 100 bootstraps. "
             f"Dashed: bar major axis at {BAR_DEG:g}°.", fontsize=8, color=INK_2)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    savefig(fig, f"gaia_dr4_lpv/dr4_mira_mean_abs_vR_over_vtot_map_zhang2024_lmc_wesenheit0686_relation{zsuf}")
    plt.close(fig)

    # ---------------- figure 2: deconvolved face-on maps, m > 0 residuals ----------------
    k = int(np.ceil(12 / PIX))
    e = (np.arange(-k, k + 2) - 0.5) * PIX
    nb = len(e) - 1
    pf, ix, iy, ok = pixel_fits(s, e)
    lev, rows = ring_levels(s)
    print("\nring levels from the eq. 3 sector fits: R: V_phi; sigma*_R (|m=1| at, |m=2| at); sigma*_phi (|m=1| at, |m=2| at)")
    for r in rows:
        if r[0] < 6.3:
            print(f"  R {r[0]:5.2f} [{r[1]}, {r[2]}]: V_phi {r[3]:6.1f}; sigma*_R {r[8]:6.1f} ({r[9]:4.1f} at {r[10]:+4.0f}, {r[11]:4.1f} at {r[12]:+4.0f}); "
                  f"sigma*_phi {r[13]:6.1f} ({r[14]:4.1f} at {r[15]:+4.0f}, {r[16]:4.1f} at {r[17]:+4.0f})")
    res = {}
    for key, pkey in [("V_vphi", "V_vphi"), ("S_vR", "S_vR"), ("S_vphi", "S_vphi")]:
        res[key] = pf[pkey] - pixel_mean_of(s, lev[key], ix, iy, ok, nb)
    cx = 0.5 * (e[1:] + e[:-1])
    XX, YY = np.meshgrid(cx, cx, indexing="ij")
    RR = np.hypot(XX, YY)
    dpar = np.abs(((np.degrees(np.arctan2(YY, XX)) + BAR_DEG + 90) % 180) - 90)
    N = pf["N"]
    print("\npixels (>= 5 stars): " + f"{int(np.isfinite(pf['V_vR']).sum())}")
    for q in ["vR", "vphi"]:
        f = np.isfinite(pf[f"S_{q}"])
        rr = pf[f"S_{q}"][f] / pf[f"S_{q}_reml"][f]
        print(f"  sigma*_{q[1:]}: ML (eq. 3) / REML, median by pixel N: " + "; ".join(
            f"N {a}-{b}: {np.nanmedian(rr[(N[f] >= a) & (N[f] <= b)]):.3f}" for a, b in [(5, 9), (10, 29), (30, 10 ** 6)]))
    for key, lab in [("V_vphi", "V_phi residual"), ("S_vR", "sigma*_R residual"), ("S_vphi", "sigma*_phi residual")]:
        mp = res[key]
        f = np.isfinite(mp)
        print(f"  {lab}: percentiles 2/16/50/84/98 {np.percentile(mp[f], [2, 16, 50, 84, 98]).round(1)}; N 5-9 median {np.median(mp[f & (N < 10)]):+.1f}, "
              f"N >= 30 {np.median(mp[f & (N >= 30)]):+.1f}")
        for lo, hi in [(1, 3), (3, 5)]:
            r_ = f & (RR >= lo) & (RR < hi)
            print(f"    R {lo}-{hi}: near {np.median(mp[r_ & (XX < 0)]):+.1f}, far {np.median(mp[r_ & (XX > 0)]):+.1f}; <= 30 deg from the bar axis "
                  f"{np.median(mp[r_ & (dpar < 30)]):+.1f}, 60-90 deg {np.median(mp[r_ & (dpar > 60)]):+.1f}")
    print("  raw dispersions, median over pixels, near | far: robust sd (not deconvolved) vs sigma* (eq. 3)")
    for q in ["vR", "vphi"]:
        for lo, hi in [(1, 3), (3, 5)]:
            r_ = np.isfinite(pf[f"S_{q}"]) & (RR >= lo) & (RR < hi)
            a_n, a_f = np.median(pf[f"rsd_{q}"][r_ & (XX < 0)]), np.median(pf[f"rsd_{q}"][r_ & (XX > 0)])
            b_n, b_f = np.median(pf[f"S_{q}"][r_ & (XX < 0)]), np.median(pf[f"S_{q}"][r_ & (XX > 0)])
            print(f"    {q} R {lo}-{hi}: robust sd {a_n:5.1f} | {a_f:5.1f} (far - near {a_f - a_n:+5.1f}); sigma* {b_n:5.1f} | {b_f:5.1f} (far - near {b_f - b_n:+5.1f})")

    fig, axs = plt.subplots(2, 3, figsize=(20.5, 13.0))
    h = N.copy()
    h[np.isnan(h)] = 0
    ax = axs[0, 0]
    im = ax.pcolormesh(e, e, np.ma.masked_equal(h.T, 0), cmap=CMAP_SEQ, norm=LogNorm(vmin=1, vmax=h.max()), rasterized=True)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label=f"stars per {PIX:g} × {PIX:g} kpc")
    ax.contour(cx, cx, (h.T >= NMIN).astype(float), levels=[0.5], colors=INK_2, linewidths=1.0, linestyles=":")
    decorate(ax, 12)
    ax.set_title(f"(a) Miras with a reliable mira_lc velocity and full 6D, |z| < {ZMAX:g} kpc: {len(s):,}\n"
                 f"dotted outline: pixels with ≥ {NMIN} stars, used in (b)–(f) ({int(np.sum(h >= NMIN))} pixels)", loc="left")
    if a.sigma == "raw":
        sig_panels = [(axs[1, 0], pf["S_vR"], (20, 160), r"$\sigma^\star_R$ (km/s)", r"(d) $\sigma^\star_R$", CMAP_SIGMA),
                      (axs[1, 1], pf["S_vphi"], (20, 160), r"$\sigma^\star_\phi$ (km/s)", r"(e) $\sigma^\star_\phi$", CMAP_SIGMA)]
    else:
        sig_panels = [(axs[1, 0], res["S_vR"], (-30, 30), r"$\sigma^\star_R - \sigma^\star_{R,m=0}(R)$ (km/s)",
                       r"(d) $\sigma^\star_R - \sigma^\star_{R,m=0}(R)$ (m > 0 part)", CMAP),
                      (axs[1, 1], res["S_vphi"], (-30, 30), r"$\sigma^\star_\phi - \sigma^\star_{\phi,m=0}(R)$ (km/s)",
                       r"(e) $\sigma^\star_\phi - \sigma^\star_{\phi,m=0}(R)$ (m > 0 part)", CMAP)]
    maps = [(axs[0, 1], pf["V_vR"], (-60, 60), r"$V_R$ (km/s)", r"(b) $V_R$", CMAP),
            (axs[0, 2], res["V_vphi"], (-50, 50), r"$V_\phi - V_{\phi,m=0}(R)$ (km/s)", r"(c) $V_\phi - V_{\phi,m=0}(R)$ (m > 0 part)", CMAP)] + \
        sig_panels + [(axs[1, 2], pf["V_vz"], (-30, 30), r"$V_z$ (km/s)", r"(f) $V_z$", CMAP)]
    if a.sigma == "raw":
        for q in ["vR", "vphi"]:
            f = np.isfinite(pf[f"S_{q}"])
            print(f"  sigma*_{q[1:]} map: percentiles 2/16/50/84/98 {np.percentile(pf[f'S_{q}'][f], [2, 16, 50, 84, 98]).round(1)}; "
                  f"below 20: {int((pf[f'S_{q}'][f] < 20).sum())} pixels, above 160: {int((pf[f'S_{q}'][f] > 160).sum())}")
    for ax, mp, (lo, hi), lab, title, cmap in maps:
        ax.set_facecolor(NO_DATA_CW)
        im = ax.pcolormesh(e, e, mp.T, cmap=cmap, vmin=lo, vmax=hi, rasterized=True)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label=lab, extend="both" if cmap is CMAP_SIGMA else "neither")
        decorate(ax, 12)
        ax.set_title(f"{title}, deconvolved, {PIX:g} kpc pixels", loc="left")
    fig.text(0.01, 0.003, f"{CAT.name} (in_galactic_6d_sample). V and σ*: per pixel, maximum likelihood with each star's measurement error deconvolved "
             f"(Zhang et al. 2024 eq. 3, Nelder–Mead); per-star errors from {K_DRAW} Monte Carlo draws of distance modulus, proper motions and v0. "
             f"Dark grey: < {NMIN} stars.\nm = 0 level{'s of (c)–(e)' if a.sigma == 'residual' else ' of (c)'}: per 0.5 kpc ring, the equal-weight mean over {NSEC} azimuthal sectors of the sectors' "
             f"eq. 3 values; pixel value minus the mean level of its stars' rings. Dashed: bar major axis at {BAR_DEG:g}°. Sun: star; Galactic centre: plus.",
             fontsize=8, color=INK_2)
    fig.tight_layout(rect=(0, 0.025, 1, 1))
    savefig(fig, "gaia_dr4_lpv/dr4_mira_face_on_kinematic_maps_deconvolved_zhang2024_" +
            ("sigma_orange_coolwarm" if a.sigma == "raw" else "m_above_0_residuals_coolwarm") + f"_lmc_wesenheit0686_relation{zsuf}")


if __name__ == "__main__":
    main()
