"""Gaia DR4 radial velocities of the Galactic field O-rich Mira candidates (data/gaia_dr4_galactic_field_orich_mira_candidates.csv,
from select_galactic_field_orich_miras_gaia_2mass.py field): are they systemic velocities? And their 6D phase space.

Steps:
  maser-check  DR4 RV products minus circumstellar maser velocities, which stand in for the stellar systemic velocity
               (mira_lc data/masers/maser_gaia_dr3_all.csv: v_sys = OH 1612 double-peak centre or SiO; matched to
               Gaia DR3 within 3"), joined to the O-rich candidates by DR3 source_id. The mira_lc maser HOLD-OUT half
               (data/dr4_prep/maser_split.csv, split == 'holdout') is EXCLUDED: mira_lc reserves it for its final
               method comparison. Products: radial_velocity_single (valid and invalid), rv_median_robust and
               rv_mean_robust (epoch RVs), model_rv_mean (LPV RV Fourier model). Median and robust sd of (Gaia - maser),
               overall and per external_apparent_grvs bin. Writes results/dr4_mira_rv_minus_maser_offset.json.
  6d           O-rich candidates with radial_velocity_single_is_valid and a DR4 proper motion: positions from DR4 ra/dec,
               distances from the ZS23 O-rich W_KJK relation (as in the candidate table), line-of-sight velocity =
               radial_velocity_single minus the maser offset of maser-check (raw value kept), proper motions converted to
               Galactic with astropy, then observe.to_galactocentric (AGAMA; project frame: R0 8.122 kpc, z_sun 20.8 pc,
               v_sun (12.9, 245.6, 7.78) km/s; astropy-default axes, Sun at x = -R0, y towards l = 90 deg).
               phi = arctan2(y, x); v_R = (x v_x + y v_y) / R; v_phi = -(x v_y - y v_x) / R (positive along rotation).
               Table data/gaia_dr4_galactic_field_orich_mira_rv_6d.csv; figure
               figures/gaia_dr4_lpv/galactic_field_orich_mira_dr4_rv_sample_spatial_distribution_and_velocity_maps.png
Run: python scripts/dr4_orich_mira_rv_6d_phase_space.py maser-check
     python scripts/dr4_orich_mira_rv_6d_phase_space.py 6d
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, LinearSegmentedColormap
from astropy.coordinates import SkyCoord
import astropy.units as u

from common import CMAP_SEQ, ACCENT, INK_2, BLUE_RAMP, DATA_DIR, RESULTS_DIR, R0_KPC, Z_SUN_KPC, set_style, savefig
from observe import to_galactocentric
from select_galactic_field_orich_miras_gaia_2mass import read_dr4_columns

MIRA_LC = Path.home() / "Dropbox/python_script/mira_lc/data"
MASERS = MIRA_LC / "masers/maser_gaia_dr3_all.csv"
MASER_SPLIT = MIRA_LC / "dr4_prep/maser_split.csv"
CANDIDATES = DATA_DIR / "gaia_dr4_galactic_field_orich_mira_candidates.csv"
OFFSET_JSON = RESULTS_DIR / "dr4_mira_rv_minus_maser_offset.json"
OUT_6D = DATA_DIR / "gaia_dr4_galactic_field_orich_mira_rv_6d.csv"
CMAP_DIV = LinearSegmentedColormap.from_list("div", ["#1f5fbf", "#9ec5f4", "#f2f1ee", "#f4a582", "#b2182b"])
RV_COLS = ["radial_velocity_single", "radial_velocity_single_error", "radial_velocity_single_is_valid", "rv_nb_transits",
           "rv_median_robust", "rv_mean_robust", "rv_amplitude_robust", "external_apparent_grvs"]


def robust_sd(x):
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x))) if len(x) else np.nan


def is_true(s):
    return s.astype(str).str.strip().str.lower().isin(["true", "1", "t"])


def load_candidates_with_rv():
    r = pd.read_csv(CANDIDATES)
    ids = r["source_id"].to_numpy(np.int64)
    r = r.merge(read_dr4_columns("gaiadr4_lpv_rvs.fits", ids, RV_COLS), on="source_id", how="left")
    r = r.merge(read_dr4_columns("gaiadr4_vari_long_period_variable.fits", ids,
                                 ["model_rv_num_frequencies", "model_rv_mean", "model_rv_mean_error"]), on="source_id", how="left")
    r["rv_valid"] = is_true(r["radial_velocity_single_is_valid"])
    r["rv_model"] = r["model_rv_num_frequencies"].fillna(0) > 0
    return r


def maser_check():
    r = load_candidates_with_rv()
    m = pd.read_csv(MASERS, usecols=["source_id", "v_sys", "v_sys_src", "sep", "mira_like"])
    m = m[np.isfinite(m["v_sys"])].rename(columns={"source_id": "dr3_source_id"})
    split = pd.read_csv(MASER_SPLIT, usecols=["source_id", "split"])
    hold = set(split.loc[split["split"] == "holdout", "source_id"].astype(np.int64))
    print(f"maser table: {len(m):,} Gaia DR3 sources with a systemic maser velocity; mira_lc hold-out: {len(hold)} (excluded)")
    r = r[r["dr3_source_id"].notna()].copy()
    r["dr3_source_id"] = r["dr3_source_id"].astype(np.int64)
    x = r.merge(m, on="dr3_source_id", how="inner")
    n_hold = x["dr3_source_id"].isin(hold).sum()
    x = x[~x["dr3_source_id"].isin(hold)].copy()
    print(f"O-rich candidates with a maser velocity: {len(x) + n_hold}; hold-out removed: {n_hold}; used: {len(x)} "
          f"(OH {np.sum(x['v_sys_src'].astype(str).str.contains('OH'))}, separation < 1\": {np.sum(x['sep'] < 1)})")
    prods = {"radial_velocity_single, valid": (x["radial_velocity_single"], x["rv_valid"]),
             "radial_velocity_single, invalid": (x["radial_velocity_single"], ~x["rv_valid"] & np.isfinite(x["radial_velocity_single"])),
             "rv_median_robust (epoch RVs)": (x["rv_median_robust"], np.isfinite(x["rv_median_robust"])),
             "rv_mean_robust (epoch RVs)": (x["rv_mean_robust"], np.isfinite(x["rv_mean_robust"])),
             "model_rv_mean (LPV RV Fourier model)": (x["model_rv_mean"], x["rv_model"])}
    res = {}
    for name, (v, msk) in prods.items():
        d = (v - x["v_sys"])[msk]
        res[name] = dict(N=int(msk.sum()), median=float(np.median(d)) if len(d) else None, robust_sd=float(robust_sd(d)) if len(d) else None,
                         frac_within_20=float(np.mean(np.abs(d - np.median(d)) < 20)) if len(d) else None)
        print(f"  {name}: N {msk.sum()}, Gaia - maser median {np.median(d):+.2f} km/s, robust sd {robust_sd(d):.2f}, "
              f"within 20 km/s of the median {100 * res[name]['frac_within_20']:.0f}%" if len(d) else f"  {name}: none")
    v = x["rv_valid"]
    print("  valid radial_velocity_single minus maser, per external_apparent_grvs bin:")
    for lo, hi in [(-9, 11), (11, 12), (12, 13), (13, 99)]:
        b = v & (x["external_apparent_grvs"] >= lo) & (x["external_apparent_grvs"] < hi)
        d = (x["radial_velocity_single"] - x["v_sys"])[b]
        off0 = np.median((x["radial_velocity_single"] - x["v_sys"])[v & (x["external_apparent_grvs"] < 11)])
        print(f"    G_RVS {lo}-{hi}: N {b.sum()}, median {np.median(d):+.2f}, robust sd {robust_sd(d):.2f}; within 20 km/s of the "
              f"G_RVS < 11 offset ({off0:+.1f}): {np.sum(np.abs(d - off0) < 20)} ({100 * np.mean(np.abs(d - off0) < 20):.0f}%); "
              f"those: robust sd {robust_sd(d[np.abs(d - off0) < 20]):.2f}; Mira-like (mira_lc flag) {int(is_true(x.loc[b, 'mira_like']).sum())}; "
              f"OH {int(x.loc[b, 'v_sys_src'].astype(str).str.contains('OH').sum())}; period median {x.loc[b, 'period'].median():.0f} d"
              if b.sum() else f"    G_RVS {lo}-{hi}: none")
    bb = v & x["rv_model"]
    d1, d2 = (x["radial_velocity_single"] - x["v_sys"])[bb], (x["model_rv_mean"] - x["v_sys"])[bb]
    print(f"  stars with both a valid combined RV and an RV model (N {bb.sum()}): combined - maser {np.median(d1):+.2f} / {robust_sd(d1):.2f}; "
          f"model - maser {np.median(d2):+.2f} / {robust_sd(d2):.2f}")
    off = res["radial_velocity_single, valid"]
    OFFSET_JSON.write_text(json.dumps(dict(
        note="median and robust sd of (Gaia DR4 radial_velocity_single, valid) - maser systemic velocity, field O-rich Mira "
             "candidates, mira_lc maser hold-out excluded; made by scripts/dr4_orich_mira_rv_6d_phase_space.py maser-check",
        offset_kms=off["median"], robust_sd_kms=off["robust_sd"], N=off["N"], all_products=res), indent=1))
    print(f"wrote {OFFSET_JSON}")


def six_d():
    off = json.loads(OFFSET_JSON.read_text())
    print(f"maser offset applied: {off['offset_kms']:+.2f} km/s (robust sd {off['robust_sd_kms']:.2f}, N {off['N']})")
    r = load_candidates_with_rv()
    r = r[r["rv_valid"]].copy()
    ids = r["source_id"].to_numpy(np.int64)
    a = read_dr4_columns("gaiadr4_lpv_astrometry.fits", ids, ["ra", "dec", "parallax", "parallax_error", "pmra", "pmra_error",
                                                             "pmdec", "pmdec_error", "pmra_pmdec_corr", "ruwe",
                                                             "unreliable_astrometry", "astro_pipeline"])
    r = r.merge(a, on="source_id", how="left")
    has_pm = np.isfinite(r["pmra"]) & np.isfinite(r["pmdec"])
    unrel = is_true(r["unreliable_astrometry"])
    print(f"valid combined RV: {len(r):,}; with DR4 astrometry: {r['ra'].notna().sum():,}; with a proper motion: {has_pm.sum():,}; "
          f"of these unreliable_astrometry: {(has_pm & unrel).sum():,}; RUWE > 1.4: {(has_pm & (r['ruwe'] > 1.4)).sum():,}")
    print(f"  astro_pipeline: {dict(r.loc[has_pm, 'astro_pipeline'].astype(str).value_counts())}")
    r = r[has_pm].copy()
    c = SkyCoord(ra=r["ra"].to_numpy() * u.deg, dec=r["dec"].to_numpy() * u.deg,
                 pm_ra_cosdec=r["pmra"].to_numpy() * u.mas / u.yr, pm_dec=r["pmdec"].to_numpy() * u.mas / u.yr).galactic
    r["l"], r["b"] = c.l.deg, c.b.deg
    r["pml"], r["pmb"] = c.pm_l_cosb.to_value(u.mas / u.yr), c.pm_b.to_value(u.mas / u.yr)
    r["v_los_raw"] = r["radial_velocity_single"]
    r["v_los"] = r["radial_velocity_single"] - off["offset_kms"]
    for tag, vl in [("", r["v_los"]), ("_rawrv", r["v_los_raw"])]:
        x, y, z, vx, vy, vz = to_galactocentric(r["l"].to_numpy(), r["b"].to_numpy(), r["d_kpc"].to_numpy(),
                                                r["pml"].to_numpy(), r["pmb"].to_numpy(), vl.to_numpy())
        R = np.hypot(x, y)
        if tag == "":
            r["x"], r["y"], r["z"], r["vx"], r["vy"], r["vz"] = x, y, z, vx, vy, vz
            r["R"], r["phi"] = R, np.arctan2(y, x)
        r[f"vR{tag}"] = (x * vx + y * vy) / R
        r[f"vphi{tag}"] = -(x * vy - y * vx) / R
    near = r["d_kpc"] < 30
    print(f"6D sample: {len(r):,} (d < 30 kpc: {near.sum():,})")
    for q in ["d_kpc", "R", "z", "vR", "vphi", "vz"]:
        print(f"  {q}: percentiles 1/16/50/84/99 {np.percentile(r.loc[near, q], [1, 16, 50, 84, 99]).round(2)}")
    print(f"  R < 5 kpc: {np.sum(near & (r['R'] < 5)):,}; 5-10: {np.sum(near & (r['R'] >= 5) & (r['R'] < 10)):,}; >= 10: {np.sum(near & (r['R'] >= 10)):,}")
    print("  median v_phi / v_R / v_z and robust sd per R bin (d < 30 kpc, |z| < 1 kpc), offset-corrected RV [raw RV v_phi, v_R medians]:")
    for lo, hi in [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8), (8, 9), (9, 10), (10, 12), (12, 15)]:
        b = near & (r["R"] >= lo) & (r["R"] < hi) & (r["z"].abs() < 1)
        if b.sum() >= 20:
            print(f"    R {lo}-{hi}: N {b.sum():5d}; v_phi {r.loc[b, 'vphi'].median():7.1f} ({robust_sd(r.loc[b, 'vphi']):5.1f}); "
                  f"v_R {r.loc[b, 'vR'].median():6.1f} ({robust_sd(r.loc[b, 'vR']):5.1f}); v_z {r.loc[b, 'vz'].median():5.1f} "
                  f"({robust_sd(r.loc[b, 'vz']):5.1f})  [raw: {r.loc[b, 'vphi_rawrv'].median():7.1f}, {r.loc[b, 'vR_rawrv'].median():6.1f}]")
    cols = ["source_id", "dr3_source_id", "ra", "dec", "l", "b", "d_kpc", "dm", "period", "logp", "amp_g_dom", "chemical_type",
            "j_m", "ks_m", "parallax", "parallax_error", "pmra", "pmra_error", "pmdec", "pmdec_error", "pmra_pmdec_corr", "ruwe",
            "unreliable_astrometry", "pml", "pmb", "radial_velocity_single", "radial_velocity_single_error", "rv_nb_transits",
            "external_apparent_grvs", "model_rv_mean", "v_los_raw", "v_los", "x", "y", "z", "R", "phi", "vx", "vy", "vz", "vR", "vphi",
            "vR_rawrv", "vphi_rawrv"]
    r[cols].to_csv(OUT_6D, index=False)
    print(f"wrote {OUT_6D} ({len(r):,} rows)")

    # ---------------- figure ----------------
    set_style()
    fig, axs = plt.subplots(2, 3, figsize=(21.0, 13.0))
    s = r[near]
    ax = axs[0, 0]
    lb, bb = np.arange(-180, 180.1, 2.0), np.arange(-90, 90.1, 2.0)
    ll = np.where(s["l"] > 180, s["l"] - 360, s["l"])
    h, _, _ = np.histogram2d(ll, s["b"], bins=[lb, bb])
    im = ax.pcolormesh(lb, bb, np.ma.masked_equal(h.T, 0), cmap=CMAP_SEQ, norm=LogNorm(vmin=1, vmax=h.max()), rasterized=True)
    ax.set_xlim(180, -180); ax.set_ylim(-90, 90); ax.set_aspect("equal")
    ax.set_xlabel("l (deg)"); ax.set_ylabel("b (deg)")
    ax.set_title(f"(a) O-rich candidates with a valid DR4 RV and a proper motion,\nd < 30 kpc: {len(s):,}", loc="left")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label="stars per 2° × 2°")
    for ax, (c1, c2, lab, lim) in zip([axs[0, 1], axs[0, 2]], [("x", "y", "y (kpc)", 20), ("x", "z", "z (kpc)", 10)]):
        e1, e2 = np.arange(-25, 15.01, 0.25), np.arange(-lim, lim + 0.01, 0.25)
        h, _, _ = np.histogram2d(s[c1], s[c2], bins=[e1, e2])
        im = ax.pcolormesh(e1, e2, np.ma.masked_equal(h.T, 0), cmap=CMAP_SEQ, norm=LogNorm(vmin=1, vmax=h.max()), rasterized=True)
        ax.plot(-R0_KPC, Z_SUN_KPC if c2 == "z" else 0, marker="*", ms=12, color=ACCENT, mec="k", mew=0.5, ls="none", label="Sun")
        ax.plot(0, 0, marker="+", ms=12, color="k", mew=1.5, ls="none", label="Galactic centre")
        ax.set_xlim(e1[0], e1[-1]); ax.set_ylim(e2[0], e2[-1]); ax.set_aspect("equal")
        ax.set_xlabel("x (kpc)"); ax.set_ylabel(lab); ax.legend(loc="upper left", fontsize=8)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label="stars per 0.25 × 0.25 kpc")
    axs[0, 1].set_title("(b) face-on (ZS23 W_KJK distances)", loc="left")
    axs[0, 2].set_title("(c) edge-on", loc="left")
    # median velocity maps, |z| < 1 kpc, 0.5 kpc pixels with >= 10 stars
    sz = s[s["z"].abs() < 1]
    e = np.arange(-12, 12.01, 0.5)
    cnt, _, _ = np.histogram2d(sz["x"], sz["y"], bins=[e, e])
    ix, iy = np.digitize(sz["x"], e) - 1, np.digitize(sz["y"], e) - 1
    ok = (ix >= 0) & (ix < len(e) - 1) & (iy >= 0) & (iy < len(e) - 1)
    for ax, q, vlim, lab in [(axs[1, 0], "vR", 60, r"median $v_R$ (km/s)"), (axs[1, 1], "vphi", None, r"median $v_\phi$ (km/s)")]:
        g = pd.DataFrame({"ix": ix[ok], "iy": iy[ok], "v": sz[q].to_numpy()[ok]}).groupby(["ix", "iy"])["v"].median()
        mp = np.full((len(e) - 1, len(e) - 1), np.nan)
        for (i, j), val in g.items():
            if cnt[i, j] >= 10:
                mp[i, j] = val
        if q == "vR":
            im = ax.pcolormesh(e, e, mp.T, cmap=CMAP_DIV, vmin=-vlim, vmax=vlim, rasterized=True)
        else:
            im = ax.pcolormesh(e, e, mp.T, cmap=CMAP_SEQ, vmin=0, vmax=260, rasterized=True)
        ax.plot(-R0_KPC, 0, marker="*", ms=12, color=ACCENT, mec="k", mew=0.5, ls="none")
        ax.plot(0, 0, marker="+", ms=12, color="k", mew=1.5, ls="none")
        ax.set_xlim(e[0], e[-1]); ax.set_ylim(e[0], e[-1]); ax.set_aspect("equal")
        ax.set_xlabel("x (kpc)"); ax.set_ylabel("y (kpc)")
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label=lab)
    axs[1, 0].set_title(r"(d) median $v_R$, |z| < 1 kpc, 0.5 kpc pixels with ≥ 10 stars", loc="left")
    axs[1, 1].set_title(r"(e) median $v_\phi$ (positive = with rotation), same pixels", loc="left")
    ax = axs[1, 2]
    edges = np.arange(0, 15.01, 0.5)
    mids = 0.5 * (edges[1:] + edges[:-1])
    for q, col, lab in [("vphi", BLUE_RAMP[5], r"$v_\phi$"), ("vR", ACCENT, r"$v_R$"), ("vz", "#6b6a66", r"$v_z$")]:
        med, lo, hi = [], [], []
        for a0, a1 in zip(edges[:-1], edges[1:]):
            v = sz.loc[(sz["R"] >= a0) & (sz["R"] < a1), q]
            ok_ = len(v) >= 20
            med.append(v.median() if ok_ else np.nan); lo.append(v.quantile(.16) if ok_ else np.nan); hi.append(v.quantile(.84) if ok_ else np.nan)
        ax.plot(mids, med, color=col, lw=1.8, label=f"median {lab}")
        ax.fill_between(mids, lo, hi, color=col, alpha=0.15, lw=0)
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xlim(0, 15); ax.set_ylim(-250, 350)
    ax.set_xlabel("R (kpc)"); ax.set_ylabel("velocity (km/s)")
    ax.set_title("(f) median and 16–84% range per 0.5 kpc in R, |z| < 1 kpc", loc="left")
    ax.legend(loc="upper right", fontsize=8)
    fig.text(0.01, -0.01, f"Gaia DR4 field O-rich Mira candidates (ΔG ≥ 0.3, ΔW < 0.8) with radial_velocity_single_is_valid and a DR4 proper motion. "
             f"v_los = DR4 radial_velocity_single − ({off['offset_kms']:+.1f} km/s maser offset). Distances: ZS23 W_KJK relation. "
             "Frame: R0 8.122 kpc, v_sun (12.9, 245.6, 7.78) km/s.", fontsize=8, color=INK_2)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/galactic_field_orich_mira_dr4_rv_sample_spatial_distribution_and_velocity_maps")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("step", choices=["maser-check", "6d"])
    a = ap.parse_args()
    maser_check() if a.step == "maser-check" else six_d()


if __name__ == "__main__":
    main()
