"""How many DR4 LA-LPV candidates (Zhang et al. 2024 recipe on Gaia DR4, zhang2024_lalpv_selection_dr3_vs_dr4.py) are not
in DR3, and spatial + kinematic maps of DR4 against the DR3 sample of the paper.

Samples:
  DR3   the paper's final 6D sample (make_osarg_data.final_sample: sigma_M < 0.4 and a DR3 RV, 33,704 stars; DR3
        astrometry, DR3 RVs, the paper's luminosity distances).
  DR4   data/gaia_dr4_lalpv_zhang2024_selection.csv with sigma_M < 0.4 (dominant period; no YSO / gal_contam cut, not
        available in DR4), DR4 astrometry (ra, dec, pmra, pmdec), DR4 radial_velocity_single where
        radial_velocity_single_is_valid, the recipe's PL distances. "New" = DR3 counterpart not in the paper's file.
  Both: Magellanic Clouds removed (12 deg around the LMC, 6 deg around the SMC).
Counts: DR4 candidates by membership in (a) the paper's final sample, (b) the paper's file, (c) the DR3 LPV catalogue
  (mira_lc data/mira_sel/vari_long_period_variable.parquet, 1,720,588 rows) with the DR3 reason they were not selected,
  (d) none; new stars by G semi-amplitude. The paper's final stars that the DR4 recipe loses, and why.
RV check: DR4 valid RV - DR3 RV for stars in both; bulge line-of-sight rotation slope (median v.n per 2 deg in l,
  |l| < 10 deg, R < 3 kpc, |z| < 1.5 kpc) per sample.
Maps (figure): rows DR3 / DR4 all / DR4 new only; columns sky density, face-on density, mean v_R and mean v_phi
  (|z| < 1 kpc, 0.5 kpc pixels with >= 15 stars); v_R m = 2 term at R 1-4 kpc (test_dr4_mira_vR_quadrupole_vs_osarg.m2).
Figures: figures/gaia_dr4_lpv/lalpv_dr4_vs_dr3_sky_face_on_density_and_mean_vR_vphi_maps.png;
  figures/gaia_dr4_lpv/lalpv_dr4_mean_vR_maps_by_g_amplitude.png (is the far-side v_R pattern a distance artefact?
  v_R maps and per-ring m = 2 out to 8 kpc, near vs far side, by G semi-amplitude)
Run: python scripts/dr4_lalpv_new_stars_and_maps_vs_dr3.py
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, LinearSegmentedColormap
from astropy.coordinates import SkyCoord
from astropy.io import fits
import astropy.units as u

from common import DATA_DIR, CMAP_SEQ, ACCENT, INK_2, R0_KPC, set_style, savefig
from observe import to_galactocentric
from make_osarg_data import final_sample
from plot_dr4_lpv_lmc_period_magnitude import gnomonic
from fetch_dr4_lpv_2mass import MERGED
from select_galactic_field_orich_miras_gaia_2mass import read_dr4_columns
from zhang2024_lalpv_selection_dr3_vs_dr4 import load_dr4, MIRA_SEL, SEQ, SIG_MAX, AMP_MAX, DR3_FILE
from test_dr4_mira_vR_quadrupole_vs_osarg import m2

CMAP_DIV = LinearSegmentedColormap.from_list("div", ["#1f5fbf", "#9ec5f4", "#f2f1ee", "#f4a582", "#b2182b"])


def robust_sd(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x))) if len(x) > 2 else np.nan


def is_true(s):
    return s.astype(str).str.strip().str.lower().isin(["true", "1", "t"])


def add_cyl(df):
    df["R"] = np.hypot(df["x"], df["y"])
    df["phi"] = np.arctan2(df["y"], df["x"])
    df["vR"] = (df["x"] * df["vx"] + df["y"] * df["vy"]) / df["R"]
    df["vphi"] = -(df["x"] * df["vy"] - df["y"] * df["vx"]) / df["R"]
    return df


def los_slope(df, nboot=200, rng=np.random.default_rng(7)):
    d = df[(df["R"] < 3) & (df["z"].abs() < 1.5)]
    l, b = np.radians(d["l"].to_numpy()), np.radians(d["b"].to_numpy())
    vn = d["vx"].to_numpy() * np.cos(b) * np.cos(l) + d["vy"].to_numpy() * np.cos(b) * np.sin(l) + d["vz"].to_numpy() * np.sin(b)
    ll = np.where(d["l"] > 180, d["l"] - 360, d["l"]).astype(float)
    k = np.abs(ll) < 10
    ll, vn = ll[k], vn[k]
    edges = np.arange(-10, 10.01, 2.0)

    def sl(idx):
        j = np.digitize(ll[idx], edges) - 1
        mids, meds = [], []
        for i in range(len(edges) - 1):
            if np.sum(j == i) >= 15:
                mids.append(0.5 * (edges[i] + edges[i + 1])); meds.append(np.median(vn[idx][j == i]))
        return np.polyfit(mids, meds, 1)[0] if len(mids) >= 4 else np.nan

    n = len(ll)
    return n, sl(np.arange(n)), np.nanstd([sl(rng.integers(0, n, n)) for _ in range(nboot)])


def main():
    # ---------------- DR3: the paper ----------------
    fs = final_sample()
    s3 = fs["s"]
    d3 = pd.DataFrame({"source_id": np.asarray(s3["source_id"]).astype(np.int64), "l": fs["l"], "b": fs["b"], "d": fs["dist"],
                       "x": fs["x"], "y": fs["y"], "z": fs["z"], "vx": fs["vx"], "vy": fs["vy"], "vz": fs["vz"],
                       "rv3": fs["vlos"], "ra": np.asarray(s3["ra"], float), "dec": np.asarray(s3["dec"], float)})
    d3["sep_lmc"] = gnomonic(d3["ra"].to_numpy(), d3["dec"].to_numpy(), 80.89, -69.76)[2]
    d3["sep_smc"] = gnomonic(d3["ra"].to_numpy(), d3["dec"].to_numpy(), 13.19, -72.83)[2]
    d3 = add_cyl(d3[(d3["sep_lmc"] >= 12) & (d3["sep_smc"] >= 6)].copy())
    with fits.open(DR3_FILE, memmap=True) as h:
        x = h[1].data
        paper_all = pd.DataFrame({"dr3_source_id": np.asarray(x["source_id"]).astype(np.int64),
                                  "sig_M3": np.asarray(x["M_JKs_sigma"]).astype(float), "rv3": np.asarray(x["radial_velocity"]).astype(float)})
    paper_final = set(paper_all.loc[paper_all["sig_M3"] < SIG_MAX, "dr3_source_id"])
    paper_file = set(paper_all["dr3_source_id"])
    print(f"DR3 paper: file {len(paper_file):,}; final sigma_M < 0.4 {len(paper_final):,}; 6D (with DR3 RV) outside the MCs {len(d3):,}")

    # ---------------- DR4 candidates and their DR3 membership ----------------
    c4 = pd.read_csv(DATA_DIR / "gaia_dr4_lalpv_zhang2024_selection.csv")
    c4 = c4[c4["sig_M"] < SIG_MAX].copy()
    print(f"DR4 recipe (sigma_M < 0.4): {len(c4):,}; with a DR3 counterpart id: {c4['dr3_source_id'].notna().sum():,}")
    c4["dr3_source_id"] = c4["dr3_source_id"].astype(np.int64)
    lpv3 = pd.read_parquet(MIRA_SEL / "vari_long_period_variable.parquet", columns=["source_id", "frequency", "amplitude"])
    cls3 = pd.read_parquet(MIRA_SEL / "vari_classifier_result_lpv.parquet", columns=["source_id", "best_class_score"])
    lpv3 = lpv3.merge(cls3, on="source_id", how="left").rename(columns={"source_id": "dr3_source_id"})
    c4 = c4.merge(lpv3, on="dr3_source_id", how="left", indicator=True)
    in_lpv3 = (c4["_merge"] == "both").to_numpy()
    c4["status"] = np.select(
        [c4["dr3_source_id"].isin(paper_final), c4["dr3_source_id"].isin(paper_file), in_lpv3],
        ["paper final sample", "paper file, sigma_M >= 0.4 in DR3", "DR3 LPV catalogue, not in the paper's file"],
        default="not in the DR3 LPV catalogue")
    field = (c4["sep_lmc"] >= 12) & (c4["sep_smc"] >= 6)
    print("\nDR4 candidates by DR3 status (all sky | outside the MCs):")
    for st in ["paper final sample", "paper file, sigma_M >= 0.4 in DR3", "DR3 LPV catalogue, not in the paper's file", "not in the DR3 LPV catalogue"]:
        m_ = c4["status"] == st
        print(f"  {st}: {m_.sum():,} ({100 * m_.mean():.1f}%) | {np.sum(m_ & field):,}")
    # why the DR3-catalogued ones were not in the paper (DR3 values, in order)
    w = c4[c4["status"] == "DR3 LPV catalogue, not in the paper's file"].copy()
    lp3 = np.log10(1 / w["frequency"])
    inwin = ((lp3 > SEQ["OSARG"]["lo"]) & (lp3 < SEQ["OSARG"]["hi"])) | ((lp3 > SEQ["LSP"]["lo"]) & (lp3 < SEQ["LSP"]["hi"]))
    reasons = np.select([~np.isfinite(w["frequency"]), w["amplitude"] >= AMP_MAX, ~inwin, ~(w["best_class_score"] > 0.8)],
                        ["no DR3 period", "DR3 amplitude >= 0.15", "DR3 period outside the windows", "best_class_score <= 0.8"],
                        default="other (2MASS match / gal_contam)")
    print(f"  why the {len(w):,} DR3-catalogued ones were not in the paper (first failing DR3 cut): "
          f"{dict(pd.Series(reasons).value_counts())}")
    new = ~c4["dr3_source_id"].isin(paper_file)
    c4["new"] = new
    print(f"\nNOT in the paper's file: {new.sum():,} of {len(c4):,} ({100 * new.mean():.1f}%); outside the MCs {np.sum(new & field):,}")
    for lo, hi in [(0, 0.02), (0.02, 0.05), (0.05, 0.1), (0.1, 0.15)]:
        b_ = (c4["amp"] >= lo) & (c4["amp"] < hi)
        print(f"  G semi-amplitude {lo}-{hi}: all {b_.sum():,}, new {np.sum(b_ & new):,} ({100 * np.sum(b_ & new) / max(b_.sum(), 1):.0f}% new)")
    print(f"  by sequence: new OSARG {np.sum(new & (c4['seq'] == 'OSARG')):,}, new LSP {np.sum(new & (c4['seq'] == 'LSP')):,} "
          f"(all OSARG {np.sum(c4['seq'] == 'OSARG'):,}, LSP {np.sum(c4['seq'] == 'LSP'):,})")

    # the paper's final stars the DR4 recipe loses
    lost = paper_final - set(c4["dr3_source_id"])
    d4all = load_dr4("dominant")
    d4all = d4all[d4all["dr3_source_id"].notna()].copy()
    d4all["dr3_source_id"] = d4all["dr3_source_id"].astype(np.int64)
    d4all = d4all.drop_duplicates("dr3_source_id").set_index("dr3_source_id")
    with fits.open(MERGED, memmap=True) as h:
        merged_ids = set(np.asarray(h[1].data["dr3_source_id"]).astype(np.int64))
    lost = np.array(sorted(lost), dtype=np.int64)
    in_d4 = np.isin(lost, d4all.index.to_numpy())
    r_ = np.full(len(lost), "", dtype=object)
    r_[~in_d4 & ~np.isin(lost, list(merged_ids))] = "not a DR4 LPV with a 2MASS match"
    r_[~in_d4 & np.isin(lost, list(merged_ids))] = "DR4 LPV without a published period"
    q = d4all.loc[lost[in_d4]]
    rr = np.select([q["ph_qual"].astype(str) != "AAA", q["amp"] >= AMP_MAX, q["seq"] == "", q["sig_M"] >= SIG_MAX],
                   ["2MASS not AAA", "DR4 amplitude >= 0.15", "DR4 period outside the windows", "DR4 sigma_M >= 0.4"], default="other")
    r_[in_d4] = rr
    print(f"\npaper's final stars ({len(paper_final):,}) not in the DR4 recipe sample: {len(lost):,}; reasons {dict(pd.Series(r_).value_counts())}")

    # ---------------- DR4 6D ----------------
    c4f = c4[field].copy()
    ids = c4f["source_id"].to_numpy(np.int64)
    a = read_dr4_columns("gaiadr4_lpv_astrometry.fits", ids, ["ra", "dec", "pmra", "pmdec"])
    rv = read_dr4_columns("gaiadr4_lpv_rvs.fits", ids, ["radial_velocity_single", "radial_velocity_single_is_valid", "external_apparent_grvs"])
    c4f = c4f.merge(a, on="source_id", how="left").merge(rv, on="source_id", how="left")
    valid = is_true(c4f["radial_velocity_single_is_valid"]) & np.isfinite(c4f["pmra"])
    print(f"\nDR4 recipe outside the MCs: {len(c4f):,}; with a proper motion {np.isfinite(c4f['pmra']).sum():,}; with a valid DR4 RV "
          f"{valid.sum():,} ({100 * valid.mean():.1f}%); new stars with a valid RV {np.sum(valid & c4f['new']):,}")
    g = c4f[valid].copy()
    cc = SkyCoord(ra=g["ra"].to_numpy() * u.deg, dec=g["dec"].to_numpy() * u.deg,
                  pm_ra_cosdec=g["pmra"].to_numpy() * u.mas / u.yr, pm_dec=g["pmdec"].to_numpy() * u.mas / u.yr).galactic
    g["l"], g["b"] = cc.l.deg, cc.b.deg
    x, y, z, vx, vy, vz = to_galactocentric(g["l"].to_numpy(), g["b"].to_numpy(), g["d_pl"].to_numpy(),
                                            cc.pm_l_cosb.to_value(u.mas / u.yr), cc.pm_b.to_value(u.mas / u.yr), g["radial_velocity_single"].to_numpy())
    g["x"], g["y"], g["z"], g["vx"], g["vy"], g["vz"] = x, y, z, vx, vy, vz
    g = add_cyl(g)

    # RV check against DR3 for the same stars
    rc = g.merge(paper_all[["dr3_source_id", "rv3"]], on="dr3_source_id", how="inner")
    rc = rc[np.isfinite(rc["rv3"])]
    dv = rc["radial_velocity_single"] - rc["rv3"]
    print(f"\nRV check, DR4 valid - DR3 (stars in both): N {len(rc):,}; median {np.median(dv):+.2f} km/s; robust sd {robust_sd(dv):.2f}; "
          f"|diff| > 20: {100 * np.mean(np.abs(dv) > 20):.2f}%; > 50: {100 * np.mean(np.abs(dv) > 50):.2f}%")
    for lo, hi in [(-9, 11), (11, 12), (12, 13), (13, 99)]:
        b_ = (rc["external_apparent_grvs"] >= lo) & (rc["external_apparent_grvs"] < hi)
        print(f"  G_RVS {lo}-{hi}: N {b_.sum():,}; robust sd {robust_sd(dv[b_]):.2f}; |diff| > 20: {100 * np.mean(np.abs(dv[b_]) > 20):.2f}%")
    has3 = g["dr3_source_id"].isin(set(paper_all.loc[np.isfinite(paper_all["rv3"]), "dr3_source_id"]))
    print(f"  DR4 valid-RV stars without a DR3 RV in the paper's file: {np.sum(~has3):,} of {len(g):,}")

    samples = {"DR3: Zhang+24 final sample": d3, "DR4: same recipe, valid DR4 RV": g, "DR4: stars not in the Zhang+24 file": g[g["new"]],
               "DR4: in the Zhang+24 file": g[~g["new"]], "DR4: G semi-amplitude >= 0.05 (provisional)": g[g["amp"] >= 0.05]}
    print("\nsample summaries (outside the MCs): N; R < 5 kpc; d percentiles 16/50/84; v_R m = 2 at R 1-4 kpc, |z| < 1; "
          "bulge l.o.s. rotation slope (km/s/deg); median v_phi at R 4-6, |z| < 1")
    res = {}
    for name, df in samples.items():
        q2 = m2(df, 1, 4)
        n_, sl, esl = los_slope(df)
        vp = df.loc[(df["R"] > 4) & (df["R"] < 6) & (df["z"].abs() < 1), "vphi"]
        res[name] = q2
        dd = np.hypot(np.hypot(df["x"] + R0_KPC, df["y"]), df["z"])
        print(f"  {name}: N {len(df):,}; R < 5 {np.sum(df['R'] < 5):,}; d {np.percentile(dd, [16, 50, 84]).round(2)}; "
              f"m2 {q2['amp']:.1f} +- {q2['amp_err']:.1f} km/s @ {q2['node']:+.1f} +- {q2['node_err']:.1f} deg (N {q2['N']:,}); "
              f"slope {sl:.2f} +- {esl:.2f} (N {n_:,}); v_phi(R 4-6) median {vp.median():.1f}")

    # ---------------- figure ----------------
    set_style()
    rows = ["DR3: Zhang+24 final sample", "DR4: same recipe, valid DR4 RV", "DR4: stars not in the Zhang+24 file"]
    fig, axs = plt.subplots(3, 4, figsize=(26.0, 18.0))
    lb, bb = np.arange(-180, 180.1, 2.0), np.arange(-90, 90.1, 2.0)
    ef = np.arange(-20, 20.01, 0.25)
    e = np.arange(-8, 8.01, 0.5)
    for i, name in enumerate(rows):
        df = samples[name]
        ll = np.where(df["l"] > 180, df["l"] - 360, df["l"])
        h, _, _ = np.histogram2d(ll, df["b"], bins=[lb, bb])
        ax = axs[i, 0]
        im = ax.pcolormesh(lb, bb, np.ma.masked_equal(h.T, 0), cmap=CMAP_SEQ, norm=LogNorm(vmin=1, vmax=max(h.max(), 2)), rasterized=True)
        ax.set_xlim(180, -180); ax.set_ylim(-90, 90); ax.set_aspect("equal")
        ax.set_xlabel("l (deg)"); ax.set_ylabel("b (deg)")
        ax.set_title(f"({'abc'[i]}1) {name}\nsky, N {len(df):,}", loc="left")
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label="stars per 2° × 2°")
        ax = axs[i, 1]
        h, _, _ = np.histogram2d(df["x"], df["y"], bins=[ef, ef])
        im = ax.pcolormesh(ef, ef, np.ma.masked_equal(h.T, 0), cmap=CMAP_SEQ, norm=LogNorm(vmin=1, vmax=max(h.max(), 2)), rasterized=True)
        ax.plot(-R0_KPC, 0, marker="*", ms=12, color=ACCENT, mec="k", mew=0.5, ls="none", label="Sun")
        ax.plot(0, 0, marker="+", ms=12, color="k", mew=1.5, ls="none", label="Galactic centre")
        ax.set_xlim(ef[0], ef[-1]); ax.set_ylim(ef[0], ef[-1]); ax.set_aspect("equal")
        ax.set_xlabel("x (kpc)"); ax.set_ylabel("y (kpc)"); ax.legend(loc="upper left", fontsize=8)
        ax.set_title(f"({'abc'[i]}2) face-on density, R < 5 kpc: {np.sum(df['R'] < 5):,}", loc="left")
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label="stars per 0.25 × 0.25 kpc")
        s = df[df["z"].abs() < 1]
        cnt, _, _ = np.histogram2d(s["x"], s["y"], bins=[e, e])
        for j, (q, cmap, vmin, vmax, lab) in enumerate([("vR", CMAP_DIV, -60, 60, r"mean $v_R$ (km/s)"),
                                                         ("vphi", CMAP_SEQ, 0, 260, r"mean $v_\phi$ (km/s)")]):
            sm, _, _ = np.histogram2d(s["x"], s["y"], bins=[e, e], weights=s[q])
            with np.errstate(invalid="ignore", divide="ignore"):
                mp = np.where(cnt >= 15, sm / cnt, np.nan)
            ax = axs[i, 2 + j]
            im = ax.pcolormesh(e, e, mp.T, cmap=cmap, vmin=vmin, vmax=vmax, rasterized=True)
            ax.plot(0, 0, marker="+", ms=12, color="k", mew=1.5, ls="none")
            t = np.radians(-26)
            ax.plot([-5 * np.cos(t), 5 * np.cos(t)], [-5 * np.sin(t), 5 * np.sin(t)], color="k", lw=0.8, ls="--", label="bar major axis, −26°")
            ax.set_xlim(e[0], e[-1]); ax.set_ylim(e[0], e[-1]); ax.set_aspect("equal")
            ax.set_xlabel("x (kpc)"); ax.set_ylabel("y (kpc)"); ax.legend(loc="lower left", fontsize=8)
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label=lab)
        q2 = res[name]
        axs[i, 2].set_title(f"({'abc'[i]}3) mean v_R, |z| < 1 kpc, 0.5 kpc pixels ≥ 15 stars\nm = 2 at R 1–4: {q2['amp']:.1f} ± {q2['amp_err']:.1f} km/s, "
                            f"node {q2['node']:+.0f} ± {q2['node_err']:.0f}°", loc="left")
        axs[i, 3].set_title(f"({'abc'[i]}4) mean v_φ (positive = with rotation), same pixels", loc="left")
    fig.text(0.01, -0.005, "DR3: Zhang et al. 2024 final sample (σ_M < 0.4, DR3 RV, DR3 astrometry, their PL distances). DR4: the same recipe on Gaia DR4 "
             "(dominant period; no YSO / gal_contam cut), σ_M < 0.4, valid DR4 radial_velocity_single, DR4 astrometry. "
             "Magellanic Clouds removed in all rows.", fontsize=9, color=INK_2)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/lalpv_dr4_vs_dr3_sky_face_on_density_and_mean_vR_vphi_maps")

    # ---------------- is the DR4 far-side v_R pattern real? split by G semi-amplitude ----------------
    split = {"DR3: Zhang+24 final sample": d3, "DR4: in the Zhang+24 file": g[~g["new"]],
             "DR4: G semi-amplitude >= 0.05": g[g["amp"] >= 0.05], "DR4: G semi-amplitude 0.02-0.05": g[(g["amp"] >= 0.02) & (g["amp"] < 0.05)],
             "DR4: G semi-amplitude < 0.02": g[g["amp"] < 0.02]}
    rings = [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8)]
    print("\nv_R m = 2 amplitude (km/s) @ node (deg) per ring, |z| < 1 kpc; then R 1-4 kpc near side (x < 0) | far side (x > 0)")
    for name, df in split.items():
        cells = []
        for lo, hi in rings:
            q = m2(df, lo, hi, nboot=50)
            cells.append(f"{lo}-{hi}: {q['amp']:.1f}+-{q['amp_err']:.1f} @ {q['node']:+.0f}" if np.isfinite(q["amp"]) else f"{lo}-{hi}: -")
        qn, qf = m2(df[df["x"] < 0], 1, 4, nboot=100), m2(df[df["x"] > 0], 1, 4, nboot=100)
        print(f"  {name} (N {len(df):,}): " + "; ".join(cells) +
              f" | near {qn['amp']:.1f}+-{qn['amp_err']:.1f} @ {qn['node']:+.0f}, far {qf['amp']:.1f}+-{qf['amp_err']:.1f} @ {qf['node']:+.0f}")
    fig, axs = plt.subplots(1, 4, figsize=(26.0, 6.4))
    for ax, name in zip(axs, ["DR4: in the Zhang+24 file", "DR4: G semi-amplitude >= 0.05", "DR4: G semi-amplitude 0.02-0.05", "DR4: G semi-amplitude < 0.02"]):
        df = split[name]
        s = df[df["z"].abs() < 1]
        cnt, _, _ = np.histogram2d(s["x"], s["y"], bins=[e, e])
        sm, _, _ = np.histogram2d(s["x"], s["y"], bins=[e, e], weights=s["vR"])
        with np.errstate(invalid="ignore", divide="ignore"):
            mp = np.where(cnt >= 15, sm / cnt, np.nan)
        im = ax.pcolormesh(e, e, mp.T, cmap=CMAP_DIV, vmin=-60, vmax=60, rasterized=True)
        ax.plot(0, 0, marker="+", ms=12, color="k", mew=1.5, ls="none")
        t = np.radians(-26)
        ax.plot([-5 * np.cos(t), 5 * np.cos(t)], [-5 * np.sin(t), 5 * np.sin(t)], color="k", lw=0.8, ls="--", label="bar major axis, −26°")
        ax.set_xlim(e[0], e[-1]); ax.set_ylim(e[0], e[-1]); ax.set_aspect("equal")
        ax.set_xlabel("x (kpc)"); ax.set_ylabel("y (kpc)"); ax.legend(loc="lower left", fontsize=8)
        q = m2(df, 1, 4, nboot=100)
        ax.set_title(f"{name}, N {len(df):,}\nm = 2 at R 1–4: {q['amp']:.1f} ± {q['amp_err']:.1f} km/s, node {q['node']:+.0f}°", loc="left")
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label=r"mean $v_R$, |z| < 1 kpc (km/s)")
    fig.text(0.01, -0.02, "DR4 LA-LPV recipe sample with valid DR4 RVs, Magellanic Clouds removed; 0.5 kpc pixels with ≥ 15 stars. "
             "Against DR4 parallaxes the PL distances are +0.79 mag (amp < 0.02), +0.15 (0.02–0.05), +0.02 (0.05–0.15) too far (median).",
             fontsize=8, color=INK_2)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/lalpv_dr4_mean_vR_maps_by_g_amplitude")


if __name__ == "__main__":
    main()
