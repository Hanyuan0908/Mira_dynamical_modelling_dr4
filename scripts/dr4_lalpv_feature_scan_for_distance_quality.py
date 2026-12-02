"""Which DR4 quantities separate LA-LPVs with good PL distances from bad ones? Step 1 of making the DR4 LA-LPV distances
at least as good as DR3's.

Feature table (written to data/gaia_dr4_lalpv_features_for_distance_quality.parquet, git-ignored): every DR4 LPV with a
G photometric model and 2MASS ph_qual = AAA: the three fundamental periods, their G semi-amplitudes and frequency errors,
score_lpv, chemical_type, model BP/RP, the variability summary (trimmed_range_mag_g_fov = the 5-95 % G range, DR3's
QR5 > 0.1 catalogue condition; num_selected_g_fov), DR4 astrometry, HEALPix position, DR3 best_class_score (DR3 LPV
classifier, where the DR3 counterpart is a DR3 LPV) and membership of the Zhang+24 file, OGLE-III LMC type (1 arcsec).
Recipe (as zhang2024_lalpv_selection_dr3_vs_dr4.py): dominant period in 1.6-1.9 (OSARG) or 2.4-2.9 (LSP), its G
semi-amplitude < 0.15, sigma_M < 0.4, the Zhang+24 relations.
Metric, Milky Way: delta_obs = ln(d_PL x parallax), parallax = DR4 parallax - tentative_parallax_bias; stars outside
  the MCs, RUWE < 1.4, PREDICTED parallax_over_error (1/d_PL)/sigma > 10 (no cut on the observed parallax). Reported:
  N, median, robust sd, f20 = fraction with |delta_obs| > ln 1.2, f50 = |delta_obs| > ln 1.5 (parallax noise adds
  <= ~10 %, the same for every row). Only the TUNING half (source_id // 7 even) is used here; the other half is held
  out for the final numbers (dr4_lalpv_improved_selection_and_pl_recalibration.py).
  Reference: the paper's final stars with their DR3 PL distance, same metric (both halves).
Metric, LMC (r < 8 deg, independent of the parallaxes): residual W_JKs - (relation + 18.48): N, median, robust sd,
  fraction more than 0.4 mag from the median.
Run: python scripts/dr4_lalpv_feature_scan_for_distance_quality.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.coordinates import SkyCoord
import astropy.units as u

from common import DATA_DIR
from plot_dr4_lpv_lmc_period_magnitude import DR4_LPV_FILE, healpix12_position, gnomonic
from fetch_dr4_lpv_2mass import MERGED
from select_galactic_field_orich_miras_gaia_2mass import read_dr4_columns
from zhang2024_lalpv_selection_dr3_vs_dr4 import MIRA_SEL, DR3_FILE, SEQ, SIG_MAX, AMP_MAX, DM_LMC
from diagnose_lmc_large_amplitude_pl_outliers import load_ogle

FEATURES = DATA_DIR / "gaia_dr4_lalpv_features_for_distance_quality.parquet"
L20, L50 = np.log(1.2), np.log(1.5)


def robust_sd(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x))) if len(x) > 2 else np.nan


def pl(logp, sig_logp):
    """Zhang+24 relation for whichever window log P falls in: (seq, M, sigma_M)."""
    seq = np.full(len(logp), "", dtype=object)
    M = np.full(len(logp), np.nan)
    sM = np.full(len(logp), np.nan)
    for name, q in SEQ.items():
        w = (logp > q["lo"]) & (logp < q["hi"])
        seq[w] = name
        M[w] = q["a"] * logp[w] + q["b"]
        sM[w] = np.sqrt((q["a"] * sig_logp[w]) ** 2 + (q["sa"] * logp[w]) ** 2 + q["sb"] ** 2)
    return seq, M, sM


def build():
    with fits.open(DR4_LPV_FILE, memmap=True) as h:
        x = h[1].data
        sel = np.flatnonzero(np.asarray(x["model_phot_num_frequencies"]) > 0)
        sid = np.asarray(x["source_id"][sel]).astype(np.int64)
        fr = np.asarray(x["model_phot_frequency"][sel]).astype(np.float64)[:, 0::2]
        fe = np.asarray(x["model_phot_frequency_error"][sel]).astype(np.float64)[:, 0::2]
        am = np.asarray(x["model_g_amplitude"][sel]).astype(np.float64)[:, 0::2]
        d = pd.DataFrame({"source_id": sid, "score_lpv": np.asarray(x["score_lpv"][sel]).astype(np.int64),
                          "chemical_type": np.asarray(x["chemical_type"][sel]).astype(str),
                          "model_bp": np.asarray(x["model_bp_mean_mag"][sel]).astype(np.float64),
                          "model_rp": np.asarray(x["model_rp_mean_mag"][sel]).astype(np.float64),
                          "model_g": np.asarray(x["model_g_mean_mag"][sel]).astype(np.float64)})
    for i in range(3):
        d[f"p{i}"] = 1 / fr[:, i]
        d[f"a{i}"] = am[:, i]
        d[f"slp{i}"] = fe[:, i] / fr[:, i] / np.log(10)
    d["n_per"] = np.isfinite(fr).sum(axis=1)
    amf = np.where(np.isfinite(fr) & np.isfinite(am), am, -np.inf)
    d["idom"] = np.argmax(amf, axis=1)
    with fits.open(MERGED, memmap=True) as h:
        x = h[1].data
        q = np.asarray(x["ph_qual"])
        q = np.char.decode(q.astype("S3"), "ascii") if q.dtype.kind == "S" else q.astype(str)
        tm = pd.DataFrame({"source_id": np.asarray(x["source_id"]).astype(np.int64), "dr3_source_id": np.asarray(x["dr3_source_id"]).astype(np.int64),
                           "j_m": np.asarray(x["j_m"]).astype(float), "ks_m": np.asarray(x["ks_m"]).astype(float), "ph_qual": q})
    tm = tm[tm["ph_qual"] == "AAA"].drop_duplicates("source_id")
    d = d.merge(tm, on="source_id", how="inner")
    print(f"DR4 LPVs with a G model and 2MASS AAA: {len(d):,}")
    ids = d["source_id"].to_numpy(np.int64)
    d = d.merge(read_dr4_columns("gaiadr4_lpv_vari_summary.fits", ids, ["trimmed_range_mag_g_fov", "num_selected_g_fov", "time_duration_g_fov"]),
                on="source_id", how="left")
    d = d.merge(read_dr4_columns("gaiadr4_lpv_astrometry.fits", ids, ["ra", "dec", "parallax", "parallax_error", "tentative_parallax_bias", "ruwe"]),
                on="source_id", how="left")
    ra, dec = healpix12_position(ids)
    d["sep_lmc"] = gnomonic(ra, dec, 80.89, -69.76)[2]
    d["sep_smc"] = gnomonic(ra, dec, 13.19, -72.83)[2]
    cls3 = pd.read_parquet(MIRA_SEL / "vari_classifier_result_lpv.parquet", columns=["source_id", "best_class_score"]).rename(
        columns={"source_id": "dr3_source_id", "best_class_score": "dr3_best_class_score"})
    d = d.merge(cls3, on="dr3_source_id", how="left")
    with fits.open(DR3_FILE, memmap=True) as h:
        x = h[1].data
        p3 = pd.DataFrame({"dr3_source_id": np.asarray(x["source_id"]).astype(np.int64), "sig_M3": np.asarray(x["M_JKs_sigma"]).astype(float),
                           "d_pl3": np.asarray(x["luminosity_dist"]).astype(float)})
    d = d.merge(p3, on="dr3_source_id", how="left")
    # OGLE-III LMC type, 1 arcsec, for stars near the LMC
    o = load_ogle()
    near = np.flatnonzero((d["sep_lmc"] < 9).to_numpy() & np.isfinite(d["ra"]).to_numpy())
    c1 = SkyCoord(d["ra"].to_numpy()[near] * u.deg, d["dec"].to_numpy()[near] * u.deg)
    c2 = SkyCoord(o["ra"].to_numpy() * u.deg, o["dec"].to_numpy() * u.deg)
    idx, sep, _ = c1.match_to_catalog_sky(c2)
    ok = sep.arcsec < 1.0
    d["ogle_type"] = None
    d.loc[d.index[near[ok]], "ogle_type"] = o["ogle_type"].to_numpy()[idx[ok]]
    print(f"  OGLE-III matches within 1 arcsec: {ok.sum():,}")
    d.to_parquet(FEATURES, index=False)
    print(f"wrote {FEATURES} ({len(d):,} rows)")
    return d


def derive(d, which="dominant"):
    """Recipe quantities for the chosen period (dominant or first)."""
    k = d["idom"].to_numpy() if which == "dominant" else np.zeros(len(d), int)
    r = np.arange(len(d))
    P = d[["p0", "p1", "p2"]].to_numpy()[r, k]
    A = d[["a0", "a1", "a2"]].to_numpy()[r, k]
    S = d[["slp0", "slp1", "slp2"]].to_numpy()[r, k]
    out = pd.DataFrame(index=d.index)
    out["logp"] = np.log10(P)
    out["amp"] = A
    out["seq"], out["M"], out["sig_M"] = pl(out["logp"].to_numpy(), S)
    out["W"] = d["ks_m"] - 0.686 * (d["j_m"] - d["ks_m"])
    out["d_pl"] = 10 ** ((out["W"] - out["M"]) / 5 - 2)
    return out


def mw_metrics(delta):
    delta = np.asarray(delta, float)
    if len(delta) < 30:
        return dict(N=len(delta), med=np.nan, rsd=np.nan, f20=np.nan, f50=np.nan)
    return dict(N=len(delta), med=np.median(delta), rsd=robust_sd(delta), f20=np.mean(np.abs(delta) > L20), f50=np.mean(np.abs(delta) > L50))


def lmc_metrics(res):
    res = np.asarray(res, float)
    if len(res) < 30:
        return dict(N=len(res), med=np.nan, rsd=np.nan, fo=np.nan)
    return dict(N=len(res), med=np.median(res), rsd=robust_sd(res), fo=np.mean(np.abs(res - np.median(res)) > 0.4))


def fmt_mw(m):
    return f"N {m['N']:6,}  med {m['med']:+.3f}  rsd {m['rsd']:.3f}  f20 {m['f20']:.3f}  f50 {m['f50']:.3f}"


def fmt_lmc(m):
    return f"N {m['N']:5,}  med {m['med']:+.2f}  rsd {m['rsd']:.2f}  f>0.4mag {m['fo']:.2f}"


def main():
    d = pd.read_parquet(FEATURES) if FEATURES.exists() else build()
    r = derive(d, "dominant")
    plx = d["parallax"] - d["tentative_parallax_bias"]
    base = (r["seq"] != "") & (r["amp"] < AMP_MAX) & (r["sig_M"] < SIG_MAX)
    field = (d["sep_lmc"] >= 12) & (d["sep_smc"] >= 6)
    tune = (d["source_id"] // 7) % 2 == 0
    val = base & field & (d["ruwe"] < 1.4) & np.isfinite(plx) & ((1 / r["d_pl"]) / d["parallax_error"] > 10)
    delta = np.log(r["d_pl"] * plx)
    lmc = base & (d["sep_lmc"] < 8)
    res_lmc = r["W"] - (r["M"] + DM_LMC)
    print(f"recipe stars: {base.sum():,}; outside the MCs {np.sum(base & field):,}; MW validation (predicted poe > 10, RUWE < 1.4) "
          f"{val.sum():,}, tuning half {np.sum(val & tune):,}; LMC (r < 8) {lmc.sum():,}")
    # reference: the paper's stars with their DR3 distance
    pv = (d["sig_M3"] < SIG_MAX) & field & (d["ruwe"] < 1.4) & np.isfinite(plx) & ((1 / d["d_pl3"]) / d["parallax_error"] > 10)
    ref = mw_metrics(np.log(d.loc[pv, "d_pl3"] * plx[pv]))
    print(f"\nREFERENCE, paper's final stars with their DR3 PL distance: {fmt_mw(ref)}")
    t = val & tune
    print(f"DR4 recipe, tuning half:                                 {fmt_mw(mw_metrics(delta[t]))}")
    for s in ["OSARG", "LSP"]:
        print(f"  {s}: MW {fmt_mw(mw_metrics(delta[t & (r['seq'] == s)]))} | LMC {fmt_lmc(lmc_metrics(res_lmc[lmc & (r['seq'] == s)]))}")

    def scan(label, col, edges=None, cats=None):
        print(f"\n--- {label} (MW tuning half | LMC), OSARG window then LSP window")
        for s in ["OSARG", "LSP"]:
            bins = [(f"{lo}-{hi}", (col >= lo) & (col < hi)) for lo, hi in zip(edges[:-1], edges[1:])] if edges is not None else \
                   [(str(c), col == c) for c in cats]
            for lab, m_ in bins:
                m_ = m_.fillna(False) if hasattr(m_, "fillna") else m_
                print(f"  {s} {lab:>14}: MW {fmt_mw(mw_metrics(delta[t & m_ & (r['seq'] == s)]))} | LMC {fmt_lmc(lmc_metrics(res_lmc[lmc & m_ & (r['seq'] == s)]))}")

    scan("G semi-amplitude of the dominant period", r["amp"], edges=[0, 0.01, 0.02, 0.03, 0.05, 0.07, 0.1, 0.15])
    scan("trimmed_range_mag_g_fov (5-95 % G range; DR3 SOS required > 0.1)", d["trimmed_range_mag_g_fov"],
         edges=[0, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.5, 5])
    scan("score_lpv", d["score_lpv"], cats=[1, 2, 3, 4])
    scan("number of published periods", d["n_per"], cats=[1, 2, 3])
    dr3cls = pd.Series(np.select([d["dr3_best_class_score"].isna(), d["dr3_best_class_score"] > 0.8], ["no DR3 LPV", "> 0.8"], "<= 0.8"), index=d.index)
    scan("DR3 best_class_score", dr3cls, cats=["no DR3 LPV", "<= 0.8", "> 0.8"])
    scan("J - Ks", d["j_m"] - d["ks_m"], edges=[0, 1.0, 1.1, 1.2, 1.3, 1.4, 1.6, 2.0, 5])
    dW = (d["model_rp"] - 1.3 * (d["model_bp"] - d["model_rp"])) - r["W"]
    scan("Gaia-2MASS Delta W (O-rich < 0.8)", dW, edges=[-3, -1.0, -0.8, -0.6, -0.4, 0.0, 0.8, 5])
    # amplitude of the second-largest fundamental relative to the dominant one, and the period ratio to it
    A = d[["a0", "a1", "a2"]].to_numpy()
    P = d[["p0", "p1", "p2"]].to_numpy()
    Am = np.where(np.isfinite(A), A, -np.inf)
    order = np.argsort(-Am, axis=1)
    i2 = order[:, 1]
    rr = np.arange(len(d))
    a2 = np.where(d["n_per"] >= 2, A[rr, i2], np.nan)
    ratio2 = np.where(d["n_per"] >= 2, P[rr, i2] / P[rr, d["idom"].to_numpy()], np.nan)
    scan("second-largest / dominant G amplitude (NaN = one period)", pd.Series(a2 / r["amp"], index=d.index), edges=[0, 0.25, 0.5, 0.75, 1.01])
    scan("period of the 2nd fundamental / dominant period", pd.Series(ratio2, index=d.index),
         edges=[0, 0.3, 0.6, 0.8, 0.95, 1.05, 1.3, 2.0, 4.0, 8.0, 20, 1e4])
    scan("num_selected_g_fov (G epochs)", d["num_selected_g_fov"], edges=[0, 60, 80, 100, 120, 150, 1000])
    scan("log P within the window", r["logp"], edges=[1.6, 1.65, 1.7, 1.75, 1.8, 1.85, 1.9, 2.4, 2.5, 2.6, 2.7, 2.8, 2.9])
    scan("DR4 chemical_type", d["chemical_type"].str.strip().replace("", "none"), cats=["O", "C", "none"])
    ot = d["ogle_type"].fillna("no OGLE match")
    print("\n--- LMC only: OGLE-III type of the DR4 recipe stars (r < 8 deg)")
    for s in ["OSARG", "LSP"]:
        for c in ["OSARG", "SRV", "Mira", "no OGLE match"]:
            m_ = lmc & (r["seq"] == s) & (ot == c)
            print(f"  {s} window, OGLE {c:>14}: LMC {fmt_lmc(lmc_metrics(res_lmc[m_]))}")


if __name__ == "__main__":
    main()
