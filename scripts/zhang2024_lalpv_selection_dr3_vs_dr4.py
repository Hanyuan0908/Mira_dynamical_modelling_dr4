"""Repeat the LA-LPV (OSARG + LSP) selection of Zhang et al. 2024 (MNRAS 533, 3395, Sect. 2) on Gaia DR4 and compare the
distances with Gaia DR3.

Zhang et al. 2024 (DR3), reproduced from their published file data/osarg_zhang2024/gaia_dr3_lpv_withdist.fits
(107,845 rows, all already cut):
  2MASS ph_qual = AAA and gal_contam = 0; best_class_score > 0.8 (YSO cleaning); G amplitude (half peak-to-peak of the
  primary period's fundamental) < 0.15; primary period 1.6 < log P < 1.9 (OSARG, sequence B) or 2.4 < log P < 2.9 (LSP, D);
  W_JKs = Ks - 0.686 (J - Ks);
  M_JKs = -3.96 log P - 0.322 (OSARG) and -4.40 log P + 4.629 (LSP): the relation actually in the file (the paper's
  printed beta, 17.95, omits the ~0.2 mag Gaia offset it describes); sigma_M = sqrt((alpha sig_logP)^2 + (sig_alpha logP)^2
  + sig_beta^2) with (sig_alpha, sig_beta) = (0.04, 0.13) and (0.11, 0.23), matched to 0.5 per cent;
  sigma_M < 0.4 -> 45,819 stars (33,704 with a DR3 RV).
DR4, the same steps with: the DOMINANT period (largest G semi-amplitude among the up to three fundamentals; DR3's
  primary period is the highest Lomb-Scargle peak, so this is its closest analogue) and its G semi-amplitude and
  frequency error; --period first uses DR4's first period instead (ordered by the number of bands detecting it); 2MASS from our
  DR3-neighbour cross-match (scripts/fetch_dr4_lpv_2mass.py; ph_qual = AAA). NOT available in DR4 here: gal_contam (not
  in the cross-match) and best_class_score (no DR4 classifier table downloaded; score_lpv is a periodicity grade, not
  a class probability). Their effect is measured on DR3.
Checks:
  (1) counts per step, DR3 vs DR4; (2) DR3 vs DR4 period and sigma_M for the same stars;
  (3) LMC (r < 8 deg): W_JKs residual about the relation + 18.48 per log P bin (robust sd = scatter at fixed period);
  (4) Milky Way: PL distance vs DR4 parallax distance (parallax corrected by tentative_parallax_bias, subtracted as the
      DR4 data model says; parallax_over_error > 10, as the paper's validation), median ratio per distance bin, for the
      DR3 (paper) and DR4 PL distances of the same stars and of each full sample;
  (5) the paper's recalibration step redone with DR4 parallaxes (parallax_over_error > 20): offset of the OSARG and LSP
      relations.
Outputs: data/gaia_dr4_lalpv_zhang2024_selection.csv;
figures/gaia_dr4_lpv/lalpv_zhang2024_selection_dr3_vs_dr4_distances_lmc_and_parallax_validation.png;
figures/gaia_dr4_lpv/lalpv_zhang2024_dr4_pl_minus_parallax_distance_modulus_and_lmc_residual_by_amplitude.png
Run: python scripts/zhang2024_lalpv_selection_dr3_vs_dr4.py              (dominant period; the figure above)
     python scripts/zhang2024_lalpv_selection_dr3_vs_dr4.py --period first (figure name ends _first_period)
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from astropy.io import fits
from astropy.table import Table

from common import DATA_DIR, CMAP_SEQ, ACCENT, INK_2, BLUE_RAMP, set_style, savefig
from plot_dr4_lpv_lmc_period_magnitude import DR4_LPV_FILE, healpix12_position, gnomonic
from fetch_dr4_lpv_2mass import MERGED
from select_galactic_field_orich_miras_gaia_2mass import read_dr4_columns

DR3_FILE = DATA_DIR / "osarg_zhang2024" / "gaia_dr3_lpv_withdist.fits"
MIRA_SEL = Path.home() / "Dropbox/python_script/mira_lc/data/mira_sel"
DM_LMC = 18.48
SEQ = {"OSARG": dict(lo=1.6, hi=1.9, a=-3.96, b=-0.3219, sa=0.04, sb=0.13),
       "LSP": dict(lo=2.4, hi=2.9, a=-4.40, b=4.6291, sa=0.11, sb=0.23)}
AMP_MAX, SIG_MAX = 0.15, 0.4


def robust_sd(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x))) if len(x) > 2 else np.nan


def assign(df):
    """M_JKs and sigma_M from log P (column logp) and its error (sig_logp), per sequence; NaN outside the windows."""
    df["seq"] = ""
    df["M"] = np.nan
    df["sig_M"] = np.nan
    for name, q in SEQ.items():
        w = (df["logp"] > q["lo"]) & (df["logp"] < q["hi"])
        df.loc[w, "seq"] = name
        df.loc[w, "M"] = q["a"] * df.loc[w, "logp"] + q["b"]
        df.loc[w, "sig_M"] = np.sqrt((q["a"] * df.loc[w, "sig_logp"]) ** 2 + (q["sa"] * df.loc[w, "logp"]) ** 2 + q["sb"] ** 2)
    df["DM"] = df["W"] - df["M"]
    df["d_pl"] = 10 ** (df["DM"] / 5 - 2)
    return df


def load_dr3():
    t = Table.read(DR3_FILE)
    d = t[["source_id", "ra", "dec", "period", "period_error", "amplitude", "best_class_score", "Jmag", "Kmag", "W_JKs",
           "M_JKs_pred", "M_JKs_sigma", "luminosity_dist", "radial_velocity", "parallax", "parallax_error"]].to_pandas()
    d["logp"] = np.log10(d["period"])
    d["sig_logp"] = d["period_error"] / d["period"] / np.log(10)
    d["W"] = d["W_JKs"]
    d = assign(d)
    print(f"DR3 (Zhang+24 published file): {len(d):,} candidates; check of our relation: max |M - M_JKs_pred| "
          f"{np.nanmax(np.abs(d['M'] - d['M_JKs_pred'])):.2e}; sigma_M / M_JKs_sigma median {np.nanmedian(d['sig_M'] / d['M_JKs_sigma']):.4f}")
    print(f"  sigma_M < 0.4: {(d['M_JKs_sigma'] < SIG_MAX).sum():,}; with a DR3 RV: {((d['M_JKs_sigma'] < SIG_MAX) & np.isfinite(d['radial_velocity'])).sum():,}; "
          f"by sequence: {dict(d.loc[d['M_JKs_sigma'] < SIG_MAX, 'seq'].value_counts())}")
    return d


def load_dr4(period_choice="dominant"):
    with fits.open(DR4_LPV_FILE, memmap=True) as h:
        x = h[1].data
        nf = np.asarray(x["model_phot_num_frequencies"])
        sel = np.flatnonzero(nf > 0)
        sid = np.asarray(x["source_id"][sel]).astype(np.int64)
        fr = np.asarray(x["model_phot_frequency"][sel]).astype(np.float64)
        fe = np.asarray(x["model_phot_frequency_error"][sel]).astype(np.float64)
        am = np.asarray(x["model_g_amplitude"][sel]).astype(np.float64)
        chem = np.asarray(x["chemical_type"][sel]).astype(str)
        score = np.asarray(x["score_lpv"][sel]).astype(np.int64)
    # fundamentals sit at indices 0, 2, 4 (harmonics in between), as in select_galactic_field_orich_miras_gaia_2mass
    amf = np.where(np.isfinite(fr[:, 0::2]) & np.isfinite(am[:, 0::2]), am[:, 0::2], -np.inf)
    idom = np.argmax(amf, axis=1)
    k = 2 * idom if period_choice == "dominant" else np.zeros(len(fr), dtype=int)
    r = np.arange(len(fr))
    d = pd.DataFrame({"source_id": sid, "freq": fr[r, k], "freq_err": fe[r, k], "amp": am[r, k], "chemical_type": chem, "score_lpv": score})
    d["first_is_dominant"] = idom == 0
    print(f"DR4 period used: {period_choice}")
    d["period"] = 1 / d["freq"]
    d["logp"] = np.log10(d["period"])
    d["sig_logp"] = d["freq_err"] / d["freq"] / np.log(10)
    with fits.open(MERGED, memmap=True) as h:
        x = h[1].data
        tm = pd.DataFrame({"source_id": np.asarray(x["source_id"]).astype(np.int64),
                           "dr3_source_id": pd.array(np.asarray(x["dr3_source_id"]).astype(np.int64), dtype="Int64"),
                           "j_m": np.asarray(x["j_m"]).astype(np.float64), "ks_m": np.asarray(x["ks_m"]).astype(np.float64),
                           "ph_qual": np.char.decode(np.asarray(x["ph_qual"]).astype("S3"), "ascii") if np.asarray(x["ph_qual"]).dtype.kind == "S"
                           else np.asarray(x["ph_qual"]).astype(str)})
    n_dup = tm["source_id"].duplicated().sum()
    tm = tm.drop_duplicates("source_id")          # 215 DR4 LPVs have two DR3 neighbours with 2MASS: keep the first
    d = d.merge(tm, on="source_id", how="left")
    print(f"DR4: LPVs with a photometric model {len(d):,}; with 2MASS {d['j_m'].notna().sum():,} (duplicate 2MASS rows dropped: {n_dup})")
    d["W"] = d["ks_m"] - 0.686 * (d["j_m"] - d["ks_m"])
    d = assign(d)
    ra, dec = healpix12_position(d["source_id"].to_numpy())
    d["sep_lmc"] = gnomonic(ra, dec, 80.89, -69.76)[2]
    d["sep_smc"] = gnomonic(ra, dec, 13.19, -72.83)[2]
    return d


def cutflow_dr4(d):
    n0 = len(d)
    aaa = d["ph_qual"].astype(str) == "AAA"
    amp = d["amp"] < AMP_MAX
    win = d["seq"] != ""
    s = aaa & amp & win
    good = s & (d["sig_M"] < SIG_MAX)
    print(f"\nDR4 cut flow: LPVs with a photometric model {n0:,}; 2MASS AAA {aaa.sum():,}; + first-period G semi-amplitude < 0.15 "
          f"{(aaa & amp).sum():,}; + log P window {s.sum():,} (OSARG {np.sum(s & (d['seq'] == 'OSARG')):,}, LSP {np.sum(s & (d['seq'] == 'LSP')):,})")
    print(f"  + sigma_M < 0.4: {good.sum():,} (OSARG {np.sum(good & (d['seq'] == 'OSARG')):,}, LSP {np.sum(good & (d['seq'] == 'LSP')):,}); "
          f"first period = dominant fundamental for {100 * d.loc[good, 'first_is_dominant'].mean():.1f}%")
    print(f"  of the sigma_M < 0.4 sample: score_lpv distribution {dict(d.loc[good, 'score_lpv'].value_counts().sort_index())}; "
          f"chemical_type {dict(d.loc[good, 'chemical_type'].replace('', 'unclassified').value_counts())}")
    return s, good


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--period", choices=["dominant", "first"], default="dominant")
    args = ap.parse_args()
    d3 = load_dr3()
    d4 = load_dr4(args.period)
    cand4, good4 = cutflow_dr4(d4)

    # effect of the two DR3 cuts we cannot apply in DR4, measured on DR3 (DR3 LPV table + classifier + our 2MASS)
    lpv3 = pd.read_parquet(MIRA_SEL / "vari_long_period_variable.parquet", columns=["source_id", "frequency", "frequency_error", "amplitude"])
    cls3 = pd.read_parquet(MIRA_SEL / "vari_classifier_result_lpv.parquet", columns=["source_id", "best_class_score"])
    x3 = lpv3.merge(cls3, on="source_id", how="left").rename(columns={"source_id": "dr3_source_id"})
    x3 = x3[np.isfinite(x3["frequency"])].copy()
    t2 = d4.loc[d4["dr3_source_id"].notna(), ["dr3_source_id", "j_m", "ks_m", "ph_qual"]].drop_duplicates("dr3_source_id").copy()
    t2["dr3_source_id"] = t2["dr3_source_id"].astype(np.int64)
    x3 = x3.merge(t2, on="dr3_source_id", how="inner")
    x3["logp"] = np.log10(1 / x3["frequency"])
    x3["sig_logp"] = x3["frequency_error"] / x3["frequency"] / np.log(10)
    x3["W"] = x3["ks_m"] - 0.686 * (x3["j_m"] - x3["ks_m"])
    x3 = assign(x3)
    base = (x3["ph_qual"].astype(str) == "AAA") & (x3["amplitude"] < AMP_MAX) & (x3["seq"] != "")
    yso = base & (x3["best_class_score"] > 0.8)
    in_paper = x3["dr3_source_id"].isin(set(d3["source_id"]))
    print(f"\nDR3 re-run with OUR 2MASS (DR3 LPVs that are DR4 LPVs with 2MASS): AAA + amp < 0.15 + window: {base.sum():,}; "
          f"+ best_class_score > 0.8: {yso.sum():,} (the YSO cut removes {100 * (1 - yso.sum() / base.sum()):.1f}%)")
    print(f"  of these {yso.sum():,}, in the paper's file: {np.sum(yso & in_paper):,}; paper's file stars reachable through our "
          f"cross-match: {d3['source_id'].isin(set(x3['dr3_source_id'])).sum():,} of {len(d3):,}")
    print(f"  sigma_M < 0.4 in this re-run (+ YSO cut): {np.sum(yso & (x3['sig_M'] < SIG_MAX)):,}; paper 45,819")

    # (2) the same stars in DR3 and DR4
    c = d3.merge(d4[cand4][["dr3_source_id", "logp", "sig_logp", "sig_M", "d_pl", "seq", "amp"]].rename(
        columns={"logp": "logp4", "sig_logp": "sig_logp4", "sig_M": "sig_M4", "d_pl": "d_pl4", "seq": "seq4", "amp": "amp4"}),
        left_on="source_id", right_on="dr3_source_id", how="inner")
    dl = c["logp4"] - c["logp"]
    print(f"\nSame stars (paper file x DR4 candidates): {len(c):,}; |log P(DR4) - log P(DR3)| < 0.02: {100 * np.mean(np.abs(dl) < 0.02):.1f}%; "
          f"same sequence {100 * np.mean(c['seq4'] == c['seq']):.1f}%")
    print(f"  sigma_logP median DR3 {np.median(c['sig_logp']):.4f}, DR4 {np.median(c['sig_logp4']):.4f}; sigma_M median DR3 {np.median(c['M_JKs_sigma']):.3f}, "
          f"DR4 {np.median(c['sig_M4']):.3f}; sigma_M < 0.4: DR3 {np.mean(c['M_JKs_sigma'] < SIG_MAX) * 100:.1f}%, DR4 {np.mean(c['sig_M4'] < SIG_MAX) * 100:.1f}%")
    for name in ["OSARG", "LSP"]:
        a3, a4 = d3[d3["seq"] == name], d4[cand4 & (d4["seq"] == name)]
        print(f"  {name}: sigma_M median DR3 {a3['M_JKs_sigma'].median():.3f} (< 0.4: {100 * np.mean(a3['M_JKs_sigma'] < SIG_MAX):.1f}%) | "
              f"DR4 {a4['sig_M'].median():.3f} (< 0.4: {100 * np.mean(a4['sig_M'] < SIG_MAX):.1f}%); floor from the PL parameters "
              f"{np.sqrt((SEQ[name]['sa'] * (SEQ[name]['lo'] + SEQ[name]['hi']) / 2) ** 2 + SEQ[name]['sb'] ** 2):.3f}")

    # (3) LMC: scatter at fixed period
    sep_paper = gnomonic(d3["ra"].to_numpy(), d3["dec"].to_numpy(), 80.89, -69.76)[2]
    ra_x3, dec_x3 = healpix12_position(x3["dr3_source_id"].to_numpy())
    x3["sep_lmc"] = gnomonic(ra_x3, dec_x3, 80.89, -69.76)[2]
    # DR3 side = the DR3 re-run with OUR 2MASS (periods and amplitudes from DR3, YSO cut applied), so that only the
    # Gaia periods differ between DR3 and DR4
    L3 = x3[yso & (x3["sep_lmc"] < 8)].copy().rename(columns={"dr3_source_id": "source_id"})
    L4 = d4[cand4 & (d4["sep_lmc"] < 8)].copy()
    print(f"\nLMC (r < 8 deg) LA-LPV candidates (all cuts but sigma_M): DR3 re-run with our 2MASS {len(L3):,} | DR4 {len(L4):,} "
          f"(the paper's file has {np.sum(sep_paper < 8):,} stars within 8 deg of the LMC)")
    lmc_rows = []
    for name in ["OSARG", "LSP"]:
        q = SEQ[name]
        edges = np.arange(q["lo"], q["hi"] + 1e-9, 0.05)
        for lab, L in [("DR3", L3), ("DR4", L4)]:
            s = L[L["seq"] == name]
            res = s["W"] - (q["a"] * s["logp"] + q["b"] + DM_LMC)
            print(f"  {name} {lab}: N {len(s):,}; residual median {np.median(res):+.3f}, robust sd {robust_sd(res):.3f}")
            for lo, hi in zip(edges[:-1], edges[1:]):
                b = (s["logp"] >= lo) & (s["logp"] < hi)
                lmc_rows.append(dict(seq=name, rel=lab, lo=lo, hi=hi, N=int(b.sum()), median=np.median(res[b]) if b.sum() else np.nan,
                                     rsd=robust_sd(res[b])))
    lt = pd.DataFrame(lmc_rows)
    print("  robust sd per 0.05-dex bin (DR3 | DR4):")
    for name in ["OSARG", "LSP"]:
        a = lt[(lt["seq"] == name) & (lt["rel"] == "DR3")].reset_index(drop=True)
        b = lt[(lt["seq"] == name) & (lt["rel"] == "DR4")].reset_index(drop=True)
        print(f"    {name}: " + "; ".join(f"{r.lo:.2f}-{r.hi:.2f}: {r.rsd:.3f} [{r.N}] | {s_.rsd:.3f} [{s_.N}]" for r, s_ in zip(a.itertuples(), b.itertuples())))
    # same LMC stars in both
    Lc = L3.merge(L4[["dr3_source_id", "logp", "W", "seq"]].rename(columns={"logp": "logp4", "W": "W4", "seq": "seq4"}),
                  left_on="source_id", right_on="dr3_source_id", how="inner")
    for name in ["OSARG"]:
        q = SEQ[name]
        s = Lc[(Lc["seq"] == name) & (Lc["seq4"] == name)]
        r3 = s["W"] - (q["a"] * s["logp"] + q["b"] + DM_LMC)
        r4 = s["W4"] - (q["a"] * s["logp4"] + q["b"] + DM_LMC)
        print(f"  same LMC {name} stars in both (N {len(s):,}): robust sd DR3 periods {robust_sd(r3):.3f}, DR4 periods {robust_sd(r4):.3f} "
              f"(same 2MASS? W diff median {np.median(s['W4'] - s['W']):+.3f})")

    # (4) Milky Way: PL distance vs DR4 parallax distance
    ast = read_dr4_columns("gaiadr4_lpv_astrometry.fits", d4.loc[cand4, "source_id"].to_numpy(),
                           ["parallax", "parallax_error", "tentative_parallax_bias", "ruwe"])
    g4 = d4[cand4].merge(ast, on="source_id", how="left")
    g4["plx_c"] = g4["parallax"] - g4["tentative_parallax_bias"]
    g4 = g4[(g4["sep_lmc"] >= 12) & (g4["sep_smc"] >= 6)]
    # DR3 paper distances for the same stars, against the same DR4 parallaxes
    g4 = g4.merge(d3[["source_id", "luminosity_dist", "M_JKs_sigma"]].rename(columns={"source_id": "dr3_source_id", "luminosity_dist": "d_pl3",
                                                                                     "M_JKs_sigma": "sig_M3"}), on="dr3_source_id", how="left")
    chk = d3["luminosity_dist"] / d3["d_pl"]
    print(f"\nunit check: paper luminosity_dist / 10^(DM/5 - 2) median {np.nanmedian(chk):.4f}")
    print(f"\nMilky Way (outside the MCs) DR4 LA-LPV candidates: {len(g4):,}; DR4 parallax corrected by tentative_parallax_bias "
          f"(median {g4['tentative_parallax_bias'].median():+.4f} mas)")
    val_rows = []
    edges = np.array([0.3, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0])
    for lab, dcol, smask in [("DR4 PL, sigma_M < 0.4", "d_pl", g4["sig_M"] < SIG_MAX),
                             ("DR3 PL (paper), sigma_M < 0.4", "d_pl3", g4["sig_M3"] < SIG_MAX),
                             ("DR4 PL, same stars as DR3", "d_pl", (g4["sig_M3"] < SIG_MAX) & (g4["sig_M"] < SIG_MAX)),
                             ("DR3 PL, same stars as DR4", "d_pl3", (g4["sig_M3"] < SIG_MAX) & (g4["sig_M"] < SIG_MAX))]:
            for pc, pcol in [("corrected", "plx_c"), ("uncorrected", "parallax")]:
                s = g4[smask & (g4[pcol] / g4["parallax_error"] > 10) & (g4["seq"] == "OSARG")]
                dref = 1 / s[pcol]
                ratio = s[dcol] / dref
                row = dict(sample=lab, parallax=pc, N=len(s), med=np.median(ratio), rsd=robust_sd(np.log(ratio)))
                for lo, hi in zip(edges[:-1], edges[1:]):
                    b = (dref >= lo) & (dref < hi)
                    row[f"{lo}-{hi}"] = (np.median(ratio[b]), int(b.sum())) if b.sum() >= 10 else (np.nan, int(b.sum()))
                val_rows.append(row)
                print(f"  {lab}, parallax {pc}, OSARG, parallax_over_error > 10: N {len(s):,}; median d_PL / d_plx {row['med']:.3f}; "
                      f"robust sd of ln ratio {row['rsd']:.3f}; per d_plx bin " +
                      "; ".join(f"{k}: {v[0]:.3f} [{v[1]}]" for k, v in row.items() if "-" in k and isinstance(v, tuple)))
    # (4b) separate parallax noise from PL scatter: tighter parallax tiers; sd_PL ~ sqrt(sd_ln^2 - median(sig_plx/plx)^2)
    print("\nParallax tiers (corrected parallax, OSARG): robust sd of ln(d_PL/d_plx), median sigma_plx/plx, and the PL part")
    both = (g4["sig_M3"] < SIG_MAX) & (g4["sig_M"] < SIG_MAX)
    for poe in [10, 20, 50]:
        for lab, dcol, smask in [("DR4 PL, all DR4 candidates", "d_pl", g4["sig_M"] < SIG_MAX),
                                 ("DR3 PL, paper's sample", "d_pl3", both), ("DR4 PL, paper's sample", "d_pl", both)]:
            ss = g4[smask & (g4["plx_c"] / g4["parallax_error"] > poe) & (g4["seq"] == "OSARG")]
            lr = np.log(ss[dcol] * ss["plx_c"])
            fe_ = np.median(ss["parallax_error"] / ss["plx_c"])
            sd = robust_sd(lr)
            print(f"  poe > {poe}, {lab}: N {len(ss):,}; median ratio {np.exp(np.median(lr)):.3f}; sd {sd:.3f}; median sig_plx/plx {fe_:.3f}; "
                  f"PL part {np.sqrt(max(sd ** 2 - fe_ ** 2, 0)):.3f} (= {np.sqrt(max(sd ** 2 - fe_ ** 2, 0)) / 0.4605:.2f} mag)")
    cc = g4[both & (g4["seq"] == "OSARG")].merge(d3[["source_id", "logp"]].rename(columns={"source_id": "dr3_source_id", "logp": "logp3"}),
                                                  on="dr3_source_id", how="left")
    same_p = np.abs(cc["logp"] - cc["logp3"]) < 0.02
    print(f"  paper's OSARGs outside the MCs, also DR4 OSARG candidates: {len(cc):,}; DR4 period within 0.02 dex of DR3's: {100 * same_p.mean():.1f}%")
    poe10 = ((g4["plx_c"] / g4["parallax_error"] > 10) & (g4["seq"] == "OSARG") & (g4["sig_M"] < SIG_MAX)).to_numpy(bool)
    in_paper = g4["dr3_source_id"].isin(set(d3["source_id"])).fillna(False).to_numpy(bool)
    print("\nDR4 OSARG candidates with poe > 10 (corrected), split: median d_PL/d_plx, robust sd of ln ratio, % with d_plx < 1 kpc")
    splits = [("in the paper's file (any sigma_M)", in_paper), ("not in the paper's file", ~in_paper)]
    splits += [(f"score_lpv {k}", (g4["score_lpv"] == k).to_numpy()) for k in [1, 2, 3, 4]]
    splits += [(f"G semi-amplitude {lo}-{hi}", ((g4["amp"] >= lo) & (g4["amp"] < hi)).to_numpy()) for lo, hi in [(0, 0.02), (0.02, 0.05), (0.05, 0.1), (0.1, 0.15)]]
    for lab, msk in splits:
        ss = g4[poe10 & msk]
        lr = np.log(ss["d_pl"] * ss["plx_c"])
        print(f"  {lab}: N {len(ss):,}; median {np.exp(np.median(lr)):.3f}; sd {robust_sd(lr):.3f}; d_plx < 1 kpc {100 * np.mean(1 / ss['plx_c'] < 1):.1f}%")
    print("\nLMC DR4 OSARG-window candidates: residual median and robust sd by G semi-amplitude and score_lpv")
    L4o = L4[L4["seq"] == "OSARG"]
    res4 = L4o["W"] - (SEQ["OSARG"]["a"] * L4o["logp"] + SEQ["OSARG"]["b"] + DM_LMC)
    lsplits = [(f"amp {lo}-{hi}", (L4o["amp"] >= lo) & (L4o["amp"] < hi)) for lo, hi in [(0, 0.02), (0.02, 0.05), (0.05, 0.1), (0.1, 0.15)]]
    lsplits += [(f"score_lpv {k}", L4o["score_lpv"] == k) for k in [1, 2, 3, 4]]
    for lab, msk in lsplits:
        print(f"  {lab}: N {msk.sum():,}; median {np.median(res4[msk]):+.3f}; robust sd {robust_sd(res4[msk]):.3f}; "
              f"brighter than the relation by > 0.6 mag: {100 * np.mean(res4[msk] < -0.6):.0f}%")

    # (5) recalibrate the offset with DR4 parallaxes (paper: parallax_over_error > 20)
    print("\nRecalibration (paper's step) with DR4: offset = median(M_plx - M_relation), parallax_over_error > 20, outside the MCs:")
    for name in ["OSARG", "LSP"]:
        for pc, pcol in [("corrected", "plx_c"), ("uncorrected", "parallax")]:
            s = g4[(g4["seq"] == name) & (g4[pcol] / g4["parallax_error"] > 20) & (g4["amp"] < AMP_MAX)]
            Mplx = s["W"] + 5 * np.log10(s[pcol] / 100.0)
            off = Mplx - (SEQ[name]["a"] * s["logp"] + SEQ[name]["b"])
            print(f"  {name}, parallax {pc}: N {len(s):,}; offset median {np.median(off):+.3f} mag, robust sd {robust_sd(off):.3f}; "
                  f"RUWE < 1.4: N {np.sum(s['ruwe'] < 1.4):,}, offset {np.median(off[s['ruwe'] < 1.4]):+.3f}")
    out = DATA_DIR / ("gaia_dr4_lalpv_zhang2024_selection.csv" if args.period == "dominant" else "gaia_dr4_lalpv_zhang2024_selection_first_period.csv")
    keep = d4[cand4][["source_id", "dr3_source_id", "seq", "period", "logp", "sig_logp", "amp", "score_lpv", "chemical_type", "j_m", "ks_m",
                      "W", "M", "sig_M", "DM", "d_pl", "sep_lmc", "sep_smc"]]
    keep.to_csv(out, index=False)
    print(f"wrote {out} ({len(keep):,} candidates; sigma_M < 0.4: {np.sum(keep['sig_M'] < SIG_MAX):,})")

    # ---------------- figure ----------------
    set_style()
    fig, axs = plt.subplots(2, 3, figsize=(20.0, 12.0))
    ax = axs[0, 0]
    bins = np.arange(0.1, 1.5, 0.01)
    ax.hist(d3["M_JKs_sigma"], bins=bins, histtype="step", lw=1.6, color="k", label=f"DR3, Zhang+24 file ({len(d3):,})")
    ax.hist(d4.loc[cand4, "sig_M"], bins=bins, histtype="step", lw=1.6, color=ACCENT, label=f"DR4, same cuts ({cand4.sum():,})")
    ax.hist(c["M_JKs_sigma"], bins=bins, histtype="step", lw=1.0, ls="--", color="k", label=f"DR3, stars in both ({len(c):,})")
    ax.hist(c["sig_M4"], bins=bins, histtype="step", lw=1.0, ls="--", color=ACCENT, label="DR4, stars in both")
    ax.axvline(SIG_MAX, color=INK_2, lw=0.8, ls=":")
    ax.set_xlabel(r"$\sigma_M$ (mag)"); ax.set_ylabel("stars per 0.01 mag")
    ax.set_title(f"(a) distance-modulus error; σ_M < 0.4: DR3 {(d3['M_JKs_sigma'] < SIG_MAX).sum():,}, DR4 {good4.sum():,}", loc="left")
    ax.legend(loc="upper right", fontsize=8)
    ax = axs[0, 1]
    ax.scatter(c["logp"], c["logp4"], s=1, lw=0, color=BLUE_RAMP[5], alpha=0.3, rasterized=True)
    ax.plot([1.5, 3.0], [1.5, 3.0], color="k", lw=0.6)
    for k, ls in [(np.log10(2), ":"), (-np.log10(2), ":")]:
        ax.plot([1.5, 3.0], [1.5 + k, 3.0 + k], color=INK_2, lw=0.6, ls=ls)
    ax.set_xlim(1.5, 3.0); ax.set_ylim(1.5, 3.0); ax.set_aspect("equal")
    ax.set_xlabel("log P, DR3 primary period"); ax.set_ylabel(f"log P, DR4 {args.period} period")
    ax.set_title(f"(b) same stars: {100 * np.mean(np.abs(dl) < 0.02):.0f}% within 0.02 dex", loc="left")
    ax = axs[0, 2]
    for lab, L, col in [("DR3", L3, "k"), ("DR4", L4, ACCENT)]:
        ax.scatter(L["logp"], L["W"], s=2, lw=0, color=col, alpha=0.5, label=f"{lab} LMC LA-LPV candidates ({len(L):,})", rasterized=True)
    for name, q in SEQ.items():
        xl = np.linspace(q["lo"], q["hi"], 10)
        ax.plot(xl, q["a"] * xl + q["b"] + DM_LMC, color=BLUE_RAMP[5], lw=1.6)
    ax.set_xlim(1.5, 3.0); ax.set_ylim(14.5, 9.5)
    ax.set_xlabel("log P"); ax.set_ylabel(r"$W_{JK_s}$ (mag)")
    ax.set_title("(c) LMC (r < 8°): the selection and the Zhang+24 relation + 18.48", loc="left")
    ax.legend(loc="upper left", fontsize=8, markerscale=4)
    ax = axs[1, 0]
    for (name, lab), mk in zip([("OSARG", "DR3"), ("OSARG", "DR4"), ("LSP", "DR3"), ("LSP", "DR4")], ["o-", "o-", "s--", "s--"]):
        r = lt[(lt["seq"] == name) & (lt["rel"] == lab) & (lt["N"] >= 20)]
        ax.plot(0.5 * (r["lo"] + r["hi"]), r["rsd"], mk, color="k" if lab == "DR3" else ACCENT, label=f"{name} {lab}")
    ax.set_xlabel("log P"); ax.set_ylabel(r"robust σ of $W_{JK_s}$ at fixed period (mag)")
    ax.set_ylim(0, 0.6)
    ax.set_title("(d) LMC: scatter at fixed period (bins with ≥ 20 stars)", loc="left")
    ax.legend(loc="upper left", fontsize=8)
    ax = axs[1, 1]
    for row, col, ls in [(val_rows[0], ACCENT, "-"), (val_rows[2], "k", "-"), (val_rows[4], ACCENT, "--"), (val_rows[6], "k", "--")]:
        ks = [k for k in row if "-" in k and isinstance(row[k], tuple)]
        mids = [np.mean([float(v) for v in k.split("-")]) for k in ks]
        ax.plot(mids, [row[k][0] for k in ks], "o" + ls, color=col, label=f"{row['sample']} (N {row['N']:,})")
    ax.axhline(1, color=INK_2, lw=0.8); ax.axhspan(0.95, 1.05, color="#e8e7e3", zorder=0)
    ax.set_xlabel("DR4 parallax distance (kpc; parallax − tentative_parallax_bias)"); ax.set_ylabel("median d_PL / d_parallax")
    ax.set_ylim(0.8, 1.25)
    ax.set_title("(e) OSARGs, parallax_over_error > 10, outside the MCs", loc="left")
    ax.legend(loc="upper left", fontsize=8)
    ax = axs[2 - 1, 2]
    s = g4[(g4["sig_M"] < SIG_MAX) & (g4["plx_c"] / g4["parallax_error"] > 20)]
    Mplx = s["W"] + 5 * np.log10(s["plx_c"] / 100.0)
    h, xe, ye = np.histogram2d(s["logp"], Mplx, bins=[np.arange(1.5, 3.01, 0.01), np.arange(-9.5, -4.99, 0.05)])
    im = ax.pcolormesh(xe, ye, np.ma.masked_equal(h.T, 0), cmap=CMAP_SEQ, norm=LogNorm(vmin=1, vmax=max(h.max(), 2)), rasterized=True)
    for name, q in SEQ.items():
        xl = np.linspace(q["lo"], q["hi"], 10)
        ax.plot(xl, q["a"] * xl + q["b"], color=ACCENT, lw=1.6)
    ax.set_xlim(1.5, 3.0); ax.set_ylim(-5, -9.5)
    ax.set_xlabel(f"log P (DR4 {args.period} period)"); ax.set_ylabel(r"$M_{JK_s}$ from the DR4 parallax (corrected)")
    ax.set_title(f"(f) DR4 candidates with parallax_over_error > 20 and σ_M < 0.4: {len(s):,}", loc="left")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label="stars per bin")
    fig.text(0.01, -0.01, "Zhang et al. 2024 (MNRAS 533, 3395) LA-LPV selection: 2MASS AAA, G amplitude < 0.15, 1.6 < log P < 1.9 (OSARG) or 2.4 < log P < 2.9 (LSP), "
             f"their PL relations and σ_M recipe. DR4: {args.period} period; no gal_contam or best_class_score cut (not available).", fontsize=8, color=INK_2)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/lalpv_zhang2024_selection_dr3_vs_dr4_distances_lmc_and_parallax_validation"
            + ("" if args.period == "dominant" else "_first_period"))

    # ---------------- second figure: where the DR4-only stars fail, by G semi-amplitude ----------------
    out_mag = 0.6
    dr3_poe = (d3["parallax"] / d3["parallax_error"] > 10) & (d3["M_JKs_sigma"] < SIG_MAX) & (d3["seq"] == "OSARG")
    print(f"\nPaper's sigma_M < 0.4 OSARGs with DR3 parallax_over_error > 10 (DR3, uncorrected): {dr3_poe.sum():,} "
          f"(DR4 corrected parallax: see 'DR3 PL (paper), sigma_M < 0.4, parallax corrected' above)")
    mw = g4[(g4["plx_c"] / g4["parallax_error"] > 20) & (g4["seq"] == "OSARG") & (g4["sig_M"] < SIG_MAX)].copy()
    mw["dmu4"] = 5 * np.log10(mw["d_pl"] * mw["plx_c"])
    mw["dmu3"] = 5 * np.log10(mw["d_pl3"] * mw["plx_c"])
    inp = mw["dr3_source_id"].isin(set(d3.loc[d3["M_JKs_sigma"] < SIG_MAX, "source_id"])).fillna(False).to_numpy(bool)
    inany = mw["dr3_source_id"].isin(set(d3["source_id"])).fillna(False).to_numpy(bool)
    groups = [("paper's stars, DR3 period", mw.loc[inp, "dmu3"], "k", "-"),
              ("paper's stars, DR4 period", mw.loc[inp, "dmu4"], ACCENT, "--")]
    for (lo, hi), col in zip([(0, 0.02), (0.02, 0.05), (0.05, 0.15)], [BLUE_RAMP[2], BLUE_RAMP[4], BLUE_RAMP[6]]):
        m_ = ~inany & (mw["amp"] >= lo).to_numpy() & (mw["amp"] < hi).to_numpy()
        groups.append((f"DR4-only stars, G semi-amplitude {lo}-{hi}", mw.loc[m_, "dmu4"], col, "-"))
    print(f"MW OSARG window, DR4 corrected parallax_over_error > 20: mu_PL - mu_plx (mag); |.| > {out_mag} = outlier")
    for lab, v, _, _ in groups:
        print(f"  {lab}: N {len(v):,}; median {np.median(v):+.3f}; robust sd {robust_sd(v):.3f}; outliers {100 * np.mean(np.abs(v - np.median(v)) > out_mag):.1f}%")
    L4o = L4[L4["seq"] == "OSARG"]
    res4 = L4o["W"] - (SEQ["OSARG"]["a"] * L4o["logp"] + SEQ["OSARG"]["b"] + DM_LMC)
    set_style()
    fig, axs = plt.subplots(1, 2, figsize=(15.0, 5.8))
    bins = np.arange(-3, 3.01, 0.05)
    for lab, v, col, ls in groups:
        axs[0].hist(v, bins=bins, density=True, histtype="step", lw=1.6, color=col, ls=ls,
                    label=f"{lab} (N {len(v):,}; median {np.median(v):+.2f}, robust σ {robust_sd(v):.2f})")
    axs[0].axvline(0, color=INK_2, lw=0.6)
    axs[0].set_xlabel(r"$\mu_{PL} - \mu_{parallax}$ (mag); DR4 parallax − tentative_parallax_bias")
    axs[0].set_ylabel("density")
    axs[0].set_title("(a) Milky Way OSARG window, DR4 parallax_over_error > 20", loc="left")
    axs[0].legend(loc="upper left", fontsize=7)
    for (lo, hi), col in zip([(0, 0.02), (0.02, 0.05), (0.05, 0.1), (0.1, 0.15)], [BLUE_RAMP[2], BLUE_RAMP[4], BLUE_RAMP[6], ACCENT]):
        m_ = (L4o["amp"] >= lo) & (L4o["amp"] < hi)
        v = res4[m_]
        axs[1].hist(v, bins=bins, density=True, histtype="step", lw=1.6, color=col,
                    label=f"G semi-amplitude {lo}-{hi} (N {m_.sum():,}; median {np.median(v):+.2f}, robust σ {robust_sd(v):.2f})")
    axs[1].axvline(0, color=INK_2, lw=0.6)
    axs[1].set_xlabel(r"$W_{JK_s}$ − (Zhang+24 OSARG relation + 18.48) (mag); negative = brighter")
    axs[1].set_ylabel("density")
    axs[1].set_title(f"(b) LMC (r < 8°), DR4 candidates in the OSARG window", loc="left")
    axs[1].legend(loc="upper left", fontsize=7)
    fig.text(0.01, -0.02, f"DR4 {args.period} period; Zhang et al. 2024 cuts except best_class_score and gal_contam. 'Paper's stars': in the Zhang+24 "
             "file with σ_M < 0.4; 'DR4-only': not in that file at all.", fontsize=8, color=INK_2)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/lalpv_zhang2024_dr4_pl_minus_parallax_distance_modulus_and_lmc_residual_by_amplitude"
            + ("" if args.period == "dominant" else "_first_period"))


if __name__ == "__main__":
    main()
