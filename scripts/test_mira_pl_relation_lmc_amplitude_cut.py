"""Does the amplitude cut of the LMC PLR calibration (Delta G >= 0.43) match the amplitudes of the Milky Way Miras we analyse, and would a
Delta G >= 0.35 calibration change the distances? (user, 2026-12-11: "So the sample we used for analysis (including the dynamical modelling)
only used Mira with delta G>0.45 right? Did we used all >0.35 sample? If so, we should fit the PLR with delta G>0.35 instead of 0,45 no?")

Facts checked in the code before this script: the Milky Way sample (make_final_mira_6d_catalogue: in_galactic_6d_sample; the modelling uses
its log P <= 2.6 part) has NO DR4 amplitude cut; its amplitude selection is the DR3 target selection (mira_lc dr4_target_list.py, VARIANT xp035:
DR3 LPV `amplitude` > 0.35). Delta G = amp_g_dom = the DR4 model G semi-amplitude of the dominant fundamental (the RV release's amp_g is
exactly 2 x amp_g_dom, its peak-to-peak).

Printed:
  1. Milky Way: DR4 Delta G of the Galactic 6D sample (all, log P <= 2.6): shares below 0.30, 0.30-0.35, 0.35-0.43, >= 0.43; median; and the
     DR3 amplitude of the same stars against DR4 Delta G (the selection was made on DR3).
  2. LMC: the Sanders (2023) model fitted in W = Ks - 0.686 (J - Ks) for Delta G >= 0.30, 0.35, 0.43 (adopted), 0.50 (calibrate_mira_pl_relation
     _lmc_dr4.load / fit, DM 18.477): N, coefficients, scatter, outlier fraction, median Delta G; bootstrap errors (N_BOOT) for 0.35.
  3. LMC stars with 0.35 <= Delta G < 0.43 against the adopted relation: N, median residual, robust sd, by log P.
  4. The distance change for the Milky Way sample if the 0.35 (or 0.30) fit replaced the adopted one: delta mu = M_new - M_adopted at each star's
     log P, as a distance ratio.
  5. The LMC residual about the adopted relation by Delta G (0.30-0.43, 0.43-0.6, 0.6-0.8, 0.8-1.0, >= 1.0) at log P < 2.6, and the Delta G
     shares of the Milky Way modelling sample against the LMC calibration sample.
Run: python scripts/test_mira_pl_relation_lmc_amplitude_cut.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

from common import DATA_DIR
from calibrate_mira_pl_relation_lmc_dr4 import load as load_lmc, fit, KEYS, DM_LMC
from make_final_mira_6d_catalogue import REL

CAT = DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation.csv"
TARGETS = Path.home() / "Library/CloudStorage/Dropbox/python_script/mira_lc/data/dr4_prep/targets.csv"
E = 0.686
N_BOOT = 50
RNG = np.random.default_rng(11)


def mean_mag(p, lp):
    return np.where(lp <= 2.6, p["a"] + p["b"] * (lp - 2.3), p["a"] + 0.3 * p["b"] + p["c"] * (lp - 2.6))


def robust_sd(x):
    x = np.asarray(x, float)
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def lmc_arrays(min_amp):
    s = load_lmc(min_amp)
    W = (s["ks_m"] - E * (s["j_m"] - s["ks_m"])).to_numpy()
    eW = np.sqrt(((1 + E) * s["ks_msigcom"].fillna(0.03)) ** 2 + (E * s["j_msigcom"].fillna(0.03)) ** 2).to_numpy()
    return s, s["logp"].to_numpy(), W - DM_LMC, eW


def main():
    c = pd.read_csv(CAT, usecols=["source_id", "amp_g_dom", "logp", "in_galactic_6d_sample"], low_memory=False)
    g = c[c["in_galactic_6d_sample"].astype(bool)]
    print("1. Milky Way Galactic 6D sample, DR4 Delta G (semi-amplitude of the dominant fundamental):")
    for lab, q in [("all", g), ("log P <= 2.6 (modelling)", g[g["logp"] <= 2.6])]:
        a = q["amp_g_dom"].to_numpy()
        f = np.isfinite(a)
        print(f"   {lab}: N {len(q):,} ({f.sum():,} with Delta G); < 0.30 {np.mean(a[f] < 0.30):.3f}, 0.30-0.35 {np.mean((a[f] >= 0.30) & (a[f] < 0.35)):.3f}, "
              f"0.35-0.43 {np.mean((a[f] >= 0.35) & (a[f] < 0.43)):.3f}, >= 0.43 {np.mean(a[f] >= 0.43):.3f}; median {np.median(a[f]):.3f}")
    t = pd.read_csv(TARGETS, usecols=["source_id", "amplitude", "in_xp035"])
    j = g.merge(t, on="source_id", how="inner")
    j = j[np.isfinite(j["amplitude"]) & np.isfinite(j["amp_g_dom"])]
    r = j["amp_g_dom"] / j["amplitude"]
    print(f"   DR3 amplitude of the same stars (targets.csv, {len(j):,} matched by DR3 source_id): DR3 > 0.35 {np.mean(j['amplitude'] > 0.35):.3f}; "
          f"DR4 Delta G / DR3 amplitude percentiles 16/50/84 {np.percentile(r, [16, 50, 84]).round(3)}; "
          f"of DR3 > 0.35, DR4 Delta G < 0.35 {np.mean(j.loc[j['amplitude'] > 0.35, 'amp_g_dom'] < 0.35):.3f}, < 0.43 {np.mean(j.loc[j['amplitude'] > 0.35, 'amp_g_dom'] < 0.43):.3f}")

    print("\n2. LMC fits in W = Ks - 0.686 (J - Ks) (Sanders 2023 model, DM 18.477):")
    fits = {}
    for amin in [0.30, 0.35, 0.43, 0.50]:
        s, lp, M, eW = lmc_arrays(amin)
        tt, _ = fit(lp, M, eW)
        p = dict(zip(KEYS, tt))
        fits[amin] = p
        print(f"   Delta G >= {amin:.2f}: N {len(lp):4d}, median Delta G {np.median(s['amp_g_dom']):.2f}; a {p['a']:+.3f}, b {p['b']:+.3f}, c {p['c']:+.3f}, "
              f"sigma_2.3 {np.exp(p['lns']):.3f}, m- {p['msm']:.3f}, m+ {p['msp']:.3f}, outliers {1 / (1 + np.exp(-p['lf'])):.3f}")
    s, lp, M, eW = lmc_arrays(0.35)
    bs = []
    for _ in range(N_BOOT):
        i = RNG.integers(0, len(lp), len(lp))
        bs.append(fit(lp[i], M[i], eW[i], start=np.array([fits[0.35][k] for k in KEYS]))[0])
    bs = np.array(bs)
    print(f"   bootstrap sd ({N_BOOT}) of the 0.35 fit: a {bs[:, 0].std():.3f}, b {bs[:, 1].std():.3f}, c {bs[:, 2].std():.3f} "
          f"(adopted 0.43 fit, 100 bootstraps: a 0.009, b 0.073, c 0.383)")
    adopted = {k: REL["lmc686"][k] for k in ["a", "b", "c"]}
    for amin in [0.30, 0.35, 0.50]:
        d = [float(mean_mag(fits[amin], x) - mean_mag(adopted, x)) for x in [2.0, 2.2, 2.4, 2.6, 2.8]]
        print(f"   M(Delta G >= {amin:.2f}) - M(adopted) at log P 2.0 / 2.2 / 2.4 / 2.6 / 2.8: " + " / ".join(f"{v:+.3f}" for v in d) + " mag")

    print("\n3. LMC stars with 0.35 <= Delta G < 0.43 about the adopted relation:")
    m = s["amp_g_dom"].to_numpy() < 0.43
    res = M - mean_mag(adopted, lp)
    print(f"   N {m.sum()}: median residual {np.median(res[m]):+.3f}, robust sd {robust_sd(res[m]):.3f} "
          f"(stars >= 0.43: N {(~m).sum()}, median {np.median(res[~m]):+.3f}, robust sd {robust_sd(res[~m]):.3f})")
    for lo, hi in [(1.9, 2.3), (2.3, 2.6), (2.6, 3.0)]:
        k = m & (lp >= lo) & (lp < hi)
        k2 = ~m & (lp >= lo) & (lp < hi)
        if k.sum() >= 5:
            print(f"   log P {lo}-{hi}: 0.35-0.43 N {k.sum():3d}, median {np.median(res[k]):+.3f}, robust sd {robust_sd(res[k]):.3f} | "
                  f">= 0.43 N {k2.sum():3d}, median {np.median(res[k2]):+.3f}, robust sd {robust_sd(res[k2]):.3f}")

    print("\n4. Milky Way distance change if the fit replaced the adopted one (ratio d_new / d_adopted = 10^(-delta M / 5)):")
    for amin in [0.30, 0.35]:
        for lab, q in [("all", g), ("log P <= 2.6", g[g["logp"] <= 2.6])]:
            x = q["logp"].to_numpy()
            x = x[np.isfinite(x)]
            dM = mean_mag(fits[amin], x) - mean_mag(adopted, x)
            ratio = 10 ** (-dM / 5)
            print(f"   Delta G >= {amin:.2f}, {lab}: median ratio {np.median(ratio):.4f}, 5-95% {np.percentile(ratio, 5):.4f}-{np.percentile(ratio, 95):.4f}")

    print("\n5. Does the LMC residual depend on amplitude? (the Milky Way sample's median Delta G is ~1.0, the LMC calibration's 0.66):")
    s3, lp3, M3, _ = lmc_arrays(0.30)
    res3 = M3 - mean_mag(adopted, lp3)
    amp3 = s3["amp_g_dom"].to_numpy()
    for lo, hi in [(1.9, 2.6), (1.9, 2.3), (2.3, 2.6)]:
        row = []
        for a0, a1 in [(0.30, 0.43), (0.43, 0.6), (0.6, 0.8), (0.8, 1.0), (1.0, 9.0)]:
            k = (lp3 >= lo) & (lp3 < hi) & (amp3 >= a0) & (amp3 < a1)
            row.append(f"{a0}-{a1 if a1 < 9 else 'up'}: {np.median(res3[k]):+.3f} +- {1.2533 * robust_sd(res3[k]) / np.sqrt(max(k.sum(), 1)):.3f} [{k.sum()}]")
        print(f"   log P {lo}-{hi}, median residual (+- error) [N] by Delta G: " + "; ".join(row))
    for lab, q in [("Milky Way 6D, log P <= 2.6", g[g["logp"] <= 2.6]), ("LMC calibration (>= 0.43)", s3[s3["amp_g_dom"] >= 0.43])]:
        a = q["amp_g_dom"].to_numpy()
        a = a[np.isfinite(a)]
        print(f"   Delta G shares in {lab}: 0.43-0.6 {np.mean((a >= 0.43) & (a < 0.6)):.2f}, 0.6-0.8 {np.mean((a >= 0.6) & (a < 0.8)):.2f}, "
              f"0.8-1.0 {np.mean((a >= 0.8) & (a < 1.0)):.2f}, >= 1.0 {np.mean(a >= 1.0):.2f}")


if __name__ == "__main__":
    main()
