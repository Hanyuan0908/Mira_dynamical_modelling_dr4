"""Scatter of the 2MASS Wesenheit index at fixed period for the LMC O-rich Miras of Gaia DR4 (Delta G >= 0.3, Gaia-2MASS
O-rich by the Lebzelter et al. 2018 boundary; the sample of plot_lmc_orich_mira_plr_gaia_2mass_classification.py), as
a measure of the distance uncertainty of a period-Wesenheit relation.

Indices: W_JKs = Ks - 0.686 (J - Ks) (Gaia LPV papers, Lebzelter et al. 2018) and W_KJK = Ks - 0.473 (J - Ks) (ZS23).
Single-epoch 2MASS J and Ks (quality A-C), dominant DR4 period.
Relation: continuous broken line in log P with the break at log P = 2.6 (as ZS23), fitted to 1.9 <= log P < 2.8 with
iterative 3-sigma clipping. Residuals about it, then per log P bin: N, median, robust sigma (1.4826 MAD), 3-sigma-clipped
std, and the fraction beyond 3 robust sigma. Distance error per star: sigma_d / d = ln(10) / 5 * sigma = 0.4605 sigma.
Checks: inner LMC (r < 3 deg) vs 3-8 deg (the LMC's inclination and depth add scatter); OGLE-III Miras vs SRVs.

Figure: figures/gaia_dr4_lpv/lmc_orich_mira_wesenheit_jks_scatter_at_fixed_period_delta_g_0.3.png
Run: python scripts/lmc_orich_mira_wesenheit_scatter_at_fixed_period.py [--min-amp 0.3]
"""
import argparse

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from astropy.coordinates import SkyCoord
import astropy.units as u

from common import ACCENT, INK_2, BLUE_RAMP, set_style, savefig
from check_dr4_lpv_2mass_crossmatch_lmc import load_lmc_2mass
from compare_dr3_mira_cut_on_dr4_lmc import dr4_photometry
from diagnose_lmc_large_amplitude_pl_outliers import load_ogle
from plot_dr4_lpv_lmc_period_magnitude import healpix12_position, gnomonic
from plot_lmc_orich_mira_plr_gaia_2mass_classification import boundary

LOGP_BREAK = 2.6
BINS = [1.9, 2.0, 2.1, 2.2, 2.3, 2.4, 2.5, 2.6, 2.7, 2.8, 3.0]


def lmc_orich_sample(thr):
    m, _ = load_lmc_2mass()
    p = m[m["has_model"]].copy()
    p["logp"] = np.log10(p["period"])
    p = p.merge(dr4_photometry(set(p["source_id"])), on="source_id", how="left")
    q = p["ph_qual"].fillna("XXX")
    ok = (q.str[0].isin(list("ABC")) & q.str[2].isin(list("ABC")) & np.isfinite(p["j_m"]) & np.isfinite(p["ks_m"])
          & np.isfinite(p["phot_bp_mean_mag"]) & np.isfinite(p["phot_rp_mean_mag"]))
    s = p[(p["amp_g_dom"] >= thr) & ok].copy()
    dw = (s["phot_rp_mean_mag"] - 1.3 * (s["phot_bp_mean_mag"] - s["phot_rp_mean_mag"])) - (s["ks_m"] - 0.686 * (s["j_m"] - s["ks_m"]))
    r = s[dw < boundary(s["ks_m"])].copy()
    ra, dec = healpix12_position(r["source_id"].to_numpy())
    r["sep_lmc"] = gnomonic(ra, dec, 80.89, -69.76)[2]
    o = load_ogle()
    idx, d2d, _ = SkyCoord(r["tmass_ra"].to_numpy() * u.deg, r["tmass_dec"].to_numpy() * u.deg).match_to_catalog_sky(
        SkyCoord(o["ra"].to_numpy() * u.deg, o["dec"].to_numpy() * u.deg))
    r["ogle_type"] = np.where(d2d.arcsec < 1.0, o["ogle_type"].to_numpy()[idx], None)
    print(f"LMC O-rich, Delta G >= {thr:g}: {len(r):,} (of {len(s):,} with J, Ks A-C and BP, RP)")
    return r


def broken_line(lp, a, b1, b2):
    return a + b1 * np.minimum(lp - LOGP_BREAK, 0) + b2 * np.maximum(lp - LOGP_BREAK, 0)


def fit_broken(lp, w, rng=(1.9, 2.8), nsig=3.0):
    sel0 = (lp >= rng[0]) & (lp < rng[1])
    sel = sel0.copy()
    for _ in range(30):
        X = np.column_stack([np.ones(sel.sum()), np.minimum(lp[sel] - LOGP_BREAK, 0), np.maximum(lp[sel] - LOGP_BREAK, 0)])
        c, *_ = np.linalg.lstsq(X, w[sel], rcond=None)
        res = w - broken_line(lp, *c)
        sig = np.std(res[sel])
        new = sel0 & (np.abs(res) < nsig * sig)
        if np.array_equal(new, sel):
            break
        sel = new
    return c, sig, sel


def robust_sd(x):
    x = np.asarray(x)
    return 1.4826 * np.median(np.abs(x - np.median(x))) if len(x) else np.nan


def clipped_sd(x, nsig=3.0):
    x = np.asarray(x)
    if len(x) < 3:
        return np.nan
    k = np.ones(len(x), bool)
    for _ in range(30):
        mu, sd = np.mean(x[k]), np.std(x[k])
        new = np.abs(x - mu) < nsig * sd
        if np.array_equal(new, k):
            break
        k = new
    return np.std(x[k])


def per_bin(lp, res, label):
    rows = []
    for lo, hi in zip(BINS[:-1], BINS[1:]):
        x = res[(lp >= lo) & (lp < hi)]
        rs = robust_sd(x)
        rows.append({"logP": f"{lo:.1f}-{hi:.1f}", "N": len(x), "median": np.median(x) if len(x) else np.nan,
                     "robust_sd": rs, "clipped_sd": clipped_sd(x),
                     "frac_beyond_3_robust_sd": np.mean(np.abs(x - np.median(x)) > 3 * rs) if len(x) else np.nan,
                     "dist_err_pct_robust": 100 * np.log(10) / 5 * rs})
    t = pd.DataFrame(rows)
    print(f"\n{label}")
    print(t.to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    return t


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--min-amp", type=float, default=0.3)
    thr = ap.parse_args().min_amp
    r = lmc_orich_sample(thr)
    lp = r["logp"].to_numpy()
    out = {}
    for name, coef in [("W_JKs", 0.686), ("W_KJK", 0.473)]:
        w = (r["ks_m"] - coef * (r["j_m"] - r["ks_m"])).to_numpy()
        c, sig, kept = fit_broken(lp, w)
        res = w - broken_line(lp, *c)
        r[f"res_{name}"] = res
        print(f"\n=== {name} = Ks - {coef} (J - Ks): fit 1.9 <= log P < 2.8, 3-sigma clipped (kept {kept.sum()} of "
              f"{np.sum((lp >= 1.9) & (lp < 2.8))}): {name} = {c[0]:.3f} + ({c[1]:.3f}) min(log P - 2.6, 0) + "
              f"({c[2]:.3f}) max(log P - 2.6, 0); clipped sigma {sig:.3f}; absolute (DM 18.477): {c[0] - 18.477:.3f} at log P 2.6")
        t = per_bin(lp, res, f"{name} residuals per log P bin (all O-rich)")
        inner = r["sep_lmc"].to_numpy() < 3
        rng = (lp >= 2.0) & (lp < 2.6)
        print(f"  log P 2.0-2.6 overall: N {rng.sum()}, robust sd {robust_sd(res[rng]):.3f}, clipped sd {clipped_sd(res[rng]):.3f}")
        for lab, msk in [("r < 3 deg", inner), ("r 3-8 deg", ~inner),
                         ("OGLE Mira", (r["ogle_type"] == "Mira").to_numpy()), ("OGLE SRV", (r["ogle_type"] == "SRV").to_numpy()),
                         ("not in OGLE-III", r["ogle_type"].isna().to_numpy())]:
            x = res[rng & msk]
            print(f"  log P 2.0-2.6, {lab}: N {len(x)}, median {np.median(x):+.3f}, robust sd {robust_sd(x):.3f}, clipped sd {clipped_sd(x):.3f}")
        out[name] = (c, sig, t)

    # ---------------- figure ----------------
    set_style()
    fig, axs = plt.subplots(2, 2, figsize=(14.0, 10.0), sharex=True, gridspec_kw={"height_ratios": [1.6, 1]})
    xl = np.linspace(1.7, 3.1, 300)
    for j, (name, coef) in enumerate([("W_JKs", 0.686), ("W_KJK", 0.473)]):
        c, sig, t = out[name]
        w = r["ks_m"] - coef * (r["j_m"] - r["ks_m"])
        ax = axs[0, j]
        ax.scatter(lp, w, s=4, lw=0, color=BLUE_RAMP[5], label=f"LMC O-rich, ΔG ≥ {thr:g} ({len(r):,})")
        ax.plot(xl, broken_line(xl, *c), color=ACCENT, lw=1.5, label="broken-line fit (1.9 ≤ log P < 2.8, break at 2.6)")
        ax.set_ylim(14, 7.5)
        ax.set_ylabel(f"{name} = Ks − {coef} (J − Ks)")
        ax.set_title(f"({'ab'[j]}) {name}: clipped σ {sig:.3f} mag about the fit", loc="left")
        ax.legend(loc="upper left", fontsize=8, markerscale=3)
        ax = axs[1, j]
        res = r[f"res_{name}"]
        ax.scatter(lp, res, s=3, lw=0, color="#b9b8b3")
        mids = [(lo + hi) / 2 for lo, hi in zip(BINS[:-1], BINS[1:])]
        ax.errorbar(mids, t["median"], yerr=t["robust_sd"], fmt="o", ms=5, color=BLUE_RAMP[6], capsize=3,
                    label="bin median ± robust σ")
        for xm, rs, n in zip(mids, t["robust_sd"], t["N"]):
            if n >= 10:
                ax.text(xm, -1.35, f"{rs:.2f}", ha="center", fontsize=8, color=INK_2)
        ax.axhline(0, color="k", lw=0.8)
        ax.set_ylim(1.5, -1.5)
        ax.set_xlim(1.8, 3.05)
        ax.set_xlabel(r"$\log_{10}(P\,/\,\mathrm{d})$, dominant period")
        ax.set_ylabel(f"{name} residual (mag)")
        ax.set_title(f"({'cd'[j]}) residuals; numbers: robust σ per bin (N ≥ 10)", loc="left")
        ax.legend(loc="lower left", fontsize=8)
    fig.text(0.01, -0.01, "Gaia DR4 LMC LPVs (r < 8°), ΔG ≥ 0.3, Gaia–2MASS O-rich (Lebzelter+2018 boundary), single-epoch 2MASS J and Ks "
             "(quality A–C). Distance error per star = 0.4605 × σ.", fontsize=8, color=INK_2)
    fig.tight_layout()
    savefig(fig, f"gaia_dr4_lpv/lmc_orich_mira_wesenheit_jks_scatter_at_fixed_period_delta_g_{thr:g}")


if __name__ == "__main__":
    main()
