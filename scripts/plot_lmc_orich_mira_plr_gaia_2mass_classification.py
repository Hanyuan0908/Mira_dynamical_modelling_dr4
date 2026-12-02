"""O-rich Mira period-luminosity relation in the LMC from Gaia DR4, with the C/O split of the Gaia-2MASS diagram
(Lebzelter et al. 2018, A&A 616, L13, Table A.1; the boundary drawn in the DR4 LPV paper, Fig. 17). No ZS23 cuts.

Gaia-2MASS diagram: Delta W = W_RP - W_K against Ks, with W_RP = G_RP - 1.3 (G_BP - G_RP) and W_K = Ks - 0.686 (J - Ks).
LMC boundaries (Lebzelter et al. 2018, Table A.1, apparent Ks):
    O-rich              Delta W <  0.7 + 0.15 (Ks - 10.8)^2
    C-rich              Delta W >= 0.7 + 0.15 (Ks - 10.8)^2;  extreme C-rich if Delta W > 1.7
Sample: LMC (r < 8 deg) DR4 LPVs with Delta G (dominant G semi-amplitude) >= --min-amp (default 0.3), 2MASS J and Ks quality A-C, DR4 mean
G_BP and G_RP (all_source_photometry, from the mira_lc download). Period = dominant fundamental (largest G amplitude).
Checks: against OGLE-III O/C (1 arcsec via 2MASS) and DR4 chemical_type.
PLR: Ks and the ZS23 Wesenheit W_KJK = Ks - 0.473 (J - Ks) (Zhang & Sanders 2023), with the ZS23 O-rich relation
M_KJK = -7.53 - 4.05 (log P - 2.3) [log P < 2.6], -8.75 - 6.99 (log P - 2.6) [log P >= 2.6] at DM_LMC = 18.477.

Figure: figures/gaia_dr4_lpv/lmc_orich_mira_period_luminosity_gaia_2mass_diagram_classification.png (Delta G >= 0.3);
        ..._classification_delta_g_<min-amp>.png for any other threshold
Run: python scripts/plot_lmc_orich_mira_plr_gaia_2mass_classification.py [--min-amp 0.2]
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from astropy.coordinates import SkyCoord
import astropy.units as u

from common import CMAP_SEQ, ACCENT, INK_2, INK_MUTED, BLUE_RAMP, set_style, savefig
from check_dr4_lpv_2mass_crossmatch_lmc import load_lmc_2mass
from compare_dr3_mira_cut_on_dr4_lmc import dr4_photometry
from diagnose_lmc_large_amplitude_pl_outliers import load_ogle

DM_LMC = 18.477


def boundary(ks):
    return 0.7 + 0.15 * (ks - 10.8) ** 2


def m_kjk_zs23(lgp):
    return np.where(lgp < 2.6, -7.53 - 4.05 * (lgp - 2.3), -8.75 - 6.99 * (lgp - 2.6))


def clipped_line(x, y, w0, x0=2.4, nsig=3.0):
    w = w0.copy()
    for _ in range(20):
        c = np.polyfit(x[w] - x0, y[w], 1)
        r = y - np.polyval(c, x - x0)
        sig = np.std(r[w])
        new = w0 & (np.abs(r) < nsig * sig)
        if np.array_equal(new, w):
            break
        w = new
    return c, sig, w


def robust_sd(r):
    return 1.4826 * np.median(np.abs(r - np.median(r)))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--min-amp", type=float, default=0.3, help="Delta G threshold (dominant G semi-amplitude, mag)")
    thr = ap.parse_args().min_amp
    m, complete = load_lmc_2mass()
    p = m[m["has_model"]].copy()
    p["logp"] = np.log10(p["period"])
    ph = dr4_photometry(set(p["source_id"]))
    p = p.merge(ph, on="source_id", how="left")
    q = p["ph_qual"].fillna("XXX")
    ok = (q.str[0].isin(list("ABC")) & q.str[2].isin(list("ABC")) & np.isfinite(p["j_m"]) & np.isfinite(p["ks_m"])
          & np.isfinite(p["phot_bp_mean_mag"]) & np.isfinite(p["phot_rp_mean_mag"]))
    big = p["amp_g_dom"] >= thr
    print(f"LMC LPVs with a period: {len(p):,}; Delta G >= {thr:g}: {big.sum():,}; of these with J, Ks (A-C), G_BP, G_RP: "
          f"{(big & ok).sum():,}")
    s = p[big & ok].copy()
    s["w_rp"] = s["phot_rp_mean_mag"] - 1.3 * (s["phot_bp_mean_mag"] - s["phot_rp_mean_mag"])
    s["w_k"] = s["ks_m"] - 0.686 * (s["j_m"] - s["ks_m"])
    s["dW"] = s["w_rp"] - s["w_k"]
    s["orich"] = s["dW"] < boundary(s["ks_m"])
    s["extreme_c"] = ~s["orich"] & (s["dW"] > 1.7)
    s["w_kjk"] = s["ks_m"] - 0.473 * (s["j_m"] - s["ks_m"])
    print(f"Gaia-2MASS (Lebzelter+2018): O-rich {s['orich'].sum():,}, C-rich {(~s['orich']).sum():,} "
          f"(extreme {s['extreme_c'].sum():,})")

    # checks: OGLE-III O/C and DR4 chemical_type
    o = load_ogle()
    c2 = SkyCoord(s["tmass_ra"].to_numpy() * u.deg, s["tmass_dec"].to_numpy() * u.deg)
    idx, d2d, _ = c2.match_to_catalog_sky(SkyCoord(o["ra"].to_numpy() * u.deg, o["dec"].to_numpy() * u.deg))
    mt = d2d.arcsec < 1.0
    s["ogle_sp"] = np.where(mt, o["ogle_sp"].to_numpy()[idx], None)
    s["ogle_type"] = np.where(mt, o["ogle_type"].to_numpy()[idx], None)
    g = s[s["ogle_sp"].notna()]
    print(f"OGLE-III matched: {len(g):,}")
    print(pd.crosstab(g["orich"].map({True: "Gaia-2MASS O", False: "Gaia-2MASS C"}), g["ogle_sp"].map(lambda v: f"OGLE {v}")))
    print(pd.crosstab(s["orich"].map({True: "Gaia-2MASS O", False: "Gaia-2MASS C"}),
                      s["chemical_type"].replace("", "unclassified").map(lambda v: f"DR4 {v}")))

    # PLR of the O-rich
    r = s[s["orich"]].copy()
    lp, ks = r["logp"].to_numpy(), r["ks_m"].to_numpy()
    c, sig, w = clipped_line(lp, ks, (lp >= 2.0) & (lp < 2.75))
    r["dks"] = ks - np.polyval(c, lp - 2.4)
    out = np.abs(r["dks"]) >= 3 * sig
    print(f"\nO-rich Delta G >= {thr:g}: {len(r):,}; log P 1/16/50/84/99: {np.percentile(lp, [1, 16, 50, 84, 99]).round(2)}")
    print(f"  Ks line (log P 2.0-2.75, 3-sigma clipped): Ks = {c[1]:.3f} + ({c[0]:.3f})(log P - 2.4), sigma {sig:.3f} "
          f"(kept {w.sum()} of {np.sum((lp >= 2.0) & (lp < 2.75))})")
    print(f"  outside +-3 sigma: {out.sum()} ({100 * out.mean():.1f}%); faint {np.sum(r['dks'] >= 3 * sig)}, "
          f"bright {np.sum(r['dks'] <= -3 * sig)}")
    cc = s[~s["orich"]]
    ccd = cc["ks_m"] - np.polyval(c, cc["logp"] - 2.4)
    print(f"  (for comparison, C-rich: {len(cc):,}; outside +-3 sigma of the O-rich line: {np.sum(np.abs(ccd) >= 3 * sig):,})")
    print(f"  OGLE types of the O-rich: {dict(r['ogle_type'].value_counts())} (not in OGLE-III: {r['ogle_type'].isna().sum()})")
    r["dw_zs23"] = r["w_kjk"] - (m_kjk_zs23(r["logp"]) + DM_LMC)
    print("  W_KJK residual about the ZS23 O-rich relation (DM 18.477): median / robust sd / N")
    for lo, hi in [(1.9, 2.2), (2.2, 2.4), (2.4, 2.6), (2.6, 2.8), (2.8, 3.4)]:
        b = r[(r["logp"] >= lo) & (r["logp"] < hi)]
        if len(b):
            print(f"    log P {lo}-{hi}: {b['dw_zs23'].median():+.3f} / {robust_sd(b['dw_zs23']):.3f} / {len(b)}")
    allw = r[(r["logp"] >= 1.9) & (r["logp"] < 3.0)]["dw_zs23"]
    print(f"    log P 1.9-3.0: median {allw.median():+.3f}, robust sd {robust_sd(allw):.3f}, N {len(allw)}; "
          f"|resid| > 1 mag: {np.sum(np.abs(allw) > 1)}")
    for lab, msk in [("OGLE Mira", r["ogle_type"] == "Mira"), ("OGLE SRV", r["ogle_type"] == "SRV")]:
        b = r[msk & (r["logp"] < 2.6)]
        if len(b):
            print(f"  {lab} O-rich-by-Gaia-2MASS, log P < 2.6: N {len(b)}, W_KJK resid median {b['dw_zs23'].median():+.3f}, "
                  f"robust sd {robust_sd(b['dw_zs23']):.3f}")

    if thr < 0.3:   # the stars this threshold adds, against those at Delta G >= 0.3
        print(f"  O-rich by Delta G slice (Ks line above; W_KJK about ZS23), log P 1.9-3.0:")
        for lo, hi in [(thr, 0.3), (0.3, 9.9)]:
            b = r[(r["amp_g_dom"] >= lo) & (r["amp_g_dom"] < hi)]
            bw = b[(b["logp"] >= 1.9) & (b["logp"] < 3.0)]["dw_zs23"]
            bk = b[(b["logp"] >= 2.0) & (b["logp"] < 2.75)]["dks"]
            print(f"    Delta G {lo:g}-{hi:g}: N {len(b):,}; log P median {b['logp'].median():.2f}; OGLE {dict(b['ogle_type'].value_counts())}"
                  f" (none {b['ogle_type'].isna().sum()}); Ks resid (log P 2.0-2.75) robust sd {robust_sd(bk):.3f}, outside 3 sigma "
                  f"{100 * np.mean(np.abs(bk) >= 3 * sig):.1f}%; W_KJK resid median {bw.median():+.3f}, robust sd {robust_sd(bw):.3f}")
            ball = b["dw_zs23"]
            print(f"      W_KJK resid about ZS23, all periods (N {len(ball):,}): |resid| < 0.75 (Mira sequence) "
                  f"{100 * np.mean(ball.abs() < 0.75):.1f}%; > +1.25 (fainter, sequence-D position) {100 * np.mean(ball > 1.25):.1f}%; "
                  f"< -1.0 (brighter, overtone sequences) {100 * np.mean(ball < -1.0):.1f}%; other {100 * np.mean((ball.abs() >= 0.75) & (ball <= 1.25) & (ball >= -1.0)):.1f}%")
        cs = s[~s["orich"]]
        print(f"  C-rich by Delta G slice: {thr:g}-0.3: {np.sum(cs['amp_g_dom'] < 0.3):,}; >= 0.3: {np.sum(cs['amp_g_dom'] >= 0.3):,}")

    # ---------------- figure ----------------
    set_style()
    fig, axs = plt.subplots(1, 3, figsize=(17.5, 5.6))
    ax = axs[0]
    allok = p[ok].copy()
    allok["dW"] = (allok["phot_rp_mean_mag"] - 1.3 * (allok["phot_bp_mean_mag"] - allok["phot_rp_mean_mag"])) - \
                  (allok["ks_m"] - 0.686 * (allok["j_m"] - allok["ks_m"]))
    xb, yb = np.arange(-0.5, 3.01, 0.02), np.arange(7.5, 14.01, 0.04)
    h, _, _ = np.histogram2d(allok["dW"], allok["ks_m"], bins=[xb, yb])
    im = ax.pcolormesh(xb, yb, np.ma.masked_equal(h.T, 0), cmap=CMAP_SEQ, norm=LogNorm(vmin=1, vmax=h.max()), rasterized=True,
                       alpha=0.6)
    ax.scatter(s.loc[s["orich"], "dW"], s.loc[s["orich"], "ks_m"], s=4, lw=0, color=BLUE_RAMP[5],
               label=f"ΔG ≥ {thr:g}, O-rich ({s['orich'].sum():,})")
    ax.scatter(s.loc[~s["orich"], "dW"], s.loc[~s["orich"], "ks_m"], s=4, lw=0, color=ACCENT,
               label=f"ΔG ≥ {thr:g}, C-rich ({(~s['orich']).sum():,})")
    kk = np.linspace(7.5, 14, 200)
    ax.plot(boundary(kk), kk, color="k", lw=1.4, label="0.7 + 0.15 (Ks − 10.8)²")
    kx = np.sqrt((1.7 - 0.7) / 0.15)          # extreme-C line only where it lies in the C-rich region
    ax.plot([1.7, 1.7], [10.8 - kx, 10.8 + kx], color="k", lw=0.8, ls="--")
    ax.text(1.75, 10.8 - kx + 0.35, "extreme C →", fontsize=8, color=INK_2)
    ax.set_xlim(-0.5, 3.0); ax.set_ylim(14, 7.5)
    ax.set_xlabel(r"$W_{RP,BP-RP} - W_{K_s,J-K_s}$ (mag)")
    ax.set_ylabel(r"2MASS $K_\mathrm{s}$ (mag)")
    ax.set_title(f"(a) Gaia–2MASS diagram (Lebzelter+2018 LMC boundary)\nbackground: all {len(allok):,} LMC LPVs with a period",
                 loc="left")
    ax.legend(loc="lower right", fontsize=8, markerscale=3, frameon=True, facecolor="white", edgecolor="none", framealpha=0.9)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label="all LPVs per bin")

    xl = np.linspace(1.5, 3.35, 200)
    for ax, ycol, lab, title in [(axs[1], "ks_m", r"2MASS $K_\mathrm{s}$ (single epoch)", "(b) O-rich Miras: period – Ks"),
                                 (axs[2], "w_kjk", r"$W_{KJK} = K_\mathrm{s} - 0.473 (J - K_\mathrm{s})$", "(c) O-rich Miras: period – W_KJK")]:
        ax.scatter(s.loc[~s["orich"], "logp"], s.loc[~s["orich"], ycol], s=3, lw=0, color="#d9d8d3",
                   label=f"C-rich, removed ({(~s['orich']).sum():,})")
        ax.scatter(r["logp"], r[ycol], s=4, lw=0, color=BLUE_RAMP[5], label=f"O-rich ({len(r):,})")
        if ycol == "ks_m":
            ax.plot(xl, np.polyval(c, xl - 2.4), color="k", lw=1.0, label=f"fit 2.0–2.75, σ = {sig:.2f}")
            ax.plot(xl, np.polyval(c, xl - 2.4) + 3 * sig, color="k", lw=0.7, ls="--")
            ax.plot(xl, np.polyval(c, xl - 2.4) - 3 * sig, color="k", lw=0.7, ls="--")
        else:
            ax.plot(xl, m_kjk_zs23(xl) + DM_LMC, color=ACCENT, lw=1.4, label="ZS23 O-rich relation + 18.477")
        ax.set_xlim(1.5, 3.35); ax.set_ylim(14, 7.5)
        ax.set_xlabel(r"$\log_{10}(P\,/\,\mathrm{d})$, dominant period")
        ax.set_ylabel(lab)
        ax.set_title(title, loc="left")
        ax.legend(loc="upper left", fontsize=8, markerscale=3)
    fig.text(0.01, -0.02, f"Gaia DR4 LPVs within 8° of the LMC centre with ΔG (dominant G semi-amplitude) ≥ {thr:g}, 2MASS J and Ks "
             "quality A–C and DR4 mean G_BP, G_RP. No ZS23 period–amplitude or period–colour cut.", fontsize=8, color=INK_2)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/lmc_orich_mira_period_luminosity_gaia_2mass_diagram_classification"
            + ("" if thr == 0.3 else f"_delta_g_{thr:g}"))


if __name__ == "__main__":
    main()
