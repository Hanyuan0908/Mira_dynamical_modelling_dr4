"""The DR3 Mira catalogue's selection cuts applied to the Gaia DR4 LPVs in the LMC, against the plain Delta G >= 0.3 cut,
and the resulting period - Ks relation.

DR3 catalogue (data/gaia_dr3_lpv_mira.csv, 55,074 O-rich Miras; cuts as documented in mira_lc/README.md and verified on
the file 2026-12-02: none of its stars fails any of them):
  1. 80 <= P <= 1000 d                               (file: 80.0-813.3 d)
  2. DR3 `amplitude` (G semi-amplitude) >= 0.35       (file min 0.3501)
  3. amplitude > 1.2 log10 P - 2.22                   (period-dependent floor; 0 failures in the file)
  4. BP - RP > 7 log10 P - 13.20                       (0 failures)
  5. O-rich: XP class not C                            (C_or_O = O for all)
  6. 2MASS J and Ks present                            (all)
  7. DR3 best_class_score > 0.8                        (file min 0.800005)
DR4 analogues used here: dominant period and its G semi-amplitude (Delta G, the user's definition), DR4 mean-flux
BP - RP from all_source_photometry (mira_lc download 11_lpv_photometry_flags; model BP - RP where that is missing),
DR4 chemical_type != 'C', 2MASS J and Ks from scripts/fetch_dr4_lpv_2mass.py, and for cut 7 the DR3 classifier score of
the DR3 counterpart (mira_lc/data/mira_sel/vari_classifier_result_lpv.parquet; DR4's classifier is not downloaded).
Also compares DR3 amplitude with DR4 Delta G star by star (DR3 LPV table mira_lc/data/mira_sel/vari_long_period_variable.parquet).

Figure: figures/gaia_dr4_lpv/lmc_lpv_dr3_mira_catalogue_cut_vs_G_semi_amplitude_0.3_period_luminosity.png
Run: python scripts/compare_dr3_mira_cut_on_dr4_lmc.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

from common import CMAP_SEQ, ACCENT, INK_2, INK_MUTED, BLUE_RAMP, DATA_DIR, set_style, savefig
from check_dr4_lpv_2mass_crossmatch_lmc import load_lmc_2mass

MIRA_LC = Path.home() / "Dropbox/python_script/mira_lc/data"
# DR4 all-source photometry of every LPV (mira_lc download; its CSV chunks were merged into this FITS on 2026-12-02 14:48)
PHOT_FITS = Path.home() / "Desktop/PhD_projects/spectroscopic_catalogues/GaiaDR4/gaiadr4_lpv_photometry_flags.fits"
DR3_LPV = MIRA_LC / "mira_sel/vari_long_period_variable.parquet"
DR3_CLS = MIRA_LC / "mira_sel/vari_classifier_result_lpv.parquet"


def dr4_photometry(source_ids, columns=("phot_bp_mean_mag", "phot_rp_mean_mag")):
    """DR4 all-source photometry columns for these LPV source_ids (DataFrame with source_id)."""
    from astropy.io import fits
    import numpy as np
    with fits.open(PHOT_FITS, memmap=True) as h:
        d = h[1].data
        sid = np.asarray(d["source_id"]).astype(np.int64)
        w = np.flatnonzero(np.isin(sid, np.fromiter(source_ids, dtype=np.int64)))
        out = pd.DataFrame({"source_id": sid[w]})
        for c in columns:
            out[c] = np.asarray(d[c][w]).astype(np.float64)
    return out


def dr4_mean_bp_rp(source_ids):
    return dr4_photometry(source_ids, ["bp_rp"]).set_index("source_id")["bp_rp"]


def main():
    m, complete = load_lmc_2mass()
    p = m[m["has_model"]].copy()
    p["logp"] = np.log10(p["period"])

    # colours: DR4 mean-flux BP-RP where downloaded, model BP-RP otherwise
    bprp = dr4_mean_bp_rp(set(p["source_id"]))
    p["bp_rp_dr4"] = p["source_id"].map(bprp)
    both = np.isfinite(p["bp_rp_dr4"]) & np.isfinite(p["model_bp_rp"])
    dcol = (p.loc[both, "model_bp_rp"] - p.loc[both, "bp_rp_dr4"])
    print(f"  model minus mean-flux BP-RP on {both.sum():,} stars: median {dcol.median():+.3f}, "
          f"16-84% {np.percentile(dcol, 16):+.3f} / {np.percentile(dcol, 84):+.3f}")
    big = both & (p["amp_g_dom"] >= 0.3)
    print(f"    for Delta G >= 0.3 ({big.sum():,}): median {(p.loc[big, 'model_bp_rp'] - p.loc[big, 'bp_rp_dr4']).median():+.3f}")
    p["bp_rp"] = p["bp_rp_dr4"].where(np.isfinite(p["bp_rp_dr4"]), p["model_bp_rp"])
    print(f"  BP-RP source: mean-flux {np.isfinite(p['bp_rp_dr4']).sum():,}, model {(~np.isfinite(p['bp_rp_dr4'])).sum():,}")

    # DR3 counterpart quantities
    ids3 = set(p["dr3_source_id"].dropna().astype(np.int64))
    d3 = pd.read_parquet(DR3_LPV, columns=["source_id", "frequency", "amplitude"])
    d3 = d3[d3["source_id"].isin(ids3)].set_index("source_id")
    cl = pd.read_parquet(DR3_CLS, columns=["source_id", "best_class_score"])
    cl = cl[cl["source_id"].isin(ids3)].set_index("source_id")["best_class_score"]
    key = p["dr3_source_id"].astype("Int64")
    p["amp_dr3"] = key.map(d3["amplitude"]).astype(float)
    p["p_dr3"] = 1.0 / key.map(d3["frequency"]).astype(float)
    p["best_class_score_dr3"] = key.map(cl).astype(float)

    # ---- DR3 amplitude vs DR4 Delta G, same stars
    both = np.isfinite(p["amp_dr3"]) & np.isfinite(p["amp_g_dom"])
    print(f"\nDR3 amplitude vs DR4 Delta G: {both.sum():,} LMC LPVs have both "
          f"(DR3 counterpart with a DR3 amplitude: {np.isfinite(p['amp_dr3']).sum():,}; with a DR3 period: "
          f"{np.isfinite(p['p_dr3']).sum():,})")
    b = p[both]
    for lo, hi in [(0.2, 0.3), (0.3, 0.4), (0.4, 0.6), (0.6, 1.0), (1.0, 3.0)]:
        s = (b["amp_dr3"] >= lo) & (b["amp_dr3"] < hi)
        r = b.loc[s, "amp_g_dom"] / b.loc[s, "amp_dr3"]
        print(f"  DR3 amp {lo}-{hi}: N {s.sum():,}, DR4/DR3 ratio median {r.median():.3f}, 16-84% "
              f"{np.percentile(r, 16):.3f}-{np.percentile(r, 84):.3f}")
    pr = b["p_dr3"].notna()
    dp = np.log10(b.loc[pr, "period"] / b.loc[pr, "p_dr3"])
    print(f"  period agreement |log P4 - log P3| < 0.02 dex: {np.mean(np.abs(dp) < 0.02) * 100:.1f}% of {pr.sum():,}")
    for t in [0.3, 0.35]:
        a3, a4 = b["amp_dr3"] >= 0.35, b["amp_g_dom"] >= t
        print(f"  DR3 amp >= 0.35 vs DR4 Delta G >= {t}: both {np.sum(a3 & a4):,}, DR3 only {np.sum(a3 & ~a4):,}, "
              f"DR4 only {np.sum(~a3 & a4):,}")

    # ---- cut flow (DR4 analogues), starting from every LMC LPV with a period
    cuts = [
        ("80 <= P <= 1000 d", (p["period"] >= 80) & (p["period"] <= 1000)),
        ("Delta G >= 0.35", p["amp_g_dom"] >= 0.35),
        ("Delta G > 1.2 log P - 2.22", p["amp_g_dom"] > 1.2 * p["logp"] - 2.22),
        ("BP-RP > 7 log P - 13.20", p["bp_rp"] > 7 * p["logp"] - 13.20),
        ("chemical_type != C", p["chemical_type"] != "C"),
        ("2MASS J and Ks", np.isfinite(p["j_m"]) & np.isfinite(p["ks_m"])),
        ("DR3 best_class_score > 0.8", p["best_class_score_dr3"] > 0.8),
    ]
    print(f"\nCut flow (LMC r < 8 deg, {len(p):,} LPVs with a period):")
    keep = pd.Series(True, index=p.index)
    for name, c in cuts:
        keep &= c
        print(f"  {name:30s} -> {keep.sum():6,}   (alone: {c.sum():,})")
    p["dr3_cut"] = keep
    p["dr3_cut_no_classifier"] = pd.concat([c for _, c in cuts[:-1]], axis=1).all(axis=1)
    g03 = p["amp_g_dom"] >= 0.3
    print(f"  Delta G >= 0.3 alone: {g03.sum():,}; of these pass the DR3 cut: {(g03 & keep).sum():,}; "
          f"DR3 cut but Delta G < 0.3: {(~g03 & keep).sum():,}")
    print("  Delta G >= 0.3 stars removed, by the first DR3 cut they fail:")
    rem = g03.copy()
    for name, c in cuts:
        f = rem & ~c
        print(f"    {name:30s} {f.sum():,}")
        rem &= c
    for lo, hi in [(2.0, 2.3), (2.3, 2.5), (2.5, 2.6), (2.6, 2.75), (2.75, 3.5)]:
        s = g03 & (p["logp"] >= lo) & (p["logp"] < hi) & (p["period"] >= 80) & (p["period"] <= 1000)
        fa = s & ~(p["amp_g_dom"] > 1.2 * p["logp"] - 2.22)
        fc = s & ~(p["bp_rp"] > 7 * p["logp"] - 13.20)
        print(f"  Delta G >= 0.3, 80-1000 d, log P {lo}-{hi}: {s.sum():,}; fail the period-amplitude cut {fa.sum():,} "
              f"({100 * fa.sum() / max(s.sum(), 1):.0f}%), the colour cut {fc.sum():,} ({100 * fc.sum() / max(s.sum(), 1):.0f}%), "
              f"either {(fa | fc).sum():,} ({100 * (fa | fc).sum() / max(s.sum(), 1):.0f}%)")
    # Ks quality for the PL figure
    ksok = p["ph_qual"].fillna("XXX").str[2].isin(list("ABC")) & np.isfinite(p["ks_m"])
    sel = p[keep & ksok]
    w = (sel["logp"] >= 2.0) & (sel["logp"] < 2.75)
    lp, ks = sel["logp"].to_numpy(), sel["ks_m"].to_numpy()
    ww = w.to_numpy()
    for _ in range(10):
        c = np.polyfit(lp[ww] - 2.4, ks[ww], 1)
        r = ks - np.polyval(c, lp - 2.4)
        sig = np.std(r[ww])
        new = w.to_numpy() & (np.abs(r) < 3 * sig)
        if np.array_equal(new, ww):
            break
        ww = new
    print(f"\nDR3-cut stars with Ks A-C: {len(sel):,}; log P range {lp.min():.2f}-{lp.max():.2f}; "
          f"line at 2.0 <= log P < 2.75: Ks = {c[1]:.3f} + ({c[0]:.3f}) (log P - 2.4), rms {sig:.3f} "
          f"(kept {ww.sum()} of {w.sum()})")
    print(f"  of these with log P > 2.6: {(lp > 2.6).sum()}; > 2.75: {(lp > 2.75).sum()}")

    # DR3 catalogue members in the LMC region, recovered?
    cat = pd.read_csv(DATA_DIR / "gaia_dr3_lpv_mira.csv", usecols=["source_id"])
    inr = p["dr3_source_id"].isin(set(cat["source_id"]))
    print(f"  DR3 catalogue Miras among these LMC DR4 LPVs (via dr3_source_id): {inr.sum()}; pass the DR4-analogue cut: "
          f"{(inr & keep).sum()}; pass without the classifier cut: {(inr & p['dr3_cut_no_classifier']).sum()}")

    # ---- figure
    set_style()
    fig, axs = plt.subplots(1, 3, figsize=(17.5, 5.4))
    xb = np.arange(1.5, 3.36, 0.01)
    lpx = np.linspace(1.5, 3.35, 200)
    grey, blue = INK_MUTED, BLUE_RAMP[4]

    ax = axs[0]
    yb = np.arange(0.0, 2.01, 0.01)
    h, _, _ = np.histogram2d(p["logp"], p["amp_g_dom"], bins=[xb, yb])
    im = ax.pcolormesh(xb, yb, np.ma.masked_equal(h.T, 0), cmap=CMAP_SEQ, norm=LogNorm(vmin=1, vmax=h.max()),
                       rasterized=True)
    ax.axhline(0.3, color=INK_2, lw=1.2, ls="--")
    ax.plot(lpx, np.maximum(0.35, 1.2 * lpx - 2.22), color=ACCENT, lw=1.8)
    for x0 in np.log10([80, 1000]):
        ax.axvline(x0, color=ACCENT, lw=1.2, ls=":")
    ax.text(1.53, 0.31, "ΔG = 0.3", color=INK_2, fontsize=8, va="bottom")
    ax.text(2.45, 1.75, "DR3 catalogue floor\nmax(0.35, 1.2 log P − 2.22)", color=ACCENT, fontsize=8, ha="center")
    ax.set_xlim(xb[0], xb[-1]); ax.set_ylim(0, 2.0)
    ax.set_xlabel(r"$\log_{10}(P\,/\,\mathrm{d})$, dominant period")
    ax.set_ylabel("ΔG = dominant G semi-amplitude (mag)")
    ax.set_title(f"(a) amplitude cuts: all {len(p):,} LMC LPVs with a period\n"
                 f"dotted: 80 and 1000 d", loc="left")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03, label="stars per bin")

    ax = axs[1]
    s = g03 & np.isfinite(p["bp_rp"])
    ax.scatter(p.loc[s & ~keep, "logp"], p.loc[s & ~keep, "bp_rp"], s=3, color=grey, lw=0, alpha=0.6,
               label=f"ΔG ≥ 0.3, fail the DR3 cut ({(s & ~keep).sum():,})")
    ax.scatter(p.loc[s & keep, "logp"], p.loc[s & keep, "bp_rp"], s=4, color=blue, lw=0,
               label=f"pass the DR3 cut ({(s & keep).sum():,})")
    ax.plot(lpx, 7 * lpx - 13.20, color=ACCENT, lw=1.8, label="BP − RP = 7 log P − 13.20")
    ax.set_xlim(xb[0], xb[-1]); ax.set_ylim(0.5, 8.0)
    ax.set_xlabel(r"$\log_{10}(P\,/\,\mathrm{d})$, dominant period")
    ax.set_ylabel("BP − RP (DR4 mean; model where missing)")
    ax.set_title("(b) the colour cut on the ΔG ≥ 0.3 stars", loc="left")
    ax.legend(loc="upper left", fontsize=8, markerscale=3)

    ax = axs[2]
    s = g03 & ksok
    ax.scatter(p.loc[s & ~keep, "logp"], p.loc[s & ~keep, "ks_m"], s=3, color=grey, lw=0, alpha=0.6,
               label=f"ΔG ≥ 0.3, fail the DR3 cut ({(s & ~keep).sum():,})")
    ax.scatter(sel["logp"], sel["ks_m"], s=4, color=blue, lw=0, label=f"pass the DR3 cut ({len(sel):,})")
    ax.plot(lpx, np.polyval(c, lpx - 2.4), color=ACCENT, lw=1.2, ls="--",
            label=f"fit to the blue, 2.0–2.75: rms {sig:.2f} mag")
    ax.set_xlim(xb[0], xb[-1]); ax.set_ylim(15, 8)
    ax.set_xlabel(r"$\log_{10}(P\,/\,\mathrm{d})$, dominant period")
    ax.set_ylabel(r"2MASS $K_\mathrm{s}$ (single epoch, quality A–C)")
    ax.set_title("(c) period – Ks relation", loc="left")
    ax.legend(loc="upper left", fontsize=8, markerscale=3)
    fig.text(0.01, -0.03, "Gaia DR4 LPVs within 8° of (80.89°, −69.76°). DR3 cut = the DR3 Mira catalogue's cuts with DR4 "
             "period, ΔG, BP − RP and chemical_type, 2MASS J & Ks, and the DR3 classifier score of the DR3 counterpart.",
             fontsize=8, color=INK_2)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/lmc_lpv_dr3_mira_catalogue_cut_vs_G_semi_amplitude_0.3_period_luminosity")


if __name__ == "__main__":
    main()
