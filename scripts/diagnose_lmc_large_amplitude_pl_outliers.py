"""What are the outliers from the Mira period - Ks relation among the large-amplitude (Delta G >= 0.3) LMC LPVs of Gaia DR4?

Sample: LMC (r < 8 deg) DR4 LPVs with a G Fourier model, Delta G (dominant G semi-amplitude) >= 0.3, 2MASS Ks quality A-C.
Mira line: Ks = a + b (log P - 2.4) fitted to this sample at 2.0 <= log P < 2.75 with 3-sigma clipping (as in
plot_dr4_lpv_lmc_period_ks_by_g_amplitude.py); dKs = Ks - line. Groups: on the line |dKs| < 3 sigma, faint (dKs > 3 sigma),
bright (dKs < -3 sigma); the line is extrapolated beyond log P 2.75.

Per group: period, Delta G, J - Ks (J and Ks quality A-C), DR4 mean BP - RP, DR4 chemical_type, and the OGLE-III LMC LPV
catalogue (Soszynski et al. 2009; mira_lc/data/ogle/ogle3_lmc/ident.dat: subtype Mira/SRV/OSARG and O/C from photometry;
data/ogle3_lmc_lpv_remarks/remarks.txt, downloaded 2026-12-02 from the OGLE archive: 'LSP' = long secondary period,
sequence D), matched within 1 arcsec of the 2MASS position. OGLE-III covers only the central ~40 deg^2.
LSP test from DR4 itself: the other fundamental periods of each star and whether one of them falls on the Mira line.

Figure: figures/gaia_dr4_lpv/lmc_large_amplitude_lpv_period_Ks_outliers_by_amplitude_colour_chemistry_ogle.png
Run: python scripts/diagnose_lmc_large_amplitude_pl_outliers.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.stats import spearmanr

from common import ROOT, ACCENT, INK_2, INK_MUTED, BLUE_RAMP, set_style, savefig
from check_dr4_lpv_2mass_crossmatch_lmc import load_lmc_2mass
from compare_dr3_mira_cut_on_dr4_lmc import dr4_mean_bp_rp

OGLE_DIR = Path.home() / "Dropbox/python_script/mira_lc/data/ogle/ogle3_lmc"
REMARKS = ROOT / "data/ogle3_lmc_lpv_remarks/remarks.txt"


def load_ogle():
    cs = [(0, 18), (37, 42), (43, 46), (47, 48), (50, 52), (53, 55), (56, 61), (62, 63), (63, 65), (66, 68), (69, 73)]
    names = ["ogle_id", "ogle_type", "ogle_evol", "ogle_sp", "rah", "ram", "ras", "dsg", "dd", "dm", "ds"]
    o = pd.read_fwf(OGLE_DIR / "ident.dat", colspecs=cs, names=names, dtype={"dsg": str})
    o["ra"] = 15 * (o.rah + o.ram / 60 + o.ras / 3600)
    o["dec"] = np.where(o.dsg == "-", -1, 1) * (o.dd + o.dm / 60 + o.ds / 3600)
    rem = pd.read_csv(REMARKS, sep=r"\s+", names=["ogle_id", "remark"], usecols=[0, 1], engine="python")
    o["ogle_lsp"] = o["ogle_id"].isin(set(rem.loc[rem.remark.str.contains("LSP", na=False), "ogle_id"]))
    mir = pd.read_fwf(OGLE_DIR / "Miras.dat", colspecs=[(0, 18), (34, 43)], names=["ogle_id", "ogle_p1"])
    o = o.merge(mir, on="ogle_id", how="left")
    print(f"OGLE-III LMC LPVs: {len(o):,} ({dict(o.ogle_type.value_counts())}); O/C {dict(o.ogle_sp.value_counts())}; "
          f"LSP-flagged {o.ogle_lsp.sum():,}")
    return o[["ogle_id", "ogle_type", "ogle_sp", "ogle_lsp", "ogle_p1", "ra", "dec"]]


def summarise(d, label, sig):
    n = len(d)
    if n == 0:
        print(f"\n[{label}] none")
        return
    lp = np.log10(d["period"])
    jk = d.loc[d["jk_ok"], "j_m"] - d.loc[d["jk_ok"], "ks_m"]
    print(f"\n[{label}] N = {n:,}")
    print(f"  log P 16/50/84: {np.percentile(lp, [16, 50, 84]).round(2)}; Delta G median {d['amp_g_dom'].median():.2f} "
          f"(16-84 {d['amp_g_dom'].quantile(0.16):.2f}-{d['amp_g_dom'].quantile(0.84):.2f}); dKs median {d['dks'].median():+.2f}")
    print(f"  J-Ks median {jk.median():.2f} (16-84 {jk.quantile(0.16):.2f}-{jk.quantile(0.84):.2f}; N {len(jk)}); "
          f"J-Ks > 1.4: {np.mean(jk > 1.4) * 100:.0f}%, > 2.0: {np.mean(jk > 2.0) * 100:.0f}%; "
          f"BP-RP median {d['bp_rp'].median():.2f}")
    ct = d["chemical_type"].replace("", "unclassified").value_counts()
    print(f"  DR4 chemical_type: " + ", ".join(f"{k} {v:,}" for k, v in ct.items()))
    og = d[d["ogle_id"].notna()]
    if len(og):
        tab = og.groupby(["ogle_type", "ogle_sp"]).size()
        print(f"  OGLE-III match: {len(og):,} ({100 * len(og) / n:.0f}%): " + ", ".join(f"{a} {b} {v}" for (a, b), v in tab.items())
              + f"; LSP-flagged {int(og['ogle_lsp'].sum())} ({100 * og['ogle_lsp'].mean():.0f}%)")
        om = og[og["ogle_p1"].notna()]
        if len(om):
            r = np.log10(om["period"] / om["ogle_p1"])
            print(f"    OGLE Miras: DR4 dominant P within 0.02 dex of the OGLE period: {np.sum(np.abs(r) < 0.02)} of {len(om)}; "
                  f"DR4 longer by > 0.2 dex: {np.sum(r > 0.2)}")
    nf = d["n_fund"]
    multi = d[nf >= 2]
    print(f"  fundamentals: " + ", ".join(f"{k}: {v:,}" for k, v in nf.value_counts().sort_index().items()))
    if len(multi):
        on_alt = multi["dks_best_other"].abs() < 3 * sig
        print(f"  with >= 2 fundamentals: {len(multi):,}; another fundamental is on the Mira line (|dKs| < 3 sigma): "
              f"{on_alt.sum():,} ({100 * on_alt.mean():.0f}%); P_dom / P_that median {multi.loc[on_alt, 'ratio_best_other'].median():.2f}")


def main():
    m, complete = load_lmc_2mass()
    p = m[m["has_model"]].copy()
    p["logp"] = np.log10(p["period"])
    p["bp_rp"] = p["source_id"].map(dr4_mean_bp_rp(set(p["source_id"])))
    p["bp_rp"] = p["bp_rp"].where(np.isfinite(p["bp_rp"]), p["model_bp_rp"])
    q = p["ph_qual"].fillna("XXX")
    p["ks_ok"] = q.str[2].isin(list("ABC")) & np.isfinite(p["ks_m"])
    p["jk_ok"] = p["ks_ok"] & q.str[0].isin(list("ABC")) & np.isfinite(p["j_m"])
    s = p[(p["amp_g_dom"] >= 0.3) & p["ks_ok"]].copy()

    # Mira line (as in plot_dr4_lpv_lmc_period_ks_by_g_amplitude.py)
    lp, ks = s["logp"].to_numpy(), s["ks_m"].to_numpy()
    w0 = (lp >= 2.0) & (lp < 2.75)
    w = w0.copy()
    for _ in range(10):
        c = np.polyfit(lp[w] - 2.4, ks[w], 1)
        sig = np.std((ks - np.polyval(c, lp - 2.4))[w])
        new = w0 & (np.abs(ks - np.polyval(c, lp - 2.4)) < 3 * sig)
        if np.array_equal(new, w):
            break
        w = new
    line = lambda x: np.polyval(c, x - 2.4)
    s["dks"] = s["ks_m"] - line(s["logp"])
    print(f"Delta G >= 0.3 with Ks A-C: {len(s):,}. Mira line Ks = {c[1]:.3f} + ({c[0]:.3f}) (log P - 2.4), sigma {sig:.3f}")

    # other fundamentals
    pf = s[["p_fund0", "p_fund1", "p_fund2"]].to_numpy()
    s["n_fund"] = np.isfinite(pf).sum(1)
    other = np.where(np.isfinite(pf) & (np.abs(pf - s["period"].to_numpy()[:, None]) > 1e-6), pf, np.nan)
    dko = s["ks_m"].to_numpy()[:, None] - line(np.log10(other))
    best = np.nanargmin(np.where(np.isfinite(dko), np.abs(dko), np.inf), axis=1)
    rows = np.arange(len(s))
    s["dks_best_other"] = np.where(np.isfinite(other).any(1), dko[rows, best], np.nan)
    s["ratio_best_other"] = np.where(np.isfinite(other).any(1), s["period"].to_numpy() / other[rows, best], np.nan)

    # OGLE-III via 2MASS positions
    o = load_ogle()
    has = s["tmass_ra"].notna()
    c2 = SkyCoord(s.loc[has, "tmass_ra"].to_numpy() * u.deg, s.loc[has, "tmass_dec"].to_numpy() * u.deg)
    co = SkyCoord(o["ra"].to_numpy() * u.deg, o["dec"].to_numpy() * u.deg)
    idx, d2d, _ = c2.match_to_catalog_sky(co)
    ok = d2d.arcsec < 1.0
    for col in ["ogle_id", "ogle_type", "ogle_sp", "ogle_lsp", "ogle_p1"]:
        s[col] = np.nan
        s[col] = s[col].astype(object)
        s.loc[s.index[has][ok], col] = o[col].to_numpy()[idx[ok]]
    s["ogle_lsp"] = s["ogle_lsp"].map(lambda v: bool(v) if isinstance(v, (bool, np.bool_)) else False)
    s["ogle_p1"] = pd.to_numeric(s["ogle_p1"], errors="coerce")
    print(f"OGLE-III matches within 1 arcsec: {ok.sum():,} of {has.sum():,}; separation median {np.median(d2d.arcsec[ok]):.2f}\"")

    on = s["dks"].abs() < 3 * sig
    faint, bright = s["dks"] >= 3 * sig, s["dks"] <= -3 * sig
    summarise(s[on], f"ON the Mira line, |dKs| < {3 * sig:.2f}", sig)
    summarise(s[faint], f"FAINT outliers, dKs >= +{3 * sig:.2f}", sig)
    summarise(s[faint & (s["logp"] < 2.75)], "  faint outliers at log P < 2.75", sig)
    summarise(s[faint & (s["logp"] >= 2.75)], "  faint outliers at log P >= 2.75", sig)
    summarise(s[bright], f"BRIGHT outliers, dKs <= -{3 * sig:.2f}", sig)

    # C-rich vs O-rich offsets from the line
    print("\nMedian dKs by DR4 chemical_type (stars within 1.5 mag of the line), per log P bin:")
    for lo, hi in [(2.0, 2.3), (2.3, 2.5), (2.5, 2.75), (2.75, 3.4)]:
        b = s[(s["logp"] >= lo) & (s["logp"] < hi)]
        txt = []
        for k, lab in [("O", "O"), ("C", "C"), ("", "uncl")]:
            bb = b[(b["chemical_type"] == k) & (b["dks"].abs() < 1.5)]
            txt.append(f"{lab} {bb['dks'].median():+.2f} (N {len(bb)})" if len(bb) else f"{lab} -")
        print(f"  log P {lo}-{hi}: " + "; ".join(txt))
    print("Median dKs by OGLE O/C (OGLE Miras only), per log P bin:")
    for lo, hi in [(2.0, 2.3), (2.3, 2.5), (2.5, 2.75), (2.75, 3.4)]:
        b = s[(s["logp"] >= lo) & (s["logp"] < hi) & (s["ogle_type"] == "Mira")]
        print(f"  log P {lo}-{hi}: " + "; ".join(
            f"{k} {b.loc[b['ogle_sp'] == k, 'dks'].median():+.2f} (N {(b['ogle_sp'] == k).sum()})" for k in ["O", "C"]))
    jk = s["jk_ok"]
    rho = spearmanr(s.loc[jk, "j_m"] - s.loc[jk, "ks_m"], s.loc[jk, "dks"])
    rho_long = spearmanr((s.loc[jk & (s["logp"] >= 2.5), "j_m"] - s.loc[jk & (s["logp"] >= 2.5), "ks_m"]),
                         s.loc[jk & (s["logp"] >= 2.5), "dks"])
    print(f"Spearman(J-Ks, dKs): all {rho.statistic:+.2f} (N {jk.sum()}); log P >= 2.5 {rho_long.statistic:+.2f}")

    # same in the Wesenheit W_KJK = Ks - 0.473 (J - Ks) about the ZS23 O-rich relation (Zhang & Sanders 2023 eq. 1-2,
    # MNRAS 521, 1462) at the LMC distance modulus 18.477 (Pietrzynski et al. 2019)
    def m_kjk(lgp):
        return np.where(lgp < 2.6, -7.53 - 4.05 * (lgp - 2.3), -8.75 - 6.99 * (lgp - 2.6))
    s["dw"] = s["ks_m"] - 0.473 * (s["j_m"] - s["ks_m"]) - (m_kjk(s["logp"]) + 18.477)
    print("\nMedian W_KJK residual about the ZS23 O-rich relation (DM 18.477), OGLE Miras, |dW| < 1.5, per log P bin:")
    for lo, hi in [(2.0, 2.3), (2.3, 2.5), (2.5, 2.75), (2.75, 3.4)]:
        b = s[(s["logp"] >= lo) & (s["logp"] < hi) & (s["ogle_type"] == "Mira") & s["jk_ok"] & (s["dw"].abs() < 1.5)]
        print(f"  log P {lo}-{hi}: " + "; ".join(
            f"{k} {b.loc[b['ogle_sp'] == k, 'dw'].median():+.2f} (N {(b['ogle_sp'] == k).sum()})" for k in ["O", "C"]))
    # outlier fraction vs amplitude threshold (ZS24 quote ~5 per cent outside the Mira sequence at DR3 amplitude > 0.4)
    for t in [0.3, 0.4, 0.5]:
        tt = s["amp_g_dom"] >= t
        out = tt & (s["dks"].abs() >= 3 * sig)
        print(f"  Delta G >= {t}: {tt.sum():,} stars, outside +-3 sigma of the line {out.sum():,} ({100 * out.sum() / tt.sum():.1f}%)")

    # ---------------- figure ----------------
    set_style()
    fig, axs = plt.subplots(2, 3, figsize=(17.5, 10.5), sharex=True, sharey=True)
    axs = axs.ravel()
    xl = np.linspace(1.5, 3.35, 100)

    def frame(ax, title):
        ax.plot(xl, line(xl), color="k", lw=1.0)
        ax.plot(xl, line(xl) + 3 * sig, color="k", lw=0.8, ls="--")
        ax.plot(xl, line(xl) - 3 * sig, color="k", lw=0.8, ls="--")
        ax.set_title(title, loc="left")

    def cpanel(ax, val, vmin, vmax, label, title):
        o_ = np.argsort(val.to_numpy())
        sc = ax.scatter(s["logp"].to_numpy()[o_], s["ks_m"].to_numpy()[o_], c=val.to_numpy()[o_], s=5, lw=0,
                        cmap="viridis", vmin=vmin, vmax=vmax)
        fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.02, label=label)
        frame(ax, title)

    cpanel(axs[0], s["amp_g_dom"], 0.3, 1.5, "ΔG, G semi-amplitude (mag)", f"(a) coloured by G semi-amplitude (N = {len(s):,})")
    jkv = (s["j_m"] - s["ks_m"]).where(s["jk_ok"])
    cpanel(axs[1], jkv.fillna(-9), 1.0, 3.0, r"$J - K_\mathrm{s}$ (2MASS)", "(b) coloured by J − Ks (no J: dark)")
    cpanel(axs[2], s["bp_rp"], 2.0, 6.0, "BP − RP (DR4 mean)", "(c) coloured by BP − RP")

    ax = axs[3]
    for k, lab, col, z in [("", "unclassified", INK_MUTED, 1), ("O", "O-rich", BLUE_RAMP[4], 2), ("C", "C-rich", ACCENT, 3)]:
        sel = s["chemical_type"] == k
        ax.scatter(s.loc[sel, "logp"], s.loc[sel, "ks_m"], s=5, lw=0, color=col, zorder=z, label=f"{lab} ({sel.sum():,})")
    frame(ax, "(d) DR4 chemical_type")
    ax.legend(loc="upper left", fontsize=8, markerscale=3)

    ax = axs[4]
    no = s["ogle_id"].isna()
    ax.scatter(s.loc[no, "logp"], s.loc[no, "ks_m"], s=3, lw=0, color="#d9d8d3", zorder=0, label=f"not in OGLE-III ({no.sum():,})")
    for t, col in [("Mira", BLUE_RAMP[4]), ("SRV", ACCENT), ("OSARG", INK_2)]:
        sel = s["ogle_type"] == t
        ax.scatter(s.loc[sel, "logp"], s.loc[sel, "ks_m"], s=6, lw=0, color=col, label=f"OGLE {t} ({sel.sum():,})")
    lsp = s["ogle_lsp"]
    ax.scatter(s.loc[lsp, "logp"], s.loc[lsp, "ks_m"], s=22, facecolors="none", edgecolors="k", lw=0.7,
               label=f"OGLE LSP flag ({lsp.sum():,})")
    frame(ax, "(e) OGLE-III type (1″ match via 2MASS)")
    ax.legend(loc="upper left", fontsize=8, markerscale=2)

    ax = axs[5]
    multi = s["n_fund"] >= 2
    alt = multi & (s["dks_best_other"].abs() < 3 * sig) & (s["dks"].abs() >= 3 * sig)
    ax.scatter(s.loc[~alt, "logp"], s.loc[~alt, "ks_m"], s=3, lw=0, color="#d9d8d3", label="others")
    ax.scatter(s.loc[alt, "logp"], s.loc[alt, "ks_m"], s=8, lw=0, color=ACCENT,
               label=f"outlier; another DR4 period is on the line ({alt.sum():,})")
    lo_ = np.log10(s.loc[alt, "period"] / s.loc[alt, "ratio_best_other"])
    ax.scatter(lo_, s.loc[alt, "ks_m"], s=8, lw=0, color=BLUE_RAMP[4], label="… plotted at that other period")
    frame(ax, "(f) secondary-period test (DR4 fundamentals)")
    ax.legend(loc="upper left", fontsize=8, markerscale=2)

    for ax in axs:
        ax.set_xlim(1.5, 3.35)
        ax.set_ylim(14, 8)
    for ax in axs[3:]:
        ax.set_xlabel(r"$\log_{10}(P\,/\,\mathrm{d})$, dominant period")
    for ax in axs[::3]:
        ax.set_ylabel(r"2MASS $K_\mathrm{s}$ (single epoch, A–C)")
    fig.text(0.01, -0.01, f"Gaia DR4 LPVs within 8° of the LMC centre with ΔG ≥ 0.3 mag. Solid: Mira line fitted at "
             f"log P 2.0–2.75, Ks = {c[1]:.2f} {c[0]:+.2f}(log P − 2.4); dashed: ±3σ = ±{3 * sig:.2f} mag.",
             fontsize=8, color=INK_2)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/lmc_large_amplitude_lpv_period_Ks_outliers_by_amplitude_colour_chemistry_ogle")


if __name__ == "__main__":
    main()
