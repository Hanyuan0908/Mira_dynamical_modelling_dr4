"""Period - (J - Ks) colour diagram of the LMC Miras from Gaia DR4 + 2MASS.

Sample (same as plot_lmc_orich_mira_plr_gaia_2mass_classification.py): LMC (r < 8 deg) DR4 LPVs with a period,
Delta G (dominant G semi-amplitude) >= 0.3 mag (the Mira definition, user decision 2026-12-02), 2MASS J and Ks quality
A-C, DR4 G_BP and G_RP. Period = dominant fundamental (largest G amplitude). O/C split from the Gaia-2MASS diagram
(Lebzelter et al. 2018 LMC boundary). OGLE-III type and O/C from a 1 arcsec match via 2MASS.

Panels: (a) log P vs J - Ks, O-rich and C-rich, on the density of all LMC LPVs with a period and 2MASS J, Ks;
(b) O-rich only, coloured by OGLE-III type, with the running median and 16-84% band per 0.05 dex in log P, and a
3-sigma-clipped linear period-colour fit over 2.0 < log P < 2.6.
Figure: figures/gaia_dr4_lpv/lmc_mira_period_jks_colour_orich_crich.png
Run: python scripts/plot_lmc_mira_period_jks_colour.py
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from astropy.coordinates import SkyCoord
import astropy.units as u

from common import CMAP_SEQ, ACCENT, INK_2, INK_MUTED, BLUE_RAMP, set_style, savefig
from check_dr4_lpv_2mass_crossmatch_lmc import load_lmc_2mass
from compare_dr3_mira_cut_on_dr4_lmc import dr4_photometry
from diagnose_lmc_large_amplitude_pl_outliers import load_ogle
from plot_lmc_orich_mira_plr_gaia_2mass_classification import boundary

MIN_AMP = 0.3


def main():
    m, _ = load_lmc_2mass()
    p = m[m["has_model"]].copy()
    p["logp"] = np.log10(p["period"])
    p = p.merge(dr4_photometry(set(p["source_id"])), on="source_id", how="left")
    q = p["ph_qual"].fillna("XXX")
    jk_ok = q.str[0].isin(list("ABC")) & q.str[2].isin(list("ABC")) & np.isfinite(p["j_m"]) & np.isfinite(p["ks_m"])
    ok = jk_ok & np.isfinite(p["phot_bp_mean_mag"]) & np.isfinite(p["phot_rp_mean_mag"])
    p["jk"] = p["j_m"] - p["ks_m"]
    s = p[(p["amp_g_dom"] >= MIN_AMP) & ok].copy()
    s["dW"] = (s["phot_rp_mean_mag"] - 1.3 * (s["phot_bp_mean_mag"] - s["phot_rp_mean_mag"])) - (s["ks_m"] - 0.686 * s["jk"])
    s["orich"] = s["dW"] < boundary(s["ks_m"])
    o = load_ogle()
    c2 = SkyCoord(s["tmass_ra"].to_numpy() * u.deg, s["tmass_dec"].to_numpy() * u.deg)
    idx, d2d, _ = c2.match_to_catalog_sky(SkyCoord(o["ra"].to_numpy() * u.deg, o["dec"].to_numpy() * u.deg))
    mt = d2d.arcsec < 1.0
    s["ogle_type"] = np.where(mt, o["ogle_type"].to_numpy()[idx], None)
    s["ogle_sp"] = np.where(mt, o["ogle_sp"].to_numpy()[idx], None)
    O, C = s[s["orich"]], s[~s["orich"]]
    print(f"LMC LPVs with a period and 2MASS J, Ks (A-C): {jk_ok.sum():,}; Miras (Delta G >= {MIN_AMP}) with J, Ks, BP, RP: {len(s):,}; "
          f"O-rich {len(O):,}, C-rich {len(C):,}")
    for lab, g in [("O-rich", O), ("C-rich", C)]:
        print(f"  {lab}: J-Ks median {g['jk'].median():.3f}, 5/95% {np.percentile(g['jk'], [5, 95]).round(2)}; log P median {g['logp'].median():.2f}; "
              f"OGLE types {dict(g['ogle_type'].value_counts())} (unmatched {g['ogle_type'].isna().sum()}); OGLE O/C {dict(g['ogle_sp'].value_counts())}")
    # running median of the O-rich, and a clipped linear fit at 2.0 < log P < 2.6
    edges = np.arange(2.0, 3.05, 0.05)
    run = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        b = O[(O["logp"] >= lo) & (O["logp"] < hi)]
        if len(b) >= 15:
            run.append(((lo + hi) / 2, *np.percentile(b["jk"], [16, 50, 84]), len(b)))
    run = np.array(run)
    print("  O-rich running J-Ks per 0.05 dex (log P: median [16-84%] N): " +
          "; ".join(f"{r[0]:.3f}: {r[2]:.3f} [{r[1]:.2f}-{r[3]:.2f}] {int(r[4])}" for r in run))
    f = O[(O["logp"] > 2.0) & (O["logp"] < 2.6)]
    x, y = f["logp"].to_numpy() - 2.3, f["jk"].to_numpy()
    keep = np.ones(len(x), bool)
    for _ in range(10):
        c = np.polyfit(x[keep], y[keep], 1)
        r = y - np.polyval(c, x)
        sd = 1.4826 * np.median(np.abs(r[keep] - np.median(r[keep])))
        keep = np.abs(r) < 3 * sd
    print(f"  O-rich period-colour fit, 2.0 < log P < 2.6 (N {len(x):,}, kept {keep.sum():,}): J-Ks = {c[1]:.3f} + {c[0]:.3f} (log P - 2.3); "
          f"robust scatter {sd:.3f} mag")

    set_style()
    fig, axs = plt.subplots(1, 2, figsize=(15.5, 6.2))
    ax = axs[0]
    bg = p[jk_ok]
    xb, yb = np.arange(1.0, 3.21, 0.02), np.arange(0.6, 3.61, 0.02)
    h, _, _ = np.histogram2d(bg["logp"], bg["jk"], bins=[xb, yb])
    ax.pcolormesh(xb, yb, np.ma.masked_equal(h.T, 0), cmap=CMAP_SEQ, norm=LogNorm(vmin=1, vmax=h.max()), rasterized=True, alpha=0.45)
    ax.scatter(O["logp"], O["jk"], s=5, lw=0, color=BLUE_RAMP[5], label=f"Miras (ΔG ≥ {MIN_AMP}), O-rich: {len(O):,}")
    ax.scatter(C["logp"], C["jk"], s=5, lw=0, color=ACCENT, label=f"Miras (ΔG ≥ {MIN_AMP}), C-rich: {len(C):,}")
    ax.set_xlim(1.6, 3.1)
    ax.set_ylim(0.6, 3.6)
    ax.set_xlabel("log P (days; DR4 dominant period)")
    ax.set_ylabel(r"2MASS $J - K_\mathrm{s}$ (mag)")
    ax.set_title(f"(a) LMC Miras, O/C from the Gaia–2MASS diagram\nbackground: all {len(bg):,} LMC LPVs with a period and 2MASS J, Ks",
                 loc="left")
    ax.legend(loc="upper left", fontsize=8, markerscale=3)
    ax = axs[1]
    for lab, msk, col in [("OGLE-III Mira", O["ogle_type"] == "Mira", BLUE_RAMP[5]), ("OGLE-III SRV", O["ogle_type"] == "SRV", BLUE_RAMP[2]),
                          ("OGLE-III OSARG", O["ogle_type"] == "OSARG", INK_MUTED), ("not in OGLE-III", O["ogle_type"].isna(), "#c9c8c3")]:
        ax.scatter(O.loc[msk, "logp"], O.loc[msk, "jk"], s=6, lw=0, color=col, label=f"{lab}: {msk.sum():,}", zorder=2)
    ax.fill_between(run[:, 0], run[:, 1], run[:, 3], color=ACCENT, alpha=0.15, lw=0, zorder=1)
    ax.plot(run[:, 0], run[:, 2], color=ACCENT, lw=2, zorder=3, label="running median, 16–84% band")
    xx = np.linspace(2.0, 2.6, 50)
    ax.plot(xx, np.polyval(c, xx - 2.3), color="k", lw=1.2, ls="--", zorder=4,
            label=f"fit 2.0–2.6: J−Ks = {c[1]:.3f} + {c[0]:.3f} (log P − 2.3), scatter {sd:.3f}")
    ax.set_xlim(1.6, 3.1)
    ax.set_ylim(0.6, 3.6)
    ax.set_xlabel("log P (days; DR4 dominant period)")
    ax.set_ylabel(r"2MASS $J - K_\mathrm{s}$ (mag)")
    ax.set_title(f"(b) O-rich LMC Miras ({len(O):,}), by OGLE-III type", loc="left")
    ax.legend(loc="upper left", fontsize=8, markerscale=3)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/lmc_mira_period_jks_colour_orich_crich")


if __name__ == "__main__":
    main()
