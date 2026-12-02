"""LMC period - luminosity (2MASS Ks) plane of the Gaia DR4 LPVs, split by G amplitude at Delta G = 0.3 mag.

Delta G = semi-amplitude of the dominant fundamental in the G Fourier model (model_g_amplitude at the fundamental with
the largest G amplitude; user decision 2026-12-02). Period = that fundamental's period. Ks = single-epoch 2MASS
(scripts/fetch_dr4_lpv_2mass.py), Ks ph_qual A-C. LMC = r < 8 deg of (80.89, -69.76) (HEALPix-12 position from
source_id). Panels: (a) Delta G < 0.3, (b) Delta G >= 0.3; each panel has its own colour scale.

Figure: figures/gaia_dr4_lpv/lmc_lpv_period_luminosity_Ks_G_semi_amplitude_below_and_above_0.3.png
Run: python scripts/plot_dr4_lpv_lmc_period_ks_by_g_amplitude.py [--threshold 0.3]
"""
import argparse

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

from common import CMAP_SEQ, INK_2, set_style, savefig
from check_dr4_lpv_2mass_crossmatch_lmc import load_lmc_2mass


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--threshold", type=float, default=0.3, help="Delta G (G semi-amplitude) split, mag")
    a = ap.parse_args()
    thr = a.threshold

    m, complete = load_lmc_2mass()
    p = m[m["has_model"]].copy()
    print(f"LMC LPVs with a period: {len(p):,}")
    print(f"  Delta G (dominant G semi-amplitude) percentiles 1/16/50/84/99: "
          f"{np.round(np.percentile(p['amp_g_dom'], [1, 16, 50, 84, 99]), 3)}")
    good = p["ph_qual"].fillna("XXX").str[2].isin(list("ABC")) & np.isfinite(p["ks_m"])
    print(f"  with 2MASS Ks quality A-C: {good.sum():,} (of {p['tmass_designation'].notna().sum():,} matched)")
    q = p[good]
    groups = [(f"$\\Delta G < {thr:g}$ mag", q["amp_g_dom"] < thr), (f"$\\Delta G \\geq {thr:g}$ mag", q["amp_g_dom"] >= thr)]
    for lab, s in groups:
        print(f"  {lab}: {s.sum():,} stars ({100 * s.mean():.1f}%); dominant P median {q.loc[s, 'period'].median():.0f} d; "
              f"Ks median {q.loc[s, 'ks_m'].median():.2f}")
        lp = np.log10(q.loc[s, "period"].to_numpy())
        print(f"    log P < 2.0: {np.sum(lp < 2.0):,}; 2.0-2.75: {np.sum((lp >= 2.0) & (lp < 2.75)):,}; "
              f">= 2.75: {np.sum(lp >= 2.75):,}")
    # straight-line Ks(log P) of the large-amplitude stars at 2.0 <= log P < 2.75, 3-sigma clipped
    s = groups[1][1]
    lp, ks = np.log10(q.loc[s, "period"].to_numpy()), q.loc[s, "ks_m"].to_numpy()
    w = (lp >= 2.0) & (lp < 2.75)
    for _ in range(10):
        c = np.polyfit(lp[w] - 2.4, ks[w], 1)
        r = ks - np.polyval(c, lp - 2.4)
        sig = np.std(r[w])
        w_new = (lp >= 2.0) & (lp < 2.75) & (np.abs(r) < 3 * sig)
        if np.array_equal(w_new, w):
            break
        w = w_new
    print(f"  large-amplitude line, 2.0 <= log P < 2.75, 3-sigma clipped: Ks = {c[1]:.3f} + ({c[0]:.3f}) (log P - 2.4); "
          f"rms {sig:.3f} mag; kept {w.sum():,} of {np.sum((lp >= 2.0) & (lp < 2.75)):,}")
    lp_a, ks_a = np.log10(q.loc[groups[0][1], "period"].to_numpy()), q.loc[groups[0][1], "ks_m"].to_numpy()
    on = (lp_a >= 2.0) & (lp_a < 2.75) & (np.abs(ks_a - np.polyval(c, lp_a - 2.4)) < 3 * sig)
    print(f"  small-amplitude stars within 3 sigma of that line at 2.0 <= log P < 2.75: {on.sum():,}")
    lo = lp >= 2.75
    print(f"  large-amplitude stars at log P >= 2.75: {lo.sum()}, median Ks offset from the line extrapolated "
          f"{np.median(ks[lo] - np.polyval(c, lp[lo] - 2.4)):+.2f} mag")

    set_style()
    fig, axs = plt.subplots(1, 2, figsize=(12.5, 5.4), sharex=True, sharey=True)
    xb = np.arange(1.5, 3.36, 0.01)
    yb = np.arange(8.0, 15.01, 0.04)
    for i, (ax, (lab, s)) in enumerate(zip(axs, groups)):
        x, y = np.log10(q.loc[s, "period"]), q.loc[s, "ks_m"]
        h, _, _ = np.histogram2d(x, y, bins=[xb, yb])
        im = ax.pcolormesh(xb, yb, np.ma.masked_equal(h.T, 0), cmap=CMAP_SEQ, norm=LogNorm(vmin=1, vmax=h.max()),
                           rasterized=True)
        n_out = int(np.sum((x < xb[0]) | (x > xb[-1]) | (y < yb[0]) | (y > yb[-1])))
        ax.set_title(f"({'ab'[i]}) {lab}:  N = {s.sum():,}  ({n_out:,} outside the plotted range)", loc="left")
        ax.set_xlabel(r"$\log_{10}(P\,/\,\mathrm{d})$, dominant period")
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03, label="stars per bin (0.01 dex × 0.04 mag)")
        top = ax.secondary_xaxis("top", functions=(lambda v: 10 ** v, lambda v: np.log10(np.clip(v, 1e-3, None))))
        top.set_xticks([50, 100, 200, 500, 1000, 2000])
        top.set_xticklabels(["50", "100", "200", "500", "1000", "2000"])
        top.set_xlabel("P (d)", fontsize=9)
        top.tick_params(direction="in")
        print(f"  panel {'ab'[i]}: outside range {n_out}")
    axs[0].set_xlim(xb[0], xb[-1])
    axs[0].set_ylim(yb[-1], yb[0])
    axs[0].set_ylabel(r"2MASS $K_\mathrm{s}$ (single epoch, mag)")
    fig.text(0.01, -0.03, f"Gaia DR4 LPVs within 8° of (80.89°, −69.76°) with a G Fourier model and 2MASS $K_\\mathrm{{s}}$ "
             f"quality A–C. ΔG = semi-amplitude of the dominant fundamental (model_g_amplitude). "
             f"{'' if complete else '(LMC cross-match incomplete)'}", fontsize=8, color=INK_2)
    fig.tight_layout()
    savefig(fig, f"gaia_dr4_lpv/lmc_lpv_period_luminosity_Ks_G_semi_amplitude_below_and_above_{thr:g}")


if __name__ == "__main__":
    main()
