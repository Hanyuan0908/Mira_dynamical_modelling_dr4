"""Mira v_R butterfly by period bin: is the near/far asymmetry driven by particular periods?

Data: the adopted 6D Mira table (mira_lc RV release v1, Sanders 2023 Milky Way PL relation;
data/gaia_dr4_mira_6d_mira_lc_vlos_v1_sanders2023_mw_relation.csv), |z| < 1 kpc.
Period bins (log P): < 2.3, 2.3-2.4, 2.4-2.5, 2.5-2.6, >= 2.6.
Per bin: face-on mean v_R map (0.5 kpc square pixels with >= 5 stars, bar axis dashed), and the v_R m = 2 term at R 1-4 kpc
(test_dr4_mira_vR_quadrupole_vs_osarg.m2) on the near (x < 0) and far (x > 0) sides, with the far/near ratio and its
bootstrap error; median heliocentric distance and |z| per side. Leave-one-bin-out: the all-period far/near ratio without each bin.
Figure: figures/gaia_dr4_lpv/mira_vR_butterfly_by_period_bin_near_far_sanders2023_mw_relation.png
Run: python scripts/plot_mira_vR_butterfly_by_period_bin.py [--table <6D table in data/> --label <text> --suffix <figure suffix>]
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import DATA_DIR, ACCENT, INK_2, BLUE_RAMP, set_style, savefig
from test_dr4_mira_vR_quadrupole_vs_osarg import m2
from dr4_mira_6d_and_kinematic_maps_mira_lc_vlos import face_map, decorate, CMAP_DIV, NO_DATA

BINS = [(1.9, 2.3), (2.3, 2.4), (2.4, 2.5), (2.5, 2.6), (2.6, 3.1)]
RNG = np.random.default_rng(41)


def ratio_err(df, nboot=200):
    """Bootstrap error of far/near amplitude ratio (resampling stars within each side)."""
    nr, fr = df[df["x"] < 0], df[df["x"] > 0]
    out = []
    for _ in range(nboot):
        a = m2(nr.iloc[RNG.integers(0, len(nr), len(nr))], 1, 4, nboot=1)["amp"]
        b = m2(fr.iloc[RNG.integers(0, len(fr), len(fr))], 1, 4, nboot=1)["amp"]
        out.append(b / a)
    return np.std(out)


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", default="gaia_dr4_mira_6d_mira_lc_vlos_v1_sanders2023_mw_relation.csv", help="6D table in data/")
    ap.add_argument("--label", default="Sanders (2023) Milky Way PL distances")
    ap.add_argument("--suffix", default="sanders2023_mw_relation")
    a = ap.parse_args()
    s = pd.read_csv(DATA_DIR / a.table)
    s = s[np.isfinite(s["d_kpc"]) & (s["d_kpc"] < 30)].copy()
    sz = s[s["z"].abs() < 1].copy()
    sz["vR"] = (sz["x"] * sz["vx"] + sz["y"] * sz["vy"]) / np.hypot(sz["x"], sz["y"])
    R = np.hypot(sz["x"], sz["y"])
    inner = (R > 1) & (R < 4)
    rows = []
    print(f"v_R m = 2 at R 1-4 kpc, |z| < 1 kpc, by period bin ({a.label}):")
    for lo, hi in BINS + [(1.9, 3.1)]:
        g = sz[(sz["logp"] >= lo) & (sz["logp"] < hi)]
        qa, qn, qf = m2(g, 1, 4), m2(g[g["x"] < 0], 1, 4), m2(g[g["x"] > 0], 1, 4)
        re = ratio_err(g[inner.loc[g.index]])
        gi = g[inner.loc[g.index]]
        nn, ff = gi[gi["x"] < 0], gi[gi["x"] > 0]
        rows.append(dict(lo=lo, hi=hi, qa=qa, qn=qn, qf=qf, ratio=qf["amp"] / qn["amp"], ratio_err=re, n_all=len(g),
                         d_near=np.median(nn["d_kpc"]), d_far=np.median(ff["d_kpc"]), z_near=np.median(nn["z"].abs()), z_far=np.median(ff["z"].abs())))
        print(f"  log P {lo}-{hi}: N(|z|<1) {len(g):,}; R 1-4: near {qn['N']:,}, far {qf['N']:,} | all {qa['amp']:.1f} +- {qa['amp_err']:.1f} @ "
              f"{qa['node']:+.0f}; near {qn['amp']:.1f} +- {qn['amp_err']:.1f} @ {qn['node']:+.0f}; far {qf['amp']:.1f} +- {qf['amp_err']:.1f} @ "
              f"{qf['node']:+.0f}; far/near {qf['amp'] / qn['amp']:.2f} +- {re:.2f} | median d near/far {np.median(nn['d_kpc']):.2f}/{np.median(ff['d_kpc']):.2f} kpc, "
              f"|z| {np.median(nn['z'].abs()):.2f}/{np.median(ff['z'].abs()):.2f}")
    print("\nleave-one-bin-out (all other periods), far/near:")
    loo = []
    for lo, hi in BINS:
        g = sz[~((sz["logp"] >= lo) & (sz["logp"] < hi))]
        qn, qf = m2(g[g["x"] < 0], 1, 4), m2(g[g["x"] > 0], 1, 4)
        loo.append((lo, hi, qn, qf))
        print(f"  without log P {lo}-{hi}: near {qn['amp']:.1f} +- {qn['amp_err']:.1f}; far {qf['amp']:.1f} +- {qf['amp_err']:.1f}; far/near {qf['amp'] / qn['amp']:.2f}")

    # ---------- figure ----------
    set_style()
    fig, axs = plt.subplots(2, 3, figsize=(20.5, 13.0))
    e = (np.arange(-17, 19) - 0.5) * 0.5            # 0.5 kpc pixels, centred on the Galactic centre, |x|,|y| <= 8.75
    for ax, r in zip(axs.flat[:5], rows[:5]):
        g = sz[(sz["logp"] >= r["lo"]) & (sz["logp"] < r["hi"])]
        mp = face_map(g, "vR", e, "mean", nmin=5)
        ax.set_facecolor(NO_DATA)
        im = ax.pcolormesh(e, e, mp.T, cmap=CMAP_DIV, vmin=-60, vmax=60, rasterized=True)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label=r"mean $v_R$ (km/s)")
        decorate(ax, 8)
        lab = f"log P < {r['hi']}" if r["lo"] == 1.9 else (f"log P ≥ {r['lo']}" if r["hi"] == 3.1 else f"{r['lo']} ≤ log P < {r['hi']}")
        ax.set_title(f"{lab}: {len(g):,} Miras (|z| < 1)\nm = 2 near {r['qn']['amp']:.1f} @ {r['qn']['node']:+.0f}°, far {r['qf']['amp']:.1f} @ "
                     f"{r['qf']['node']:+.0f}°; far/near {r['ratio']:.2f} ± {r['ratio_err']:.2f}", loc="left")
    ax = axs[1, 2]
    xc = np.arange(len(BINS))
    near = [r["qn"]["amp"] for r in rows[:5]]
    near_e = [r["qn"]["amp_err"] for r in rows[:5]]
    far = [r["qf"]["amp"] for r in rows[:5]]
    far_e = [r["qf"]["amp_err"] for r in rows[:5]]
    ax.errorbar(xc - 0.07, near, yerr=near_e, color=BLUE_RAMP[5], marker="v", ms=8, ls="none", capsize=2, label="near side (x < 0)")
    ax.errorbar(xc + 0.07, far, yerr=far_e, color=ACCENT, marker="^", ms=8, ls="none", capsize=2, label="far side (x > 0)")
    allr = rows[5]
    ax.axhspan(allr["qn"]["amp"] - allr["qn"]["amp_err"], allr["qn"]["amp"] + allr["qn"]["amp_err"], color=BLUE_RAMP[5], alpha=0.12, lw=0)
    ax.axhspan(allr["qf"]["amp"] - allr["qf"]["amp_err"], allr["qf"]["amp"] + allr["qf"]["amp_err"], color=ACCENT, alpha=0.12, lw=0)
    for x_, r in zip(xc, rows[:5]):
        ax.text(x_, max(r["qn"]["amp"], r["qf"]["amp"]) + 5, f"{r['ratio']:.2f}\n±{r['ratio_err']:.2f}", ha="center", fontsize=8, color=INK_2)
    ax.set_xticks(xc)
    ax.set_xticklabels(["< 2.3", "2.3–2.4", "2.4–2.5", "2.5–2.6", "≥ 2.6"])
    ax.set_xlabel("log P bin")
    ax.set_ylabel(r"$\langle v_R\rangle$ m = 2 amplitude, R 1–4 kpc, |z| < 1 kpc (km/s)")
    ax.set_title("(f) near vs far per period bin (numbers: far/near);\nbands: all periods", loc="left")
    ax.legend(fontsize=8, loc="upper left")
    fig.text(0.01, 0.003, f"Mira v_R from {a.table} ({a.label}); mean v_R in 0.5 kpc pixels with ≥ 5 stars "
             "(grey: fewer). Dashed: bar major axis at 27°.", fontsize=8, color=INK_2)
    fig.tight_layout(rect=(0, 0.012, 1, 1))
    savefig(fig, f"gaia_dr4_lpv/mira_vR_butterfly_by_period_bin_near_far_{a.suffix}")


if __name__ == "__main__":
    main()
