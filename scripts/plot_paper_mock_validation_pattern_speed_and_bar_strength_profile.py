"""Paper figure (single column): how well the method recovers the bar (user, 2026-12-11: "illustrate the performance of our model ... the
1:1 recovery of pattern speed in the 25 tested galaxies (mark N-body and Auriga differently) ... the new run of tests with 12.5% distance
error and selection function ... in the lower panel, ... A2/A0 vs R profile recovery of the t=7 N-body snapshot with a band demonstrating the
16-84th percentile").

Runs: the G < 16 Test 2 re-run (36k-star Mira-like mocks, 12.5% distance error, Gaia-like selection forward-modelled with sfratio, fixed trial
families; "axifix"), all 25 galaxies (12 N-body snapshots, 13 Auriga), runs test2_<g>_sf_12p5pct_g16_axifix.
Grid: the geometric 20-ring grid, one |z| < 2 layer (geo20), the only grid scored for all 25 mocks and the grid the user chose for these
recovery figures (2026-11-30). (The DR4 analysis reports the 0.3 kpc-ring grid, one layer; the mocks have it for 10 of 25.) Posteriors at
each galaxy's own T1, not four-fold symmetrised (the mock runs predate the symmetrised re-score).
Top: true |Omega_b| (N-body: the simulation's finite-difference value; Auriga: omega_truth) against the posterior median, error bars
  16-84% (results/test2_g16_axifix_summary.csv, grid geo20).
Bottom: N-body t = 7 (truth |Omega_b| 25.20). A2/A0(R) of the midplane density (plot_bar_strength_profile_recovery.a2_over_a0): the truth is
  the trial family at bar_frac = S = 1 (the galaxy's own potential); the recovery rebuilds the trial potential at N_DRAW draws of the geo20 T1
  posterior (compare_grid_strategies.py chains, regenerated 2026-12-11: 24.94 (24.15-25.84) against the summary's 24.97 (24.16-25.86)),
  median and 16-84%. The fitted range R < 6 kpc is marked. Curves cached in data/paper_mock_validation_t7_bar_strength_profile.npz.
Figure: figures/paper/mock_validation_pattern_speed_recovery_25_galaxies_and_t7_bar_strength_profile.{png,pdf}
Run: python scripts/plot_paper_mock_validation_pattern_speed_and_bar_strength_profile.py [--replot]
"""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import DATA_DIR, RESULTS_DIR, INK, INK_2, set_style, savefig

SUMMARY = RESULTS_DIR / "test2_g16_axifix_summary.csv"
RUN_T7 = "test2_t7_sf_12p5pct_g16_axifix"
CHAIN = "_geo20_z2_dz2"
N_DRAW, WORKERS = 300, 6
CACHE = DATA_DIR / "paper_mock_validation_t7_bar_strength_profile.npz"
BLUE, ORANGE = "#3987e5", "#d95926"            # as the earlier recovery figures (N-body, Auriga)
FIG = "paper/mock_validation_pattern_speed_recovery_25_galaxies_and_t7_bar_strength_profile"


def _profiles(args):
    gal, draws = args
    from plot_bar_strength_profile_recovery import a2_over_a0
    return np.array([a2_over_a0(gal, f, S) for S, f in draws])


def t7_profiles():
    from plot_bar_strength_profile_recovery import a2_over_a0, R_GRID
    gal = json.load(open(RESULTS_DIR / RUN_T7 / "run_meta.json"))["galaxy"]
    post = np.load(RESULTS_DIR / RUN_T7 / "grid_strategies_chains.npz")[CHAIN].astype(float)      # (n, 4): |Omega_b|, phi_b, S, bar_frac
    idx = np.random.default_rng(7).choice(len(post), N_DRAW, replace=True)                          # as plot_test2_g16_recovery_figures
    draws = [(post[i, 2], post[i, 3]) for i in idx]
    chunks = [(gal, draws[k::WORKERS]) for k in range(WORKERS)]
    with ProcessPoolExecutor(WORKERS) as ex:
        curves = np.vstack(list(ex.map(_profiles, chunks)))
    print(f"t7 posterior ({CHAIN}): {len(post):,} samples; |Omega_b| {np.percentile(post[:, 0], [16, 50, 84]).round(2)}, "
          f"S {np.percentile(post[:, 2], [16, 50, 84]).round(3)}, bar_frac {np.percentile(post[:, 3], [16, 50, 84]).round(3)}")
    return R_GRID, a2_over_a0(gal, 1.0, 1.0), np.nanpercentile(curves, [16, 50, 84], axis=0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replot", action="store_true")
    a = ap.parse_args()
    t = pd.read_csv(SUMMARY)
    d = t[t["grid"] == "geo20"].copy()
    d["bias"] = 100 * (d["Om_p50"] / d["truth"] - 1)
    print(f"{SUMMARY.name}, geo20 at T1: {len(d)} galaxies")
    for suite, s in [("N-body", d[d.suite == "N-body"]), ("Auriga", d[d.suite == "Auriga"]), ("all", d)]:
        print(f"  {suite} ({len(s)}): mean bias {s.bias.mean():+.1f}%, rms {np.sqrt(np.mean(s.bias ** 2)):.1f}%, mean |bias| "
              f"{s.bias.abs().mean():.1f}%, median 16-84% width {s.width_pct.median():.1f}%, truth inside 16-84% {int(s.Om_inside.sum())}/{len(s)}")
    if a.replot and CACHE.exists():
        f = np.load(CACHE)
        R, truth, q = f["R"], f["truth"], f["q"]
    else:
        R, truth, q = t7_profiles()
        np.savez_compressed(CACHE, R=R, truth=truth, q=q)
    fit = (R >= 1) & (R <= 6)
    kt, km = np.nanargmax(truth), np.nanargmax(q[1])
    print(f"t7 A2/A0: true peak {truth[kt]:.3f} at R {R[kt]:.2f} kpc; recovered median peak {q[1][km]:.3f} at {R[km]:.2f} "
          f"({100 * (q[1][km] / truth[kt] - 1):+.1f}%); truth inside 16-84% over R 1-6 kpc: "
          f"{np.mean((q[0][fit] <= truth[fit]) & (truth[fit] <= q[2][fit])):.2f}; mean band width {np.mean(q[2][fit] - q[0][fit]):.3f}")

    set_style()
    plt.rcParams.update({"axes.labelsize": 15, "xtick.labelsize": 13, "ytick.labelsize": 13, "legend.fontsize": 11.5})
    W, left, right, bot, h2, gap, top = 3.6, 0.86, 0.12, 0.58, 1.75, 0.66, 0.08
    w = W - left - right
    H = bot + h2 + gap + w + top
    fig = plt.figure(figsize=(W, H))
    a2 = fig.add_axes([left / W, bot / H, w / W, h2 / H])
    a1 = fig.add_axes([left / W, (bot + h2 + gap) / H, w / W, w / H])
    lo_ = np.floor(min(d.truth.min(), d.Om_p16.min()) / 5) * 5 - 2
    hi_ = np.ceil(max(d.truth.max(), d.Om_p84.max()) / 5) * 5 + 2
    a1.plot([lo_, hi_], [lo_, hi_], color=INK_2, lw=1.0, ls="--", zorder=1)
    for suite, col, mk, ms, name in [("N-body", BLUE, "o", 6.5, "N-body"), ("Auriga", ORANGE, "D", 6.0, "Auriga")]:
        s = d[d.suite == suite]
        a1.errorbar(s.truth, s.Om_p50, yerr=[s.Om_p50 - s.Om_p16, s.Om_p84 - s.Om_p50], fmt=mk, ms=ms, color=col, mfc=col, mec="lightgrey",
                    mew=0.9, elinewidth=1.5, capsize=0, zorder=3, label=f"{name} ({len(s)})")
    a1.set_xlim(lo_, hi_)
    a1.set_ylim(lo_, hi_)
    a1.set_aspect("equal")
    a1.set_xlabel(r"true $\Omega_b$ [km s$^{-1}$ kpc$^{-1}$]")
    a1.set_ylabel(r"recovered $\Omega_b$" + "\n" + r"[km s$^{-1}$ kpc$^{-1}$]")
    leg = a1.legend(loc="upper left", frameon=True, fancybox=True, framealpha=0.85, edgecolor="none", facecolor="white", handletextpad=0.3,
                    borderaxespad=0.4)
    leg.set_zorder(10)
    a1.text(0.96, 0.04, "(a)", transform=a1.transAxes, ha="right", va="bottom", fontsize=13, fontweight="bold", color=INK)

    a2.fill_between(R, q[0], q[2], color=BLUE, alpha=0.25, lw=0, label="recovered 16–84%")
    a2.plot(R, q[1], color=BLUE, lw=2.0, label="recovered median")
    a2.plot(R, truth, color=INK, lw=1.8, ls="--", label="truth")
    a2.axvline(6.0, color=INK_2, lw=0.8, ls=":")
    a2.set_xlim(0, min(8.0, R.max()))
    a2.set_ylim(0, max(0.95, 1.35 * np.nanmax(q[2])))            # room above the band (peak 16-84% top ~0.67) for the legend and label
    a2.set_xlabel(r"$R$ [kpc]")
    a2.set_ylabel(r"$A_2 / A_0$")
    leg2 = a2.legend(loc="upper right", bbox_to_anchor=(1.0, 0.88), frameon=True, fancybox=True, framealpha=0.85, edgecolor="none",
                     facecolor="white", fontsize=10, handlelength=1.5, borderaxespad=0.2, borderpad=0.3, labelspacing=0.3)
    leg2.set_zorder(10)                                 # below the panel label, in the empty space above the curves at R > 5.5
    a2.text(0.03, 0.96, "(b) N-body $t = 7$", transform=a2.transAxes, ha="left", va="top", fontsize=10.5, color=INK)
    fig.align_ylabels([a1, a2])
    out = savefig(fig, FIG)
    fig.savefig(out.with_suffix(".pdf"))
    print(f"saved {out.with_suffix('.pdf').name}")


if __name__ == "__main__":
    main()
