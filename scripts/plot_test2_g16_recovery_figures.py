"""Final figures of the G < 16 Test 2 re-run (36k-star mocks, 12.5% distance error, fixed trial families),
white background, for every galaxy finished so far.

1. Pattern speed recovered against the truth, with the fractional bias beside it: N-body snapshots as blue circles,
   Auriga galaxies as orange diamonds (layout of figures/presentation/pattern_speed_recovered_vs_true_nbody_and_
   auriga_12p5pct_black.png, the same two colours). Posterior: --grid's T1 chains (default geo20, the geometric 20-ring grid, user 2026-11-30; or the default grid), from
   compare_grid_strategies.py (median and 16-84%). Truths as in summarise_test2_g16_rerun.py: the finite-difference
   Omega_b for the N-body snapshots, omega_truth for Auriga.
2. The bar strength profile A2/A0(R) of the midplane density, one panel per galaxy: the truth (the trial family at
   bar_frac = S = 1, the galaxy's own potential) against the trial potential rebuilt at n draws of the same T1
   posterior (median and 16-84%), as plot_bar_strength_profile_recovery.py measures it (a2_over_a0). That script
   used the old runs' sqrt(2N) emulator posterior and added a phi_b-prior band; here there is one band, at T1.
   The profile depends only on (S, bar_frac). The fitted range, R < 6 kpc, is marked.

Colours: blue #3987e5 and orange #d95926 as in the talk version, plus different markers; on white their contrast is
3.6 and 3.9 (graphics need 3).

Usage: python plot_test2_g16_recovery_figures.py [--grid geo20|default] [--n-draw 300] [--workers 10]
       [--galaxies t7 au17 ...] [--skip-profiles]
File names carry "_geometric20_grid" for the geo20 posterior; the default-grid versions keep the plain names.
Figures: figures/key_results_12p5pct/test2_g16_rerun_pattern_speed_recovered_vs_true_nbody_and_auriga.png
         figures/key_results_12p5pct/test2_g16_rerun_bar_strength_profile_A2_over_A0_truth_vs_recovered.png
Tables:  results/test2_g16_axifix_bar_strength_profiles.npz (curves), results/test2_g16_axifix_bar_strength_peaks.csv
"""
import argparse
import json
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import RESULTS_DIR, set_style, savefig, rel, INK, INK_2, INK_MUTED
import summarise_test2_g16_rerun as summ

BLUE, ORANGE = "#3987e5", "#d95926"
BLUE_DARK, ORANGE_DARK = "#184f95", "#8f3412"
LIM = (12.0, 72.0)
# which Fourier grid's T1 posterior is shown: chains key, summary label, file-name suffix, words for the figure
GRIDS = {"geo20": ("_geo20_z2_dz2", "geo20", "_geometric20_grid", "geometric 20-ring grid, one layer |z| < 2 kpc"),
         "default": ("default", "default", "", "default grid, 0.3 kpc rings, 3 layers")}
G = dict(zip(("chain", "summary", "suffix", "words"), GRIDS["geo20"]))


def label(g):
    return f"N-body t = {g[1:]}" if not g.startswith("au") else f"Auriga {g[2:]}"


def plot_recovery(t):
    d = t[t.grid == G["summary"]]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13.0, 5.6), gridspec_kw=dict(wspace=0.28))
    a1.plot(LIM, LIM, ls=(0, (5, 4)), color=INK_2, lw=1.1, zorder=1)
    a2.axhspan(-5, 5, color="#f0efec", lw=0, zorder=0)
    a2.axhline(0, ls=(0, (5, 4)), color=INK_2, lw=1.1, zorder=1)
    a2.text(LIM[0] + 0.8, 5.4, "±5%", color=INK_2, fontsize=11, ha="left", va="bottom")
    for suite, color, marker, ms, name in (("N-body", BLUE, "o", 8.5, "N-body snapshots"),
                                           ("Auriga", ORANGE, "D", 8.0, "Auriga galaxies")):
        s = d[d.suite == suite]
        if len(s) == 0:
            continue
        x, m, lo, hi = s.truth.values, s.Om_p50.values, s.Om_p16.values, s.Om_p84.values
        bias = 100 * (m / x - 1)
        inside = int(s.Om_inside.sum())
        lab = (f"{name} ({len(s)}): mean |bias| {np.mean(np.abs(bias)):.1f}%, "
               f"truth inside 16–84% in {inside}/{len(s)}")
        kw = dict(fmt=marker, ms=ms, color=color, mfc=color, mec="white", mew=1.4, elinewidth=1.8, capsize=0,
                  zorder=3)
        a1.errorbar(x, m, yerr=[m - lo, hi - m], label=lab, **kw)
        a2.errorbar(x, bias, yerr=[100 * (m - lo) / x, 100 * (hi - m) / x], **kw)
        for xi, bi, g in zip(x, bias, s.galaxy):          # name only the points outside +-5%
            if abs(bi) > 5:
                a2.annotate(label(g), (xi, bi), xytext=(8, 0), textcoords="offset points", fontsize=9,
                            color=INK_2, va="center", zorder=4,
                            bbox=dict(fc="white", ec="none", pad=1.0, alpha=0.9))
    a1.set(xlim=LIM, ylim=LIM, xlabel=r"true $|\Omega_b|$  [km s$^{-1}$ kpc$^{-1}$]",
           ylabel=r"recovered $|\Omega_b|$  [km s$^{-1}$ kpc$^{-1}$]")
    a1.set_aspect("equal")
    b = 100 * (d.Om_p50 / d.truth - 1)
    e = np.r_[100 * (d.Om_p16 / d.truth - 1), 100 * (d.Om_p84 / d.truth - 1)]
    a2.set(xlim=LIM, ylim=(min(-16, e.min() - 1), max(17, e.max() + 1)),
           xlabel=r"true $|\Omega_b|$  [km s$^{-1}$ kpc$^{-1}$]", ylabel=r"bias in $|\Omega_b|$  [%]")
    for a in (a1, a2):
        a.grid(color="#e6e5e0", lw=0.8)
        a.set_axisbelow(True)
        a.tick_params(top=False, right=False, direction="out", length=4)
        for sp in ("top", "right"):
            a.spines[sp].set_visible(False)
    h, lab = a1.get_legend_handles_labels()
    fig.legend(h, lab, loc="upper center", bbox_to_anchor=(0.5, 0.93), ncol=1, handletextpad=0.4, fontsize=11)
    fig.subplots_adjust(top=0.80)
    fig.text(0.5, 0.995, f"Bar pattern speed recovered from G < 16 Mira-like mocks (36k stars, 12.5% distance "
             f"error, Gaia-like selection): {len(d)} of 25 galaxies", ha="center", va="top", color=INK, fontsize=13)
    fig.text(0.5, 0.955, f"posterior median and 16–84%, {G['words']}, at its own temperature T1; "
             f"all galaxies: mean bias {b.mean():+.1f}%, rms {np.sqrt(np.mean(b ** 2)):.1f}%", ha="center",
             va="top", color=INK_2, fontsize=10.5)
    savefig(fig, "key_results_12p5pct/test2_g16_rerun_pattern_speed_recovered_vs_true_nbody_and_auriga" + G["suffix"])
    plt.close(fig)


def one_profile(job):
    g, n_draw, chain = job
    from plot_bar_strength_profile_recovery import a2_over_a0
    run = f"test2_{g}_sf_12p5pct_g16_axifix"
    gal = json.load(open(RESULTS_DIR / run / "run_meta.json"))["galaxy"]
    post = np.load(RESULTS_DIR / run / "grid_strategies_chains.npz")[chain].astype(float)
    idx = np.random.default_rng(7).choice(len(post), n_draw, replace=True)
    curves = np.array([a2_over_a0(gal, post[i, 3], post[i, 2]) for i in idx])
    return g, dict(q=np.nanpercentile(curves, [16, 50, 84], axis=0), truth=a2_over_a0(gal, 1.0, 1.0))


def profiles(gals, n_draw, workers):
    from plot_bar_strength_profile_recovery import R_GRID
    with ProcessPoolExecutor(workers) as ex:
        res = dict(ex.map(one_profile, [(g, n_draw, G["chain"]) for g in gals]))
    rows = []
    fit = (R_GRID >= 1) & (R_GRID <= 6)
    for g in gals:
        q, tr = res[g]["q"], res[g]["truth"]
        k_t, k_m = np.nanargmax(tr), np.nanargmax(q[1])
        rows.append(dict(galaxy=g, peak_truth=tr[k_t], R_peak_truth=R_GRID[k_t], peak_model=q[1][k_m],
                         peak_model_p16=np.nanmax(q[0]), peak_model_p84=np.nanmax(q[2]), R_peak_model=R_GRID[k_m],
                         peak_err_pct=100 * (q[1][k_m] / tr[k_t] - 1),
                         frac_R1to6_truth_inside=np.mean((q[0][fit] <= tr[fit]) & (tr[fit] <= q[2][fit])),
                         band_width_R1to6=np.mean(q[2][fit] - q[0][fit])))
    peaks = pd.DataFrame(rows)
    np.savez_compressed(RESULTS_DIR / f"test2_g16_axifix_bar_strength_profiles{G['suffix']}.npz", R=R_GRID, n_draw=n_draw,
                        **{f"{g}_{k}": v for g in gals for k, v in res[g].items()})
    peaks.to_csv(RESULTS_DIR / f"test2_g16_axifix_bar_strength_peaks{G['suffix']}.csv", index=False)
    print(f"wrote {rel(RESULTS_DIR / ('test2_g16_axifix_bar_strength_peaks' + G['suffix'] + '.csv'))}")
    return R_GRID, res, peaks


def plot_profiles(R, res, peaks, gals, n_draw):
    nc = 5
    nr = int(np.ceil(len(gals) / nc))
    head = 1.0                                              # inches above the panels for titles and legend
    H = 2.75 * nr + head
    fig, AX = plt.subplots(nr, nc, figsize=(3.3 * nc, H), sharex=True)
    AX = np.atleast_2d(AX)
    for i, g in enumerate(gals):
        ax = AX[i // nc][i % nc]
        q, tr = res[g]["q"], res[g]["truth"]
        c, cd = (ORANGE, ORANGE_DARK) if g.startswith("au") else (BLUE, BLUE_DARK)
        ax.fill_between(R, q[0], q[2], color=c, alpha=0.35, lw=0, label="recovered, 16–84%")
        ax.plot(R, q[1], color=cd, lw=1.6, label="recovered, median")
        ax.plot(R, tr, color=INK, lw=1.9, label="truth")
        ax.axvline(6.0, color=INK_MUTED, lw=0.8, ls=(0, (2, 3)))
        top = 1.12 * np.nanmax(np.r_[tr, q[2]])
        ax.set(xlim=(R[0], R[-1]), ylim=(0, top))
        p = peaks.set_index("galaxy").loc[g]
        ax.set_title(label(g), color=INK, fontsize=10)
        ax.text(0.97, 0.95, f"peak: recovered {p.peak_model:.2f}\ntruth {p.peak_truth:.2f} ({p.peak_err_pct:+.0f}%)",
                transform=ax.transAxes, ha="right", va="top", fontsize=8, color=INK_2)
        ax.tick_params(top=False, right=False, labelsize=8)
    for j in range(len(gals), nr * nc):
        AX[j // nc][j % nc].axis("off")
    for j in range(min(nc, len(gals))):                     # x labels on the lowest panel in each column
        last = AX[max(r for r in range(nr) if r * nc + j < len(gals))][j]
        last.set_xlabel("R [kpc]")
        last.xaxis.set_tick_params(labelbottom=True)
    for j in range(nr):
        AX[j][0].set_ylabel(r"$A_2/A_0$ (midplane density)")
    h, lab = AX[0][0].get_legend_handles_labels()
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    h = [Patch(color=BLUE, alpha=0.35), Patch(color=ORANGE, alpha=0.35), Line2D([], [], color=BLUE_DARK, lw=1.6),
         Line2D([], [], color=INK, lw=1.9), Line2D([], [], color=INK_MUTED, lw=0.8, ls=(0, (2, 3)))]
    lab = ["recovered 16–84%, N-body", "recovered 16–84%, Auriga", "recovered median", "truth",
           "edge of the fitted range, R = 6 kpc"]
    fig.legend(h, lab, loc="upper center", bbox_to_anchor=(0.5, 1 - 0.58 / H), ncol=5, fontsize=10)
    fit_cov = peaks.frac_R1to6_truth_inside.mean()
    fig.text(0.5, 1 - 0.08 / H, f"Bar strength profile recovered from the G < 16 mocks (36k stars, 12.5% distance "
             f"error): {len(gals)} of 25 galaxies", ha="center", va="top", color=INK, fontsize=13)
    fig.text(0.5, 1 - 0.38 / H, f"trial potential rebuilt at {n_draw} draws of the T1 posterior ({G['words']}).  "
             f"Peak A2/A0: mean |error| {peaks.peak_err_pct.abs().mean():.0f}%, mean "
             f"{peaks.peak_err_pct.mean():+.0f}%; truth inside the band over {100 * fit_cov:.0f}% of 1–6 kpc",
             ha="center", va="top", color=INK_2, fontsize=10.5)
    fig.tight_layout(rect=(0, 0, 1, 1 - head / H))
    savefig(fig, "key_results_12p5pct/test2_g16_rerun_bar_strength_profile_A2_over_A0_truth_vs_recovered" + G["suffix"])
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n-draw", type=int, default=300)
    ap.add_argument("--workers", type=int, default=10)
    ap.add_argument("--galaxies", nargs="+", default=None)
    ap.add_argument("--skip-profiles", action="store_true")
    ap.add_argument("--grid", choices=list(GRIDS), default="geo20",
                    help="whose T1 posterior to show (user 2026-11-30: the geometric 20-ring grid)")
    args = ap.parse_args()
    G.update(zip(("chain", "summary", "suffix", "words"), GRIDS[args.grid]))
    set_style()
    t = summ.collect()
    if args.galaxies:
        t = t[t.galaxy.isin(args.galaxies)]
    plot_recovery(t)
    if args.skip_profiles:
        return
    gals = [g for g in summ.GALAXIES if g in set(t.galaxy)]
    R, res, peaks = profiles(gals, args.n_draw, args.workers)
    for s, sel in (("N-body", ~peaks.galaxy.str.startswith("au")), ("Auriga", peaks.galaxy.str.startswith("au")),
                   ("all", peaks.galaxy == peaks.galaxy)):
        x = peaks[sel]
        if len(x):
            print(f"{s:7s} n={len(x):2d}  peak A2/A0: mean |error| {x.peak_err_pct.abs().mean():.1f}%  mean "
                  f"{x.peak_err_pct.mean():+.1f}%  truth inside band over {100 * x.frac_R1to6_truth_inside.mean():.0f}% "
                  f"of 1-6 kpc  mean band width {x.band_width_R1to6.mean():.3f}")
    print(peaks.round(3).to_string(index=False))
    plot_profiles(R, res, peaks, gals, args.n_draw)


if __name__ == "__main__":
    os.environ.setdefault("OMP_NUM_THREADS", "2")
    main()
