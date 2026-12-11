"""Paper figure (single column): how good are our Mira line-of-sight velocities? (user, 2026-12-11: "Show two panels: on the top,
vlos_recovered vs vlos_truth, and use different colour for our vlos and Gaia DR4 published vlos. The bottom panel shows the delta_V vs G_RVS,
and again show the dispersion. As this is a single column plot, make the word larger")

Truth: the systemic velocity of OH / SiO maser Miras (mira_lc release v2 column maser_v_sys; 753 maser Miras in the release).
Recovered:
  ours      release v2 v0 of the reliable stars (flag == 0): 637;
  Gaia DR4  the published radial_velocity_single where radial_velocity_single_is_valid (gaiadr4_lpv_rvs.fits, matched on the release's own
            source_id; NOT shifted by our +7 km/s maser offset): 259.
G_RVS: release column g_rvs (Gaia DR4 external_apparent_grvs).
Bottom: Delta V = recovered - maser; per G_RVS bin the median +- robust sd (1.4826 MAD) as error bars; overall median and robust sd in the
legend; stars beyond the y range drawn as triangles on the edge (both panels). Binned points only for bins with >= 10 stars and a median
inside the plotted range (Gaia DR4 at G_RVS 13-14: 5 stars; 14-15.5: median -121 km/s; both left to the points and triangles). Statistics are also printed for the hold-out masers (split == holdout, not
used by our zero point) and for the stars with both velocities.
Figure: figures/paper/dr4_mira_line_of_sight_velocity_validation_against_maser_systemic_velocities.{png,pdf}
Run: python scripts/plot_mira_vlos_validation_against_masers.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import ACCENT, INK, INK_2, set_style, savefig
from select_galactic_field_orich_miras_gaia_2mass import read_dr4_columns
from plot_mira_selection_lmc_period_amplitude_and_pl_relation import scatter_with_edges

V2 = Path.home() / "Library/CloudStorage/Dropbox/python_script/mira_lc/data/dr4_rv/release/dr4_mira_vlos_v2_final_20261203/dr4_mira_vlos_v2.csv"
C_OURS, C_GAIA = ACCENT, "#2f6fbf"
G_BINS = [5.0, 10.0, 11.0, 12.0, 13.0, 14.0, 15.5]
DV_LIM = 20.0                                                  # lower panel +-20 km/s (user, 2026-12-11; was +-45)
FIG = "paper/dr4_mira_line_of_sight_velocity_validation_against_maser_systemic_velocities"


def rsd(x):
    x = np.asarray(x, float)
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def main():
    v = pd.read_csv(V2, usecols=["source_id", "g_rvs", "v0", "flag", "maser_v_sys", "split"])
    m = v[np.isfinite(v["maser_v_sys"])].copy()
    m["source_id"] = m["source_id"].astype(np.int64)
    g = read_dr4_columns("gaiadr4_lpv_rvs.fits", m["source_id"], ["radial_velocity_single", "radial_velocity_single_is_valid"])
    m = m.merge(g, on="source_id", how="left")
    ours = (m["flag"] == 0).to_numpy()
    gaia = m["radial_velocity_single_is_valid"].astype(str).str.lower().isin(["true", "1"]).to_numpy()
    m["dv_ours"] = m["v0"] - m["maser_v_sys"]
    m["dv_gaia"] = m["radial_velocity_single"] - m["maser_v_sys"]
    print(f"maser Miras in the release: {len(m)} (matched to the DR4 RV table: {m['radial_velocity_single_is_valid'].notna().sum()}); "
          f"ours reliable {ours.sum()}, Gaia DR4 valid {gaia.sum()}, both {(ours & gaia).sum()}")
    stats = {}
    for lab, sel in [("all", np.ones(len(m), bool)), ("hold-out", (m["split"] == "holdout").to_numpy()), ("both velocities", ours & gaia)]:
        a, b = m.loc[sel & ours, "dv_ours"], m.loc[sel & gaia, "dv_gaia"]
        stats[lab] = (len(a), np.median(a), rsd(a), len(b), np.median(b), rsd(b))
        print(f"  {lab}: ours N {len(a)}, median {np.median(a):+.2f}, robust sd {rsd(a):.2f}, |dV| > 20 km/s {np.mean(np.abs(a) > 20):.3f} | "
              f"Gaia N {len(b)}, median {np.median(b):+.2f}, robust sd {rsd(b):.2f}, |dV| > 20 km/s {np.mean(np.abs(b) > 20):.3f}")
    gc = 0.5 * (np.array(G_BINS[1:]) + np.array(G_BINS[:-1]))
    rows = []
    for lo, hi in zip(G_BINS[:-1], G_BINS[1:]):
        k = (m["g_rvs"] >= lo) & (m["g_rvs"] < hi)
        a, b = m.loc[k & ours, "dv_ours"], m.loc[k & gaia, "dv_gaia"]
        rows.append((len(a), np.median(a) if len(a) else np.nan, rsd(a) if len(a) >= 5 else np.nan,
                     len(b), np.median(b) if len(b) else np.nan, rsd(b) if len(b) >= 5 else np.nan))
        print(f"  G_RVS {lo}-{hi}: ours N {len(a):3d} median {rows[-1][1]:+6.2f} sd {rows[-1][2]:5.2f} | Gaia N {len(b):3d} median {rows[-1][4]:+6.2f} sd {rows[-1][5]:5.2f}")
    rows = np.array(rows)

    set_style()
    plt.rcParams.update({"axes.labelsize": 15, "xtick.labelsize": 13, "ytick.labelsize": 13, "legend.fontsize": 11.5})
    # explicit placement (inches) so both frames share the same left and right edges (user, 2026-12-11: "The frame are not aligned"); the
    # lower panel is thinner and has no legend (user: "remove the words in the lower panel and make it thinner")
    W, left, right, bot, h2, gap, top = 3.6, 0.86, 0.12, 0.58, 1.15, 0.62, 0.08
    w = W - left - right
    H = bot + h2 + gap + w + top
    fig = plt.figure(figsize=(W, H))
    a2 = fig.add_axes([left / W, bot / H, w / W, h2 / H])
    a1 = fig.add_axes([left / W, (bot + h2 + gap) / H, w / W, w / H])
    lim = np.ceil(np.nanmax(np.abs(m.loc[ours | gaia, "maser_v_sys"])) / 50) * 50
    a1.plot([-lim, lim], [-lim, lim], color=INK_2, lw=1.0, ls="--", zorder=1)
    n_top = 0
    for col, key, sel, lab, zo in [(C_GAIA, "radial_velocity_single", gaia, f"Gaia DR4 ($N$ = {gaia.sum()})", 2),
                                   (C_OURS, "v0", ours, f"This work ($N$ = {ours.sum()})", 3)]:
        n_top += scatter_with_edges(a1, m.loc[sel, "maser_v_sys"].to_numpy(), m.loc[sel, key].to_numpy(), -lim, lim, s=9, color=col, alpha=0.65,
                                    lw=0, zorder=zo, label=lab)
    print(f"top panel: stars beyond |v_los| = {lim:g} km/s (edge triangles): {n_top}")
    a1.set_xlim(-lim, lim)
    a1.set_ylim(-lim, lim)
    a1.set_aspect("equal")
    tk = np.arange(-lim, lim + 1, 100)
    a1.set_xticks(tk)
    a1.set_yticks(tk, [""] + [f"{v:g}".replace("-", "$-$") for v in tk[1:]])   # blank the lowest y label: it touched the x label at the corner
    a1.set_xlabel(r"$v_\mathrm{sys}$ (maser) [km s$^{-1}$]")
    a1.set_ylabel(r"$v_\mathrm{los}$ [km s$^{-1}$]")
    leg = a1.legend(loc="upper left", frameon=True, fancybox=True, framealpha=0.8, edgecolor="none", facecolor="white", handletextpad=0.2,
                    borderaxespad=0.4, borderpad=0.35, markerscale=1.8)      # white semi-transparent box (user, 2026-12-11: "hard to read")
    leg.set_zorder(10)

    s_all = stats["all"]
    n_out = 0
    for col, key, sel, lab in [(C_GAIA, "dv_gaia", gaia, f"Gaia DR4: {s_all[4]:+.1f} $\\pm$ {s_all[5]:.1f}"),
                               (C_OURS, "dv_ours", ours, f"This work: {s_all[1]:+.1f} $\\pm$ {s_all[2]:.1f}")]:
        n_out += scatter_with_edges(a2, m.loc[sel, "g_rvs"].to_numpy(), m.loc[sel, key].to_numpy(), -DV_LIM, DV_LIM, s=8, color=col, alpha=0.45, lw=0,
                                    zorder=2)
    # only our binned median +- robust sd (user, 2026-12-11: "remove the blue dot with black edges in the lower panel. We don't need to
    # label their median and error"); Gaia's binned values stay in the printout
    for (col, med_i, sd_i, dx, lab) in [(C_OURS, 1, 2, 0.0, f"This work: {s_all[1]:+.1f} $\\pm$ {s_all[2]:.1f}")]:
        n_i = 3 if med_i == 4 else 0
        ok = np.isfinite(rows[:, sd_i]) & (rows[:, n_i] >= 10) & (np.abs(rows[:, med_i]) < DV_LIM)   # bins with >= 10 stars, median in range
        a2.errorbar(gc[ok] + dx, rows[ok, med_i], yerr=rows[ok, sd_i], fmt="o", ms=6, color=col, mec=INK, mew=0.8, ecolor=col, elinewidth=2.2,
                     capsize=3.5, capthick=2.0, zorder=5, label=lab)
    a2.axhline(0, color=INK_2, lw=1.0, ls="--", zorder=1)
    a2.set_ylim(-DV_LIM, DV_LIM)
    a2.set_xlim(G_BINS[0], G_BINS[-1])
    a2.set_xlabel(r"$G_\mathrm{RVS}$ [mag]")
    a2.set_ylabel(r"$\Delta V$ [km s$^{-1}$]")
    a2.set_yticks([-20, -10, 0, 10, 20])
    fig.align_ylabels([a1, a2])
    print(f"stars beyond |Delta V| = {DV_LIM:g} km/s (edge triangles): {n_out}")
    out = savefig(fig, FIG)
    fig.savefig(out.with_suffix(".pdf"))
    print(f"saved {out.with_suffix('.pdf').name}")


if __name__ == "__main__":
    main()
