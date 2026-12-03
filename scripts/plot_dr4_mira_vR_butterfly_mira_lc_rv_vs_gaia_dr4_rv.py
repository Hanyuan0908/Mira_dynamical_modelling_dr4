"""Mira v_R butterfly with our (mira_lc) line-of-sight velocities against Gaia DR4's own RVs, Miras only (user, 2026-12-03: "show a
plot of our RV and DR4 RV comparison as in this plot [dr4_mira_mira_lc_vlos_vR_butterfly_vs_gaia_rv_and_lalpv] but for Mira vR only";
and "don't just show |z| < 1").

Data: the maps' 6D table with the adopted distances (data/gaia_dr4_mira_6d_mira_lc_vlos_v2_lmc_wesenheit0686_relation.csv; identical 6D
to the final catalogue), d < 30 kpc, |z| < --zmax (default 3 kpc). Gaia RV version: the same positions and proper motions with Gaia
DR4 radial_velocity_single (valid) minus the maser offset (columns v_los_gaia, vx_gaia, vy_gaia, vR_gaia of that table).
Panels: (a) every Mira, mira_lc RV; (b) the Miras with a valid Gaia RV, mira_lc RV; (c) the same stars, Gaia RV; (d) the v_R m = 2
amplitude per 1 kpc ring for the three. The m = 2 fit is the one of the original figure (test_dr4_mira_vR_quadrupole_vs_osarg.m2:
per-star least squares of v_R on m = 0, 2, 4 at R 1-4 kpc, node 45 deg behind the maximum, 200 bootstraps), with its |z| cut set to
--zmax. Mean v_R in 0.4 kpc pixels with >= 5 stars; coolwarm.
Figure: figures/gaia_dr4_lpv/dr4_mira_vR_butterfly_mira_lc_rv_vs_gaia_dr4_rv_same_stars_lmc_wesenheit0686_relation_zmax<z>.png
--simple (user, 2026-12-03: "The upper right panel is not needed! Just make a simple two panel plot without all the annotation words";
titles "Our Mira RV" and "Gaia DR4 Mira RV"): panels (a) and (c) only, one shared colour bar, no numbers or footnote ->
  figures/gaia_dr4_lpv/dr4_mira_vR_butterfly_our_rv_vs_gaia_dr4_rv_two_panel_lmc_wesenheit0686_relation_zmax<z>.png
Run: python scripts/plot_dr4_mira_vR_butterfly_mira_lc_rv_vs_gaia_dr4_rv.py [--zmax 3] [--simple]
"""
import argparse

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import ACCENT, INK_2, INK_MUTED, DATA_DIR, set_style, savefig
import test_dr4_mira_vR_quadrupole_vs_osarg as q2
from dr4_mira_6d_and_kinematic_maps_mira_lc_vlos import face_map, decorate, robust_sd, BAR_DEG
from plot_dr4_mira_face_on_maps_m_above_0_residuals import CMAP, NO_DATA_CW

TABLE = DATA_DIR / "gaia_dr4_mira_6d_mira_lc_vlos_v2_lmc_wesenheit0686_relation.csv"
PIX, NMIN = 0.4, 5
GREY = INK_MUTED


def simple_figure(ours, gaia, zmax):
    set_style()
    k2 = int(np.ceil(8 / PIX))
    e2 = (np.arange(-k2, k2 + 2) - 0.5) * PIX
    fig, axs = plt.subplots(1, 2, figsize=(14.5, 6.9), constrained_layout=True)
    for ax, df, title in [(axs[0], ours, "Our Mira RV"), (axs[1], gaia, "Gaia DR4 Mira RV")]:
        mp = face_map(df, "vR", e2, "mean", nmin=NMIN)
        ax.set_facecolor(NO_DATA_CW)
        im = ax.pcolormesh(e2, e2, mp.T, cmap=CMAP, vmin=-60, vmax=60, rasterized=True)
        decorate(ax, 8)
        ax.set_title(title, fontsize=17, fontweight="bold", loc="center")
        print(f"  {title}: {len(df):,} stars, {int(np.isfinite(mp).sum())} pixels")
    axs[1].set_ylabel("")
    fig.colorbar(im, ax=axs, fraction=0.03, pad=0.02, label=r"mean $v_R$ (km/s)")
    savefig(fig, f"gaia_dr4_lpv/dr4_mira_vR_butterfly_our_rv_vs_gaia_dr4_rv_two_panel_lmc_wesenheit0686_relation_zmax{zmax:g}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--zmax", type=float, default=3.0)
    ap.add_argument("--simple", action="store_true", help="two panels (our RV, all Miras | Gaia DR4 RV), titles only")
    a = ap.parse_args()
    q2.Z_CUT = a.zmax
    t = pd.read_csv(TABLE, low_memory=False)
    t = t[np.isfinite(t["d_kpc"]) & (t["d_kpc"] < 30) & (t["z"].abs() < a.zmax)].copy()
    same = t[np.isfinite(t["vR_gaia"])].copy()
    gaia = same.assign(vx=same["vx_gaia"], vy=same["vy_gaia"], vR=same["vR_gaia"])
    print(f"{TABLE.name}: d < 30, |z| < {a.zmax:g}: {len(t):,} Miras; with a valid Gaia DR4 RV: {len(same):,} ({100 * len(same) / len(t):.1f}%)")
    dv = (same["v_los_gaia"] - same["V0"]).to_numpy()
    print(f"  Gaia RV - mira_lc V0, same stars: median {np.median(dv):+.2f}, robust sd {robust_sd(dv):.2f} km/s; |diff| > 20 km/s: "
          f"{100 * np.mean(np.abs(dv) > 20):.1f}%, > 50 km/s: {100 * np.mean(np.abs(dv) > 50):.1f}%")
    dvr = (same["vR_gaia"] - same["vR"]).to_numpy()
    print(f"  v_R(Gaia RV) - v_R(mira_lc): median {np.median(dvr):+.2f}, robust sd {robust_sd(dvr):.2f} km/s")
    if a.simple:
        simple_figure(t, gaia, a.zmax)
        return
    cases = [("Miras, mira_lc RV, all", t, "(a) every Mira, our (mira_lc) RV"),
             ("Miras with a Gaia RV, mira_lc RV", same, "(b) Miras with a valid Gaia DR4 RV, our RV"),
             ("same stars, Gaia DR4 RV", gaia, "(c) the same stars, Gaia DR4 RV")]
    res, ring = {}, {}
    print(f"v_R m = 2 at R 1-4 kpc, |z| < {a.zmax:g}:")
    for lab, df, _ in cases:
        qa, qn, qf = q2.m2(df, 1, 4), q2.m2(df[df["x"] < 0], 1, 4), q2.m2(df[df["x"] > 0], 1, 4)
        res[lab] = (qa, qn, qf)
        ring[lab] = [q2.m2(df, r0, r0 + 1, nboot=100) for r0 in range(0, 6)]
        print(f"  {lab}: N {qa['N']:,}; {qa['amp']:.1f} +- {qa['amp_err']:.1f} @ {qa['node']:+.1f} +- {qa['node_err']:.1f}; near {qn['amp']:.1f} +- "
              f"{qn['amp_err']:.1f} @ {qn['node']:+.0f}; far {qf['amp']:.1f} +- {qf['amp_err']:.1f} @ {qf['node']:+.0f}")
        print("     rings: " + "; ".join(f"R {r0}-{r0 + 1}: {q['amp']:.1f} +- {q['amp_err']:.1f} @ {q['node']:+.0f}" for r0, q in zip(range(6), ring[lab])))
    q2.Z_CUT = 1.0
    for lab, df, _ in cases:
        qa = q2.m2(df, 1, 4)
        print(f"  for reference, |z| < 1: {lab}: N {qa['N']:,}; {qa['amp']:.1f} +- {qa['amp_err']:.1f} @ {qa['node']:+.1f}")

    set_style()
    fig, axs = plt.subplots(2, 2, figsize=(15.5, 14.0))
    k2 = int(np.ceil(8 / PIX))
    e2 = (np.arange(-k2, k2 + 2) - 0.5) * PIX
    for ax, (lab, df, title) in zip([axs[0, 0], axs[0, 1], axs[1, 0]], cases):
        mp = face_map(df, "vR", e2, "mean", nmin=NMIN)
        ax.set_facecolor(NO_DATA_CW)
        im = ax.pcolormesh(e2, e2, mp.T, cmap=CMAP, vmin=-60, vmax=60, rasterized=True)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label=r"mean $v_R$ (km/s)")
        decorate(ax, 8)
        qa, qn, qf = res[lab]
        ax.set_title(f"{title}, |z| < {a.zmax:g} kpc, N {len(df):,}\nm = 2 at R 1–4: {qa['amp']:.1f} ± {qa['amp_err']:.1f} km/s at {qa['node']:+.0f}°; "
                     f"near {qn['amp']:.1f} at {qn['node']:+.0f}°, far {qf['amp']:.1f} at {qf['node']:+.0f}°", loc="left")
    ax = axs[1, 1]
    rc = np.arange(0.5, 6.0, 1.0)
    for (lab, col, mk, ls, mfc, off) in [("Miras, mira_lc RV, all", ACCENT, "o", "-", ACCENT, -0.04),
                                         ("Miras with a Gaia RV, mira_lc RV", ACCENT, "o", "--", "white", 0.0),
                                         ("same stars, Gaia DR4 RV", GREY, "s", "-", GREY, 0.04)]:
        amp = np.array([r["amp"] for r in ring[lab]])
        err = np.array([r["amp_err"] for r in ring[lab]])
        node = np.array([r["node"] for r in ring[lab]])
        ax.errorbar(rc + off, amp, yerr=err, color=col, marker=mk, mfc=mfc, ms=7, lw=1.6, ls=ls, capsize=2, label=lab)
        for x_, y_, n_ in zip(rc + off, amp, node):
            ax.annotate(f"{n_:+.0f}°", (x_, y_), textcoords="offset points", xytext=(6, 4), fontsize=7, color=col)
    ax.set_ylim(bottom=0)
    ax.set_xlabel("R ring (kpc)")
    ax.set_ylabel(fr"$\langle v_R\rangle$ m = 2 amplitude (km/s), |z| < {a.zmax:g} kpc")
    ax.set_title("(d) m = 2 amplitude per 1 kpc ring (labels: node angle)", loc="left")
    ax.legend(fontsize=9)
    fig.text(0.01, 0.003, f"Mean v_R in {PIX:g} kpc pixels with ≥ {NMIN} stars (dark grey: fewer). Distances: LMC W = Ks − 0.686 (J − Ks) relation. "
             "Gaia RVs: radial_velocity_single (valid) minus the maser offset, same distances and proper motions. "
             f"Dashed: bar major axis at {BAR_DEG:g}°.", fontsize=8, color=INK_2)
    fig.tight_layout(rect=(0, 0.015, 1, 1))
    savefig(fig, f"gaia_dr4_lpv/dr4_mira_vR_butterfly_mira_lc_rv_vs_gaia_dr4_rv_same_stars_lmc_wesenheit0686_relation_zmax{a.zmax:g}")


if __name__ == "__main__":
    main()
