"""What the DR4-readmitted Mira candidates change in the paper's density and kinematic maps: the original catalogue against the new sample.

Asked by the user (2026-12-16): "Update the density and kinematic map plots with our new sample". This prints the comparison for the
PROGRESS entry, from the files both versions were made from (no recomputation):
  density figure: the figure sample (in_distribution_figure_sample) of both positions files, by region (R < 5 kpc, |b| < 2 deg, |z| < 1 kpc,
    the far-side plane 1 < x < 8, |z| < 0.25), and the readmitted share;
  kinematic maps: the cached maps (data/dr4_mira_bar_kinematic_maps_{gaussian_kernel,adaptive_bins}_outliers_removed[_plus_dr4_readmitted].npz):
    <v_R> m = 2 at R 1-4 kpc, the per-ring noise at R 6-10 kpc, mapped nodes, and the median |new - old| of each map inside R < 5 kpc.
Run: python compare_maps_adopted_sample_vs_plus_dr4_readmitted.py
"""
import numpy as np
import pandas as pd

from common import DATA_DIR
from plot_dr4_mira_bar_kinematic_maps_publication import m024, ring_residual_sd

POS = DATA_DIR / "gaia_dr4_orich_mira_selection_positions_with_and_without_rv_lmc_wesenheit0686_relation.csv"
CAT = DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation.csv"
SFX = "_plus_dr4_readmitted"


def main():
    for nm, f in (("original", POS), ("new", POS.with_name(POS.stem + SFX + ".csv"))):
        p = pd.read_csv(f, low_memory=False)
        g = p[p.in_distribution_figure_sample.astype(bool)]
        x, y, z, b = (g[k].to_numpy(float) for k in ["x", "y", "z", "b"])
        R = np.hypot(x, y)
        ra = g["dr4_readmitted"].astype(bool).to_numpy() if "dr4_readmitted" in g else np.zeros(len(g), bool)
        regs = {"all": np.ones(len(g), bool), "R < 5": R < 5, "|b| < 2": np.abs(b) < 2, "|z| < 1": np.abs(z) < 1,
                "far-side plane": (x > 1) & (x < 8) & (np.abs(z) < 0.25)}
        print(f"density figure, {nm}: " + "; ".join(f"{k} {m.sum():,}" + (f" (readmitted {100 * ra[m].mean():.1f}%)" if ra.any() else "")
                                                     for k, m in regs.items()))
    for nm, f in (("original", CAT), ("new", CAT.with_name(CAT.stem + SFX + ".csv"))):
        c = pd.read_csv(f, usecols=["in_galactic_6d_sample", "z", "R"], low_memory=False)
        g = c[c.in_galactic_6d_sample.astype(bool)]
        print(f"6D sample, {nm}: {len(g):,}; |z| < 3: {int((g.z.abs() < 3).sum()):,}; R < 5, |z| < 3: {int(((g.z.abs() < 3) & (g.R < 5)).sum()):,}")
    for b in ("gaussian_kernel", "adaptive_bins"):
        old = np.load(DATA_DIR / f"dr4_mira_bar_kinematic_maps_{b}_outliers_removed.npz")
        new = np.load(DATA_DIR / f"dr4_mira_bar_kinematic_maps_{b}_outliers_removed{SFX}.npz")
        for nm, f in (("original", old), ("new", new)):
            X, Y = np.meshgrid(f["c"], f["c"], indexing="ij")
            a, ph = m024(X, Y, f["vR"], 1, 4)
            print(f"{b}, {nm}: <v_R> m = 2 (R 1-4) {a:.1f} km/s at {ph:+.1f} deg; noise R 6-10: "
                  + ", ".join(f"{k} {ring_residual_sd(X, Y, f[k]):.3g}" for k in ["vR", "dvphi", "sigR", "frac"])
                  + f"; mapped nodes {int(np.isfinite(f['vR']).sum()):,}")
        if old["c"].shape == new["c"].shape and np.allclose(old["c"], new["c"]):
            X, Y = np.meshgrid(new["c"], new["c"], indexing="ij")
            m = (np.hypot(X, Y) < 5) & np.isfinite(old["vR"]) & np.isfinite(new["vR"])
            print(f"  median |new - old| inside R < 5 kpc: " + ", ".join(f"{k} {np.nanmedian(np.abs(new[k][m] - old[k][m])):.2g}"
                                                                         for k in ["vR", "dvphi", "sigR", "frac"]))


if __name__ == "__main__":
    main()
