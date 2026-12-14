"""How should DR4's v_R excess be contoured so that the Beret shows as clearly as in Dillamore et al. (2025) Fig. 4?

Asked by the user (2026-12-14): "Can we change the plotting style to make Beret more prominate, similar to Dillamore et al. 2025. How did they
draw the contour that makes Beret so prominant?"
What Dillamore et al. did (arXiv:2503.02926, read from the source): Fig. 3 shows n_antisym = n(v_R) - n(-v_R) (positive part) as grey pixels
and, separately, a binomial test in 20 km/s bins (p < 0.01). Their Fig. 4 data panel draws contours of the positive antisymmetric part
WITHOUT the significance mask, smooth, on log-spaced levels: the Beret carries ~5 levels and noise islands appear at L_z < 0 (their figure).
Our paper panels: 10 km/s pixels, Gaussian smoothing 0.8 px, ONLY pixels with p < 0.01 in 8-connected islands >= 4 px, 20 log levels over
4 decades below the Hercules peak; the Beret keeps 5 pixels and its peak (21 stars) is 2.2e-4 of Hercules, i.e. 1-2 levels.
Styles compared (DR4, |R - R0| < 1 kpc volume, 10 km/s grid):
  A current;
  B Dillamore-like: smoothing 1.5 px (15 km/s), no significance mask, 20 log levels over 5 decades;
  C as B but the significance from 20 km/s bins (2 x 2 rebinned counts, binomial p < 0.05) and islands >= 4 px kept;
  D as B but a noise floor: levels start at 3 x the rms of the smoothed antisymmetric map in a region with no known feature
    (v_R 200-400, L_z/R0 -150 to -60, i.e. retrograde outward-moving halo);
  E as B, weighted by the 20 km/s significance mask (p < 0.01, islands >= 2 coarse cells) smoothed by 1 px (soft edges);
  G ADOPTED for the paper (plot_paper_dillamore_style_resonances_dr4_vs_best_model.excess_dillamore2025_style): smoothing 1 px (10 km/s),
    kept where our 10 km/s test OR their 20 km/s test passes, soft edges, 5 decades.
Also: levels reached by the Hat arc (v_R 40-160, L_z/R0 265-305) and the share of each feature inside its resonance at Omega_b 33.0.
Numbers: levels reached at the Beret peak (box v_R -330..-240, L_z/R0 0..70) and at Iphicles; drawn area outside the feature boxes
(% of the plane with L_z/R0 < 120, where only Iphicles and the Beret are expected).
Out: figures/contour_style_options_for_beret_prominence_dr4_vR_excess.png, results/contour_style_options_for_beret_prominence.json
"""
import json

import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import gaussian_filter, label
from scipy.stats import binom

import dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models as D
import plot_paper_dillamore_style_resonances_dr4_vs_best_model as F
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
from common import FIG_DIR, INK, RESULTS_DIR, rel, set_style
from plot_bar_trapping_regions_omega32p9_vs_35_on_dr4 import shares

BOXES = {"Beret": ((-330, -240), (0, 70)), "Iphicles": ((-200, -40), (0, 100))}
NOISE = ((200, 400), (-150, -60))


def sig20(n, p_cut=0.05, min_cells=1):
    """Binomial p of n(v_R) > n(-v_R) in 2 x 2 rebinned (20 km/s) cells, mapped back to the 10 km/s grid; islands >= min_cells coarse
    cells (8-connected)."""
    nv, nl = n.shape
    m = np.pad(n, ((0, 0), (0, nl % 2)))
    r = m.reshape(nv // 2, 2, m.shape[1] // 2, 2).sum(axis=(1, 3))
    p = binom.sf(np.round(r) - 1, np.round(r + r[::-1]), 0.5)
    kc = p < p_cut
    lab, k = label(kc, structure=np.ones((3, 3)))
    size = np.bincount(lab.ravel(), minlength=k + 1)
    kc &= size[lab] >= min_cells
    return np.repeat(np.repeat(kc, 2, 0), 2, 1)[:, :nl]


def style_maps(n, xc, yc):
    out = {}
    out["A current (10 km/s, p < 0.01 mask, 4 decades)"] = (F.excess(n), 4.0)
    s = gaussian_filter(n, 1.5)
    anti = np.clip(s - s[::-1], 0, None)
    out["B Dillamore-like (15 km/s smoothing, no mask, 5 decades)"] = (anti, 5.0)
    out["C as B, masked by 20 km/s significance (p < 0.05)"] = (np.where(sig20(n, 0.05, 1), anti, 0.0), 5.0)
    nb = ((xc >= NOISE[0][0]) & (xc < NOISE[0][1]))[:, None] & ((yc >= NOISE[1][0]) & (yc < NOISE[1][1]))[None, :]
    a_full = s - s[::-1]
    floor = 3.0 * np.sqrt(np.mean(a_full[nb] ** 2))
    out["D as B, levels from a 3 x noise floor"] = (anti, ("floor", floor))
    # soft mask edges: the 20 km/s mask smoothed by 1 px (10 km/s) and used as a weight, so the contours round off instead of following
    # the square cells
    w = gaussian_filter(sig20(n, 0.01, 2).astype(float), 1.0)
    out["E as B, 20 km/s p < 0.01, islands >= 2 cells, soft edges"] = (anti * w, 5.0)
    # ADOPTED (G = F.excess_dillamore2025_style): 10 km/s smoothing, our 10 km/s test OR their 20 km/s test, soft edges. E washes out the
    # narrow Hat arc along the OLR (Hat share at Omega_b 33.0: 0.15); G keeps it (0.69) and the Beret's 6 levels
    exG, _ = F.excess_dillamore2025_style(n)
    out["G adopted: 10 km/s, 10 OR 20 km/s test, soft edges"] = (exG, 5.0)
    return out


def levels_for(ex, spec):
    if isinstance(spec, tuple):
        return np.logspace(np.log10(spec[1]), np.log10(ex.max() * 0.89), 20)
    return ex.max() * np.logspace(-spec, -0.05, 20)


def main():
    C = np.load(P.CACHE)
    n = C["dill_n"].astype(float)
    xc, yc = 0.5 * (D.VB[0][1:] + D.VB[0][:-1]), 0.5 * (D.VB[1][1:] + D.VB[1][:-1])
    low = (yc < 120)[None, :] & np.ones_like(n, bool)
    inbox = np.zeros_like(n, bool)
    for vr, lz in BOXES.values():
        inbox |= ((xc >= vr[0]) & (xc < vr[1]))[:, None] & ((yc >= lz[0]) & (yc < lz[1]))[None, :]
    S = style_maps(n, xc, yc)
    res = {}
    set_style()
    fig, axs = plt.subplots(2, 3, figsize=(14, 7.6), sharex=True, sharey=True, layout="constrained")
    for ax, (nm, (ex, spec)) in zip(axs.ravel(), S.items()):
        lv = levels_for(ex, spec)
        r = {"lowest_level": float(lv[0]), "hercules_peak": float(ex.max())}
        for b, (vr, lz) in BOXES.items():
            m = ((xc >= vr[0]) & (xc < vr[1]))[:, None] & ((yc >= lz[0]) & (yc < lz[1]))[None, :]
            pk = float(ex[m].max())
            r[f"{b}_peak"] = pk
            r[f"{b}_levels_reached"] = int((lv <= pk).sum())
        drawn = ex >= lv[0]
        r["drawn_outside_boxes_pct_of_low_Lz_plane"] = float(100 * (drawn & low & ~inbox).sum() / (low & ~inbox).sum())
        hat = ((xc >= 40) & (xc < 160))[:, None] & ((yc >= 265) & (yc < 305))[None, :]
        r["Hat_arc_levels_reached"] = int((lv <= ex[hat].max()).sum())
        sh = shares(np.load(RESULTS_DIR / "resonance_separatrices_adopted_model_constant_omega33.005_vc_fixed_at_1_posterior_bar.npz"), ex, xc, yc)
        r["shares_at_Omega_33.0"] = sh
        res[nm] = r
        ax.contour(xc, yc, ex.T, levels=lv, colors=INK, linewidths=0.45)
        ax.set_title(nm, fontsize=10)
        ax.text(0.02, 0.02, f"Beret: {r['Beret_levels_reached']} levels, Iphicles: {r['Iphicles_levels_reached']}\n"
                f"noise drawn at L_z/R0 < 120: {r['drawn_outside_boxes_pct_of_low_Lz_plane']:.1f}%", transform=ax.transAxes, fontsize=8.5,
                va="bottom", bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="0.6"))
        ax.set(xlim=(-400, 400), ylim=(-150, 350))
        print(f"{nm:58s} Beret peak {r['Beret_peak']:.1f} -> {r['Beret_levels_reached']:2d} levels; Iphicles {r['Iphicles_levels_reached']:2d}; "
              f"Hat arc {r['Hat_arc_levels_reached']:2d}; Hat share at 33.0 {r['shares_at_Omega_33.0']['Hat / OLR']:.2f}; "
              f"lowest level {r['lowest_level']:.1f}; drawn outside boxes at L_z/R0 < 120: {r['drawn_outside_boxes_pct_of_low_Lz_plane']:.1f}%")
    for ax in axs[1]:
        ax.set_xlabel(r"$v_R$ [km s$^{-1}$]")
    for ax in axs[:, 0]:
        ax.set_ylabel(r"$L_z/R_0$ [km s$^{-1}$]")
    out = FIG_DIR / "contour_style_options_for_beret_prominence_dr4_vR_excess.png"
    fig.savefig(out, dpi=200)
    json.dump(res, open(RESULTS_DIR / "contour_style_options_for_beret_prominence.json", "w"), indent=1)
    print(f"saved {rel(out)}")


if __name__ == "__main__":
    main()
