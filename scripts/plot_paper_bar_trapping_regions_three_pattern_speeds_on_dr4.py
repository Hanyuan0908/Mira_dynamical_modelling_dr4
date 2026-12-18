"""Paper figure: the bar's resonance trapping regions at three pattern speeds, Omega_b 31, 33.7 (this work; final catalogue) and 35, on Gaia DR4's v_R excess
in the v_R - L_z/R0 plane at |R - R0| < 1 kpc. Three panels in a row.

Asked by the user (2026-12-14): "Let's make a paper version of this vR-vphi plane. Make three panels in a row shows Pattern speed of 31,
32.9 (this work), and 35"; then "Remake the resonance plot (or just relabel the middle panel as 33.0). The difference is too small to
matter" -> ONE version, the bar of the final fit WITHOUT the rotation-curve rescaling (S_Vc = 1 posterior medians: Omega_b 33.005,
phi_b 23.38, S_L 1.108, S_A 1.082, v_c x 1 = original Hunter+24, v_c(R0) 228.8); the v_c x 1.026 and the adopted-shape v_c x 1 versions
were deleted.
Background: DR4's positive antisymmetric excess n(v_R) - n(-v_R) in the Dillamore et al. 2025 Fig. 4 volume, drawn in THEIR style
(user, 2026-12-14: "make Beret more prominent, similar to Dillamore et al. 2025"): smoothed 10 km/s, kept where our 10 km/s OR their
20 km/s significance test passes (p < 0.01, soft edges), 20 log levels over 5 decades (plot_paper_dillamore_style_resonances_dr4_vs_best_model.
excess_dillamore2025_style; the styles compared in check_contour_style_beret_prominence.py). The shares use the same map. Trapping regions: that bar, steady at each Omega_b
(resonance_separatrices_adopted_model.py --phib 23.3814 --S 1.108 --f 1.0821 --vc 1.0 --tag _vc_fixed_at_1_posterior_bar); CR, OLR, 1:1.
Style: panel (a) of the paper resonance figure; 7.1 in wide, PNG 400 dpi, units in the titles, no legend title (user, 2026-12-14).
Two contour styles, both kept (user, 2026-12-14: "Let's keep the previous version too, but do try to label Beret more obviously on that
version too"): the Dillamore+25 style above, and the earlier one (only p < 0.01 pixels at 10 km/s, islands >= 4 px, 4 decades:
plot_paper_dillamore_style_resonances_dr4_vs_best_model.excess) with the Beret labelled larger, with an arrow (no ellipse: user, 2026-12-14).
Run: python plot_paper_bar_trapping_regions_three_pattern_speeds_on_dr4.py
Out: figures/paper/bar_trapping_regions_at_three_pattern_speeds_on_dr4_velocity_plane.{png,pdf} (Dillamore+25 style),
     figures/paper/bar_trapping_regions_at_three_pattern_speeds_on_dr4_velocity_plane_significant_pixels_only.{png,pdf} (earlier style),
     results/paper_bar_trapping_regions_at_three_pattern_speeds.json (share of each DR4 feature inside its resonance; not drawn)
"""
import argparse
import json

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from scipy.ndimage import gaussian_filter

import dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models as D
import plot_paper_dillamore_style_resonances_dr4_vs_best_model as F
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
from common import FIG_DIR, INK, RESULTS_DIR, rel, set_style
from plot_bar_trapping_regions_omega32p9_vs_35_on_dr4 import shares

PRE = "resonance_separatrices_adopted_model_constant_omega"
# the bar of the FINAL-catalogue fit (38,303 Miras), S_Vc = 1 + prior medians: Omega_b 33.657, phi_b 24.27, S_L 1.075, S_A 1.072
# (user, 2026-12-18: "We have updated the pattern speed and bar length using a new catalogue. Can you update ... resonance figure");
# before: the 34,990-star fit (TAG "_vc_fixed_at_1_posterior_bar", Omega_b 33.005, phi_b 23.38, S_L 1.108, S_A 1.082)
TAG = "_final_catalogue_vc_fixed_at_1_posterior_bar"
FILES = {"31": PRE + f"31.000{TAG}.npz", "33.7": PRE + f"33.657{TAG}.npz", "35": PRE + f"35.000{TAG}.npz"}
RES = (("CR", "tab:blue"), ("OLR", "tab:orange"), ("1:1", "tab:green"))
FIG = "paper/bar_trapping_regions_at_three_pattern_speeds_on_dr4_velocity_plane"
SFX_STRICT = "_significant_pixels_only"


def main():
    argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    C = np.load(P.CACHE)
    n = C["dill_n"].astype(float)
    xc, yc = 0.5 * (D.VB[0][1:] + D.VB[0][:-1]), 0.5 * (D.VB[1][1:] + D.VB[1][:-1])
    # TWO contour styles, both kept (user, 2026-12-14: "Let's keep the previous version too, but do try to label Beret more obviously on
    # that version too"):
    #   dillamore: Dillamore+25 Fig. 4 style (10 km/s smoothing, 10 OR 20 km/s significance, 5 decades)  -> FIG
    #   significant_pixels_only: the earlier style (10 km/s, p < 0.01 pixels in islands >= 4 px, 4 decades) -> FIG + SFX_STRICT; the
    #     Beret (5 pixels) labelled in (a) by a larger bold label and an arrow (a dashed ellipse around it in every panel was tried and
    #     withdrawn, user 2026-12-14: "remove that dashed circle. That's too weird")
    ex_d, lev_d = F.excess_dillamore2025_style(n)
    ex_s = F.excess(n)
    lev_s = ex_s.max() * np.logspace(-4.0, -0.05, 20)
    styles = {"dillamore2025": (ex_d, lev_d, ""), "significant_pixels_only": (ex_s, lev_s, SFX_STRICT)}
    out = {}
    for st, (ex, _, _) in styles.items():
        out[st] = {om: shares(np.load(RESULTS_DIR / fn), ex, xc, yc) for om, fn in FILES.items()}
        for om, o in out[st].items():
            print(f"{st:24s} Omega_b {om}: " + "; ".join(f"{k} {v:.2f}" if v < 2 else f"{k} {v:.1f}" for k, v in o.items()))
    json.dump(dict(bar="final-catalogue S_Vc = 1 posterior medians (Omega_b 33.657, phi_b 24.27, S_L 1.075, S_A 1.072, v_c x 1)", shares=out["dillamore2025"],
                   shares_significant_pixels_only=out["significant_pixels_only"]),
              open(RESULTS_DIR / "paper_bar_trapping_regions_at_three_pattern_speeds.json", "w"), indent=1)
    # where the Beret is in the strict map: the drawn pixels in its box (v_R -330..-240, L_z/R0 0..70)
    bx = ((xc >= -330) & (xc < -240))[:, None] & ((yc >= 0) & (yc < 70))[None, :] & (ex_s > 0)
    VX, VY = np.meshgrid(xc, yc, indexing="ij")
    b_c = (float(np.average(VX[bx], weights=ex_s[bx])), float(np.average(VY[bx], weights=ex_s[bx])))
    b_y0 = float(VY[bx].min())
    print(f"Beret in the strict map: {int(bx.sum())} pixels, centre ({b_c[0]:.0f}, {b_c[1]:.0f}), lowest pixel at L_z/R0 {b_y0:.0f}")

    set_style()
    plt.rcParams.update({"axes.labelsize": 12, "xtick.labelsize": 10, "ytick.labelsize": 10})
    W, H = 7.1, 2.85
    l, b, w, h, gap = 0.60, 0.68, 2.10, 1.85, 0.09
    # units in every title (user, 2026-12-14); at 10 pt title (b) is 2.18 in over a 2.10 in panel: it reaches 0.04 in into each 0.09 in gap,
    # where the neighbouring titles (1.41 in) leave room
    U = r" km s$^{-1}$ kpc$^{-1}$"
    titles = {"31": r"(a) $\Omega_b = 31$" + U, "33.7": r"(b) $\Omega_b = 33.7$" + U + " (this work)", "35": r"(c) $\Omega_b = 35$" + U}
    for st, (ex, lev, sfx) in styles.items():
        strict = st == "significant_pixels_only"
        fig = plt.figure(figsize=(W, H))
        axs = [fig.add_axes([(l + i * (w + gap)) / W, b / H, w / W, h / H]) for i in range(3)]
        for i, (ax, (om, fn)) in enumerate(zip(axs, FILES.items())):
            S = np.load(RESULTS_DIR / fn)
            ax.contour(xc, yc, ex.T, levels=lev, colors=INK, linewidths=0.4)
            for nm, col in RES:
                ax.contour(S["vR"], S["vphi"], gaussian_filter(S[nm.replace(":", "to")].astype(float), 0.7).T, levels=[0.5], colors=[col],
                           linewidths=1.3)
            ax.set(xlim=(-400, 400), ylim=(-150, 350), xlabel=r"$v_R$ [km s$^{-1}$]")
            ax.set_xticks([-300, -150, 0, 150, 300])
            ax.set_title(titles[om], fontsize=10, pad=4)
            if i == 0:
                ax.set_ylabel(r"$L_z / R_0$ [km s$^{-1}$]")
                for txt, xy, kw in (("Hercules", (195, 55), dict(ha="center")), ("Sirius/Horn", (-152, 255), dict(ha="right")),
                                    ("Hat", (88, 333), dict(bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none", alpha=0.85))),
                                    ("Iphicles", (-60, -42) if not strict else (-120, -55), dict(fontweight="bold", ha="center"))):
                    ax.text(*xy, txt, fontsize=8.5, color=INK, va="center", zorder=5, **kw)
                if strict:                                       # larger label, arrow to just below the Beret's lowest drawn pixel
                    ax.annotate("Beret", xy=(b_c[0], b_y0 - 6.0), xytext=(-330, -72), fontsize=9.5, fontweight="bold", ha="center",
                                va="center", color=INK, arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.8, shrinkA=1, shrinkB=1,
                                                                        mutation_scale=8))
                else:
                    ax.annotate("Beret", xy=(-302, 12), xytext=(-338, -62), fontsize=8.5, fontweight="bold", ha="center", va="center",
                                color=INK, arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.7, shrinkA=1, shrinkB=1, mutation_scale=7))
            else:
                ax.tick_params(labelleft=False)
        hs = [Line2D([], [], color=INK, lw=0.8, label=r"Gaia DR4 $v_R$ excess")] + [Line2D([], [], color=col, lw=1.3, label=nm) for nm, col in RES]
        fig.legend(handles=hs, loc="lower center", bbox_to_anchor=(0.5 + 0.5 * (l - 0.12) / W, 0.0), ncol=4, handlelength=1.6,
                   handletextpad=0.4, columnspacing=1.2, fontsize=9.5, borderaxespad=0.1, frameon=False)   # no legend title (user, 2026-12-14)
        o_ = FIG_DIR / f"{FIG}{sfx}.png"
        o_.parent.mkdir(parents=True, exist_ok=True)
        for ext_ in (".png", ".pdf"):
            fig.savefig(o_.with_suffix(ext_), pad_inches=0.04, bbox_inches="tight", dpi=400)   # PNG at 400 dpi (user, 2026-12-14: "resolution")
        plt.close(fig)
        print(f"saved {rel(o_)} (+ .pdf)")


if __name__ == "__main__":
    main()
