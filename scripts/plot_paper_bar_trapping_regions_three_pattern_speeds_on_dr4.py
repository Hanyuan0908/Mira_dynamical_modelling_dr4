"""Paper figure: the bar's resonance trapping regions at three pattern speeds, Omega_b 31, 33.0 (this work) and 35, on Gaia DR4's v_R excess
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
Run: python plot_paper_bar_trapping_regions_three_pattern_speeds_on_dr4.py
Out: figures/paper/bar_trapping_regions_at_three_pattern_speeds_on_dr4_velocity_plane.{png,pdf},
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
TAG = "_vc_fixed_at_1_posterior_bar"
FILES = {"31": PRE + f"31.000{TAG}.npz", "33.0": PRE + f"33.005{TAG}.npz", "35": PRE + f"35.000{TAG}.npz"}
RES = (("CR", "tab:blue"), ("OLR", "tab:orange"), ("1:1", "tab:green"))
FIG = "paper/bar_trapping_regions_at_three_pattern_speeds_on_dr4_velocity_plane"


def main():
    argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter).parse_args()
    sfx = ""
    files = FILES

    C = np.load(P.CACHE)
    ex, LEV = F.excess_dillamore2025_style(C["dill_n"].astype(float))   # Dillamore+25 Fig. 4 style (user, 2026-12-14)
    xc, yc = 0.5 * (D.VB[0][1:] + D.VB[0][:-1]), 0.5 * (D.VB[1][1:] + D.VB[1][:-1])
    out = {om: shares(np.load(RESULTS_DIR / fn), ex, xc, yc) for om, fn in files.items()}
    for om, o in out.items():
        print(f"Omega_b {om}: " + "; ".join(f"{k} {v:.2f}" if v < 2 else f"{k} {v:.1f}" for k, v in o.items()))
    json.dump(dict(bar="S_Vc = 1 posterior medians (Omega_b 33.005, phi_b 23.38, S_L 1.108, S_A 1.082, v_c x 1)", shares=out), open(RESULTS_DIR / f"paper_bar_trapping_regions_at_three_pattern_speeds{sfx}.json", "w"),
              indent=1)

    set_style()
    plt.rcParams.update({"axes.labelsize": 12, "xtick.labelsize": 10, "ytick.labelsize": 10})
    W, H = 7.1, 2.85
    l, b, w, h, gap = 0.60, 0.68, 2.10, 1.85, 0.09
    axs = [fig_ax for fig_ax in [None] * 3]
    fig = plt.figure(figsize=(W, H))
    for i in range(3):
        axs[i] = fig.add_axes([(l + i * (w + gap)) / W, b / H, w / W, h / H])
    # units in every title (user, 2026-12-14); at 10 pt title (b) is 2.18 in over a 2.10 in panel: it reaches 0.04 in into each 0.09 in gap,
    # where the neighbouring titles (1.41 in) leave room
    U = r" km s$^{-1}$ kpc$^{-1}$"
    titles = {"31": r"(a) $\Omega_b = 31$" + U, "33.0": r"(b) $\Omega_b = 33.0$" + U + " (this work)", "35": r"(c) $\Omega_b = 35$" + U}
    for i, (ax, (om, fn)) in enumerate(zip(axs, files.items())):
        S = np.load(RESULTS_DIR / fn)
        ax.contour(xc, yc, ex.T, levels=LEV, colors=INK, linewidths=0.4)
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
                                ("Iphicles", (-60, -42), dict(fontweight="bold", ha="center"))):
                ax.text(*xy, txt, fontsize=8.5, color=INK, va="center", zorder=5, **kw)
            ax.annotate("Beret", xy=(-302, 12), xytext=(-338, -62), fontsize=8.5, fontweight="bold", ha="center", va="center", color=INK,
                        arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.7, shrinkA=1, shrinkB=1, mutation_scale=7))
        else:
            ax.tick_params(labelleft=False)
    hs = [Line2D([], [], color=INK, lw=0.8, label=r"Gaia DR4 $v_R$ excess")] + [Line2D([], [], color=col, lw=1.3, label=nm) for nm, col in RES]
    fig.legend(handles=hs, loc="lower center", bbox_to_anchor=(0.5 + 0.5 * (l - 0.12) / W, 0.0), ncol=4, handlelength=1.6, handletextpad=0.4,
               columnspacing=1.2, fontsize=9.5, borderaxespad=0.1, frameon=False)   # no legend title (user, 2026-12-14)
    out = FIG_DIR / f"{FIG}{sfx}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    for ext_ in (".png", ".pdf"):
        fig.savefig(out.with_suffix(ext_), pad_inches=0.04, bbox_inches="tight", dpi=400)   # PNG at 400 dpi (user, 2026-12-14: "resolution")
    print(f"saved {rel(out)} (+ .pdf)")


if __name__ == "__main__":
    main()
