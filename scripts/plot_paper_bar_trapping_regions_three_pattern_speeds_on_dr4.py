"""Paper figure: the bar's resonance trapping regions at three pattern speeds, Omega_b 31, 32.9 (this work) and 35, on Gaia DR4's v_R excess
in the v_R - L_z/R0 plane at |R - R0| < 1 kpc. Three panels in a row.

Asked by the user (2026-12-14): "Let's make a paper version of this vR-vphi plane. Make three panels in a row shows Pattern speed of 31,
32.9 (this work), and 35".
Background: DR4's significant positive antisymmetric excess n(v_R) - n(-v_R) (Dillamore et al. 2025 Fig. 4 volume and contour levels,
plot_paper_dillamore_style_resonances_dr4_vs_best_model.excess). Trapping regions: the adopted bar shape and angle (S_L 1.173, S_A 1.066,
phi_b 24.05), steady at each Omega_b (resonance_separatrices_adopted_model.py); CR, OLR, 1:1. Style: panel (a) of the current paper figure
(plot_paper_resonances_dr4_with_bar_and_spiral_model.py).
Rotation curve: --rotation-curve rescaled (default; adopted v_c x 1.026, v_c(R0) 234.8) or original (Hunter+24, v_c x 1, 228.8).
Run: python plot_paper_bar_trapping_regions_three_pattern_speeds_on_dr4.py [--rotation-curve original]
Out: figures/paper/bar_trapping_regions_at_three_pattern_speeds_on_dr4_velocity_plane[_original_hunter24_rotation_curve].{png,pdf},
     results/paper_bar_trapping_regions_at_three_pattern_speeds[_original_hunter24_rotation_curve].json (share of each DR4 feature inside
     its resonance; not drawn)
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
FILES = {"rescaled": {"31": PRE + "31.000_adopted_bar_omega31.npz", "32.9": PRE + "32.914.npz",
                      "35": PRE + "35.000_adopted_bar_omega35.npz"},
         "original": {"31": PRE + "31.000_adopted_bar_vc1_omega31.npz", "32.9": PRE + "32.914_adopted_bar_vc1.npz",
                      "35": PRE + "35.000_adopted_bar_vc1_omega35.npz"}}
RES = (("CR", "tab:blue"), ("OLR", "tab:orange"), ("1:1", "tab:green"))
FIG = "paper/bar_trapping_regions_at_three_pattern_speeds_on_dr4_velocity_plane"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rotation-curve", choices=("rescaled", "original"), default="rescaled")
    a = ap.parse_args()
    sfx = "_original_hunter24_rotation_curve" if a.rotation_curve == "original" else ""
    files = FILES[a.rotation_curve]

    C = np.load(P.CACHE)
    ex = F.excess(C["dill_n"].astype(float))
    xc, yc = 0.5 * (D.VB[0][1:] + D.VB[0][:-1]), 0.5 * (D.VB[1][1:] + D.VB[1][:-1])
    out = {om: shares(np.load(RESULTS_DIR / fn), ex, xc, yc) for om, fn in files.items()}
    for om, o in out.items():
        print(f"Omega_b {om}: " + "; ".join(f"{k} {v:.2f}" if v < 2 else f"{k} {v:.1f}" for k, v in o.items()))
    json.dump(dict(rotation_curve=a.rotation_curve, shares=out), open(RESULTS_DIR / f"paper_bar_trapping_regions_at_three_pattern_speeds{sfx}.json", "w"),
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
    titles = {"31": r"(a) $\Omega_b = 31$" + U, "32.9": r"(b) $\Omega_b = 32.9$" + U + " (this work)", "35": r"(c) $\Omega_b = 35$" + U}
    for i, (ax, (om, fn)) in enumerate(zip(axs, files.items())):
        S = np.load(RESULTS_DIR / fn)
        ax.contour(xc, yc, ex.T, levels=ex.max() * np.logspace(-4.0, -0.05, 20), colors=INK, linewidths=0.4)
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
                                ("Iphicles", (-120, -55), dict(fontweight="bold", ha="center"))):
                ax.text(*xy, txt, fontsize=8.5, color=INK, va="center", zorder=5, **kw)
            ax.annotate("Beret", xy=(-287, 30), xytext=(-325, -50), fontsize=8.5, fontweight="bold", ha="center", va="center", color=INK,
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
