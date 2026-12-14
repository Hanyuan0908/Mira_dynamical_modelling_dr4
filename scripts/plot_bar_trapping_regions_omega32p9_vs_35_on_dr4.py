"""Bar-only resonance trapping regions at Omega_b 32.9 (solid; our measurement) and 35 (dashed) on DR4's v_R excess in the v_R-v_phi plane.

Asked by the user (2026-12-13): "If we ignore the slow spiral and don't match the Sirius structure, just in the vR-vphi plot, can you show me
the contour of the bar resonances with pattern speed of 35 and 32.9 as we measured with the former in dashed line and latter in solid line to
see how much difference and whether we can explain better with 35".
Background: DR4's significant positive v_R excess (Dillamore Fig. 4 volume; the functions of the paper figure). Trapping regions: the adopted
bar (S_L 1.173, S_A 1.066, v_c x 1.026, phi_b 24.05), STEADY at each Omega_b (resonance_separatrices_adopted_model.py), CR / OLR / 1:1.
Measure: the share of DR4's significant excess in each feature box inside the matching trapping region (as
compare_trapping_regions_adopted_vs_dillamore2025_configuration.py), and the mean L_z/R0 of the upper CR / OLR regions at v_R 0-150.
Run: python plot_bar_trapping_regions_omega32p9_vs_35_on_dr4.py [--rotation-curve original]   (original: v_c x 1, files with suffix
     _original_hunter24_rotation_curve; user 2026-12-14)
Out: figures/bar_trapping_regions_omega32p9_solid_vs_35_dashed_on_dr4_vR_excess.png,
     figures/bar_trapping_regions_omega_32_32p9_35_36_on_dr4_vR_excess.png (also 32, 36; user 2026-12-13 'Try also 36 and 32'), results/bar_trapping_regions_omega32p9_vs_35_on_dr4.json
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
from compare_trapping_regions_adopted_vs_dillamore2025_configuration import BOX
from common import INK, RESULTS_DIR, savefig, set_style

FILES = {"32.9": ("resonance_separatrices_adopted_model_constant_omega32.914.npz", "-"),
         "35": ("resonance_separatrices_adopted_model_constant_omega35.000_adopted_bar_omega35.npz", "--")}
# user, 2026-12-13: "Try also 36 and 32" -> one panel per pattern speed
FILES_ALL = {"32": "resonance_separatrices_adopted_model_constant_omega32.000_adopted_bar_omega32.npz",
             "32.9": FILES["32.9"][0], "35": FILES["35"][0],
             "36": "resonance_separatrices_adopted_model_constant_omega36.000_adopted_bar_omega36.npz"}
# user, 2026-12-14: "How about the same plot with rotation curve in Hunter+24" -> the same four pattern speeds with v_c x 1 (v_c(R0) 228.8)
FILES_ALL_VC1 = {"32": "resonance_separatrices_adopted_model_constant_omega32.000_adopted_bar_vc1_omega32.npz",
                 "32.9": "resonance_separatrices_adopted_model_constant_omega32.914_adopted_bar_vc1.npz",
                 "35": "resonance_separatrices_adopted_model_constant_omega35.000_adopted_bar_vc1_omega35.npz",
                 "36": "resonance_separatrices_adopted_model_constant_omega36.000_adopted_bar_vc1_omega36.npz"}
RES = (("CR", "tab:blue"), ("OLR", "tab:orange"), ("1:1", "tab:green"))
# feature names, drawn in the 'measured' panel (user, 2026-12-14: "where is Beret in this vR-vphi? Why we can't see it here?")
LABELS = (("Hercules", (190, 62), dict(ha="center")), ("Sirius/Horn", (-160, 300), dict(ha="right")), ("Hat", (75, 335), {}),
          ("Iphicles", (-120, -55), dict(fontweight="bold", ha="center")))


def shares(S, ex, xc, yc):
    """Share of DR4's significant excess in each feature box (BOX) inside the matching trapping region of S, and the mean L_z/R0 of the
    upper CR / OLR regions at v_R 0-150."""
    iv = np.clip(np.searchsorted(S["vR"], xc), 0, len(S["vR"]) - 1)
    ip = np.clip(np.searchsorted(S["vphi"], yc), 0, len(S["vphi"]) - 1)
    VR, VP = np.meshgrid(S["vR"], S["vphi"], indexing="ij")
    o = {}
    for bn, (res, vr, lz) in BOX.items():
        box = ((xc >= vr[0]) & (xc < vr[1]))[:, None] & ((yc >= lz[0]) & (yc < lz[1]))[None, :]
        o[bn] = float(ex[box & S[res][np.ix_(iv, ip)]].sum() / ex[box].sum())
    for res in ("CR", "OLR"):
        m = S[res] & (VR >= 0) & (VR <= 150) & (VP > 100)
        o[f"{res}_upper_mean_Lz_over_R0"] = float(VP[m].mean())
    return o


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rotation-curve", choices=("rescaled", "original"), default="rescaled",
                    help="rescaled: adopted v_c x 1.026 (234.8); original: Hunter+24 v_c x 1 (228.8)")
    a_ = ap.parse_args()
    orig = a_.rotation_curve == "original"
    files_all = FILES_ALL_VC1 if orig else FILES_ALL
    sfx = "_original_hunter24_rotation_curve" if orig else ""
    vc_txt = r"$v_c \times 1$ (original Hunter+24, $v_c(R_0) = 228.8$)" if orig else r"$v_c \times 1.026$ ($v_c(R_0) = 234.8$)"
    C = np.load(P.CACHE)
    ex = F.excess(C["dill_n"].astype(float))
    xc, yc = 0.5 * (D.VB[0][1:] + D.VB[0][:-1]), 0.5 * (D.VB[1][1:] + D.VB[1][:-1])
    out = {}
    for om, fn in files_all.items():
        o = shares(np.load(RESULTS_DIR / fn), ex, xc, yc)
        out[om] = o
        print(f"Omega_b {om}: " + "; ".join(f"{k} {v:.2f}" if v < 2 else f"{k} {v:.1f}" for k, v in o.items()))
    json.dump(out, open(RESULTS_DIR / f"bar_trapping_regions_omega32p9_vs_35_on_dr4{sfx}.json", "w"), indent=1)

    set_style()
    if not orig:
        single(ex, xc, yc)
    four(ex, xc, yc, files_all, out, vc_txt, sfx)


def single(ex, xc, yc):
    fig, ax = plt.subplots(figsize=(7.2, 5.4), layout="constrained")
    ax.contour(xc, yc, ex.T, levels=ex.max() * np.logspace(-4.0, -0.05, 20), colors=INK, linewidths=0.5)
    for om, (fn, ls) in FILES.items():
        S = np.load(RESULTS_DIR / fn)
        for nm, col in RES:
            ax.contour(S["vR"], S["vphi"], gaussian_filter(S[nm.replace(":", "to")].astype(float), 0.7).T, levels=[0.5], colors=[col],
                       linewidths=1.7, linestyles=ls)
    for txt, xy, kw in (("Hercules", (190, 62), dict(ha="center")), ("Sirius/Horn", (-150, 300), dict(ha="right")), ("Hat", (75, 335), {}),
                        ("Iphicles", (-120, -55), dict(fontweight="bold", ha="center")), ("Beret", (-318, -32), dict(fontweight="bold", ha="center"))):
        ax.text(*xy, txt, fontsize=10, color=INK, va="center", **kw)
    hs = [Line2D([], [], color=INK, lw=0.8, label=r"DR4 $v_R$ excess")]
    hs += [Line2D([], [], color=col, lw=1.7, label=nm) for nm, col in RES]
    hs += [Line2D([], [], color="0.3", lw=1.7, ls="-", label=r"$\Omega_b = 32.9$ (measured)"),
           Line2D([], [], color="0.3", lw=1.7, ls="--", label=r"$\Omega_b = 35$")]
    ax.legend(handles=hs, loc="lower right", fontsize=9.5, ncol=2, frameon=True, framealpha=0.9)
    ax.set(xlim=(-400, 400), ylim=(-150, 350), xlabel=r"$v_R$ [km s$^{-1}$]", ylabel=r"$L_z / R_0$ [km s$^{-1}$]",
           title=r"Bar trapping regions (steady; adopted bar, $v_c \times 1.026$) on DR4, $|R - R_0| < 1$ kpc")
    savefig(fig, "bar_trapping_regions_omega32p9_solid_vs_35_dashed_on_dr4_vR_excess")
    plt.close(fig)


def four(ex, xc, yc, files_all, out, vc_txt, sfx):
    fig, axs = plt.subplots(1, 4, figsize=(20, 5.6), sharey=True, layout="constrained")
    for a, (om, fn) in zip(axs, files_all.items()):
        S = np.load(RESULTS_DIR / fn)
        a.contour(xc, yc, ex.T, levels=ex.max() * np.logspace(-4.0, -0.05, 20), colors=INK, linewidths=0.45)
        for nm, col in RES:
            a.contour(S["vR"], S["vphi"], gaussian_filter(S[nm.replace(":", "to")].astype(float), 0.7).T, levels=[0.5], colors=[col],
                      linewidths=1.7)
        o = out[om]
        a.set(xlim=(-400, 400), ylim=(-150, 350), xlabel=r"$v_R$ [km s$^{-1}$]",
              title=rf"$\Omega_b = {om}$" + (" (measured)" if om == "32.9" else ""))
        if om == "32.9":
            for txt, xy, kw in LABELS:
                a.text(*xy, txt, fontsize=11, color=INK, va="center", **kw)
            a.annotate("Beret", xy=(-285, 32), xytext=(-330, -45), fontsize=11, fontweight="bold", ha="center", va="center", color=INK,
                       arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.9, shrinkA=2, shrinkB=1))
        a.text(0.97, 0.03, f"Hercules/CR {o['Hercules / CR']:.2f}\nHat/OLR {o['Hat / OLR']:.2f}\nIphicles/CR {o['Iphicles / CR']:.2f}\n"
               f"Beret/OLR {o['Beret / OLR']:.2f}", transform=a.transAxes, ha="right", va="bottom", fontsize=10.5,
               bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.6", alpha=0.9))
    axs[0].set_ylabel(r"$L_z / R_0$ [km s$^{-1}$]")
    axs[0].legend(handles=[Line2D([], [], color=INK, lw=0.8, label=r"DR4 $v_R$ excess")] + [Line2D([], [], color=col, lw=1.7, label=nm) for nm, col in RES],
                  loc="upper left", fontsize=9.5, frameon=True, framealpha=0.9)
    fig.suptitle(r"Bar trapping regions (steady; adopted bar shape and angle, " + vc_txt + r") on DR4's $v_R$ excess, $|R - R_0| < 1$ kpc: "
                 "share of each DR4 feature inside its resonance", fontsize=13)
    savefig(fig, "bar_trapping_regions_omega_32_32p9_35_36_on_dr4_vR_excess" + sfx)


if __name__ == "__main__":
    main()
