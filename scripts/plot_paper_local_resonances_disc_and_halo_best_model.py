"""Paper figure: the best model against the local resonance structure in Gaia DR4 -- (a) the disc v_R asymmetry in the (v_R, L_z/R0)
plane of the 1 kpc volume, (b) the halo R-v_R pattern. Data in the background, the model as contours (and stream-peak points in (b)).

Asked by the user (2026-12-12): "Can we make a plot to demonstrate our best-model's performance against the local resonance structure,
one plot for the disk showing the vR asymmetry in the vR, vphi plane, and another shows the halo resonances in the R-vR plane."
Decisions (user, 2026-12-12, AskUserQuestion): deceleration eta = 0.0015 (Archer et al. 2026 measured 0.0015 +0.0016 -0.0009 from the halo
chevrons); layout "just two panels showing the data in the background and model predictions as contour or points".

Model: the adopted v_c-rescaled Hunter+24 bar (Decision (user) 2026-12-09) with Omega_b today = 32.914 and eta = -dOmega/dt / Omega^2 =
0.0015, bar age fixed (t_f 7.072 kpc/(km/s)); forward test particles (cold disc + hot disc + halo) of the (Omega_b, eta) grid
(omega_eta_grid_two_target_maps.py; maps cached in results/omega_eta_grid_two_target_maps.npz), scattered by the DR4 distance errors.
(a) Signed asymmetry A = [n(v_R) - n(-v_R)] / [n(v_R) + n(-v_R)] (Dillamore et al. 2025 Fig. 4): volume |R - R0| < 1 kpc, |phi - phi_sun|
    < 15 deg, |z| < 2 kpc, parallax/error > 10; models reweighted to DR4's spatial distribution, population mix fitted; shown inside DR4's
    footprint. Background: DR4. Contours: the model at |A| = 0.15, 0.4 (solid A > 0, dashed A < 0).
(b) Antisymmetric part [n(v_R) - n(-v_R)] / column total of n(R, v_R) for 0 < L_z < 500 kpc km/s, |phi - phi_sun| < 15 deg, |z| < 2 kpc
    (Dillamore et al. 2025 Fig. 6), inward half; models hot disc + halo. Background: DR4. Contours: the model at |A| = 0.005, 0.01.
    Points: stream peaks (Dillamore recipe) -- DR4 black, model orange; circles Iphicles (CR stream, R <= 8.5), squares Beret (OLR).
Run: python plot_paper_local_resonances_disc_and_halo_best_model.py
Out: figures/paper/local_resonances_disc_velocity_plane_asymmetry_and_halo_radial_phase_space_dr4_vs_best_model.{png,pdf}
"""
import json

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from scipy.ndimage import gaussian_filter

import dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models as D
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
from common import ACCENT, FIG_DIR, INK, RESULTS_DIR, rel, set_style

OM, ETA = 32.914, 0.0015
MAPS = RESULTS_DIR / "omega_eta_grid_two_target_maps.npz"
SCORES = RESULTS_DIR / "omega_eta_grid_two_target_scores.json"
FIG = "paper/local_resonances_disc_velocity_plane_asymmetry_and_halo_radial_phase_space_dr4_vs_best_model"
CMAP = "RdBu_r"


def main():
    set_style()
    plt.rcParams.update({"axes.labelsize": 13, "xtick.labelsize": 11, "ytick.labelsize": 11, "legend.fontsize": 9.5})
    M = np.load(MAPS)
    S = json.load(open(SCORES))
    run = S["runs"][f"{OM:g}_{ETA:g}"]
    C = np.load(P.CACHE)
    dpk = P.stream_peaks(C["f6_R"].astype(float), C["f6_vR"].astype(float), nboot=100)
    mpk = run["halo"]["peaks"]

    W, H = 7.1, 3.75
    fig = plt.figure(figsize=(W, H))
    l, b, w, h, gap = 0.62, 1.02, 2.72, 2.62, 0.78
    ax1 = fig.add_axes([l / W, b / H, w / W, h / H])
    ax2 = fig.add_axes([(l + w + gap) / W, b / H, w / W, h / H])
    cb_h, cb_dy = 0.09, 0.62

    # (a) disc: DR4 asymmetry + model contours
    foot = M["dr4_foot"].astype(bool)
    ext = [D.VB[0][0], D.VB[0][-1], D.VB[1][0], D.VB[1][-1]]
    xc, yc = 0.5 * (D.VB[0][1:] + D.VB[0][:-1]), 0.5 * (D.VB[1][1:] + D.VB[1][:-1])
    A = np.ma.masked_where(~foot | ~np.isfinite(M["dr4_A"]), M["dr4_A"])
    im1 = ax1.imshow(A.T, origin="lower", extent=ext, aspect="auto", cmap=CMAP, vmin=-0.5, vmax=0.5, rasterized=True)
    Am = np.where(foot & np.isfinite(M[f"A_{OM:g}_{ETA:g}"]), M[f"A_{OM:g}_{ETA:g}"], 0.0)
    Am = np.ma.masked_where(~foot, gaussian_filter(Am, 0.6))
    ax1.contour(xc, yc, Am.T, levels=[0.15, 0.4], colors=INK, linewidths=[0.9, 1.5], linestyles="solid")
    ax1.contour(xc, yc, Am.T, levels=[-0.4, -0.15], colors=INK, linewidths=[1.5, 0.9], linestyles="dashed")
    ax1.set(xlim=(-350, 350), ylim=(-60, 380), xlabel=r"$v_R$ [km s$^{-1}$]", ylabel=r"$L_z / R_0$ [km s$^{-1}$]")
    ax1.set_xticks([-300, -150, 0, 150, 300])
    cax1 = fig.add_axes([l / W, (b - cb_dy) / H, w / W, cb_h / H])
    fig.colorbar(im1, cax=cax1, orientation="horizontal", ticks=[-0.5, -0.25, 0, 0.25, 0.5])
    cax1.set_xlabel(r"$A = \frac{n(v_R) - n(-v_R)}{n(v_R) + n(-v_R)}$", fontsize=11.5, labelpad=2)
    cax1.tick_params(labelsize=10)

    # (b) halo: DR4 antisymmetric R - v_R + model contours + stream peaks
    ext6 = [P.RB6[0], P.RB6[-1], P.VB6[0], P.VB6[-1]]
    xc6, yc6 = 0.5 * (P.RB6[1:] + P.RB6[:-1]), 0.5 * (P.VB6[1:] + P.VB6[:-1])
    im2 = ax2.imshow(M["dr4_A6"].T, origin="lower", extent=ext6, aspect="auto", cmap=CMAP, vmin=-0.02, vmax=0.02, rasterized=True)
    A6m = gaussian_filter(np.nan_to_num(M[f"A6_{OM:g}_{ETA:g}"]), 0.8)
    ax2.contour(xc6, yc6, A6m.T, levels=[0.005, 0.01], colors=INK, linewidths=[0.9, 1.5], linestyles="solid")
    ax2.contour(xc6, yc6, A6m.T, levels=[-0.01, -0.005], colors=INK, linewidths=[1.5, 0.9], linestyles="dashed")
    Rd, Rm = np.array(dpk["R"], float), np.array(mpk["R"], float)
    for R, pk, kw in ((Rd, dpk, dict(color=INK, mfc=INK, mec="white")), (Rm, mpk, dict(color=ACCENT, mfc=ACCENT, mec=INK))):
        ip, be = np.array(pk["iphicles"], float), np.array(pk["beret"], float)
        ax2.plot(R[R <= 8.5], ip[R <= 8.5], ls="none", marker="o", ms=5.5, mew=0.7, mfc=kw["mfc"], mec=kw["mec"], zorder=5)
        ax2.plot(R, be, ls="none", marker="s", ms=5.0, mew=1.4, mfc="white", mec=kw["color"], zorder=5)
    ax2.set(xlim=(5.5, 10.5), ylim=(-420, 100), xlabel=r"$R$ [kpc]", ylabel=r"$v_R$ [km s$^{-1}$]")
    cax2 = fig.add_axes([(l + w + gap) / W, (b - cb_dy) / H, w / W, cb_h / H])
    fig.colorbar(im2, cax=cax2, orientation="horizontal", ticks=[-0.02, -0.01, 0, 0.01, 0.02])
    cax2.set_xlabel(r"$[n(v_R) - n(-v_R)]\,/\,n(R)$", fontsize=11.5, labelpad=2)
    cax2.tick_params(labelsize=10)

    box = dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85)
    ax1.text(0.03, 0.97, "(a) disc, $|R - R_0| < 1$ kpc", transform=ax1.transAxes, ha="left", va="top", fontsize=10.5, bbox=box)
    ax2.text(0.03, 0.97, "(b) halo, $0 < L_z < 500$", transform=ax2.transAxes, ha="left", va="top", fontsize=10.5, bbox=box)
    # one legend for both panels, above them
    hs = [Line2D([], [], color=INK, lw=1.2, ls="-", label="model, $A > 0$"),
          Line2D([], [], color=INK, lw=1.2, ls="--", label="model, $A < 0$"),
          Line2D([], [], ls="none", marker="o", ms=5.5, mfc=INK, mec="white", label="DR4 Iphicles"),
          Line2D([], [], ls="none", marker="s", ms=5.0, mfc="white", mec=INK, mew=1.4, label="DR4 Beret"),
          Line2D([], [], ls="none", marker="o", ms=5.5, mfc=ACCENT, mec=INK, mew=0.7, label="model Iphicles"),
          Line2D([], [], ls="none", marker="s", ms=5.0, mfc="white", mec=ACCENT, mew=1.4, label="model Beret")]
    fig.legend(handles=hs, loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=3, handletextpad=0.4, columnspacing=1.2,
               labelspacing=0.3, borderaxespad=0.0,
               title=rf"Gaia DR4 (colour) vs best model ($\Omega_b = {OM:.1f}$ km s$^{{-1}}$ kpc$^{{-1}}$, $\eta = {ETA:g}$)",
               title_fontsize=10.5)
    fig.set_size_inches(W, H + 0.62)
    for a in (ax1, ax2, cax1, cax2):
        p = a.get_position()
        a.set_position([p.x0, p.y0 * H / (H + 0.62), p.width, p.height * H / (H + 0.62)])

    out = FIG_DIR / f"{FIG}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    for ext_ in (".png", ".pdf"):
        fig.savefig(out.with_suffix(ext_), pad_inches=0.05)
    print(f"saved {rel(out)} (+ .pdf)")
    pl, ha = run["plane"], run["halo"]
    print(f"disc: features {pl['shift_disc']['best_shift']:+.1f} km/s too high in L_z/R0 (corr {pl['shift_disc']['corr_at_0']:.2f} -> "
          f"{pl['shift_disc']['corr_best']:.2f}); sign agreement in DR4's significant pixels: disc (L_z/R0 >= 150) "
          f"{pl['sign']['disc_Lz_150_up']['sign_agree']:.0%}, halo/hot (< 150) {pl['sign']['halo_hot_Lz_below_150']['sign_agree']:.0%}")
    print(f"halo: model - DR4 stream peaks Iphicles {ha['mean_iphicles']:+.1f}, Beret {ha['mean_beret']:+.1f} km/s (positive = model inside); "
          f"chevrons CR {ha['cr_box']:.3f} / OLR {ha['olr_box']:.3f} (DR4 0.277 / 0.069)")


if __name__ == "__main__":
    main()
