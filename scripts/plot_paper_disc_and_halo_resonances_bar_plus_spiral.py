"""Paper figure: Gaia DR4 local resonance structure against the best model with the slow spiral -- (a) the v_R-v_phi plane (signed v_R
asymmetry in the 1 kpc volume), (b) the halo R-v_R plane with the stream peaks, in the style of the (Omega_b, eta) grid panels.

Asked by the user (2026-12-12): "combine the left panel for the vR-vphi and the right panel as the R-vR version. Like in the style of this
one [figures/omega_eta_grid_halo_radial_phase_space_streams_vs_gaia_dr4.png]. The vR-vphi one is okay, but we have a version that has the
slow-spiral in, right. That can explain more structure". Decisions (user, AskUserQuestion): a NEW run of the adopted bar at Omega_b 32.914,
eta 0.0015 (bar age fixed, t_f 7.072) + the slow m = 2 spiral of search solution #69 (run_bar_plus_spiral69_eta0.0015.sh).

(a) Background: DR4 signed asymmetry A = [n(v_R) - n(-v_R)] / [n(v_R) + n(-v_R)] in (v_R, L_z/R0), Dillamore et al. (2025) Fig. 4 volume
    (|R - R0| < 1 kpc, |phi - phi_sun| < 15 deg, |z| < 2 kpc, parallax/error > 10), inside DR4's footprint. Contours: the model at |A| = 0.15,
    0.4 (solid A > 0, dashed A < 0); model scattered by the DR4 distance errors, reweighted to DR4's spatial cells, population mix fitted
    (dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models). Box: omega_eta_grid_two_target_scores.plane_scores of this run.
(b) Background: DR4 [n(v_R) - n(-v_R)] / column total of n(R, v_R), 0 < L_z < 500, |phi - phi_sun| < 15 deg, |z| < 2 kpc (Dillamore Fig. 6).
    Symbols: stream peaks (Dillamore recipe), DR4 black, model orange; circles Iphicles (CR stream, R <= 8.5), squares Beret (OLR stream).
    Dashed: exact CR / OLR orbits at L_z = 250 for Omega_b 32.914. Box: omega_eta_grid_two_target_scores.halo_scores of this run.
Run: python plot_paper_disc_and_halo_resonances_bar_plus_spiral.py [--run-file NAME] [--replot]
Out: figures/paper/disc_velocity_plane_and_halo_radial_phase_space_dr4_vs_bar_plus_slow_spiral.{png,pdf}
"""
import argparse
import json

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from scipy.ndimage import gaussian_filter

import dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models as D
import omega_eta_grid_two_target_scores as G
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
import solar_neighbourhood_resonances_test_particles as tp
from common import ACCENT, BLUE_RAMP, DATA_DIR, FIG_DIR, INK, RESULTS_DIR, rel, set_style

RUN = "hunter24_vcfit_slowing_eta0.0015_grid_omega32.914_spiral69_m2.npz"
MAPS = RESULTS_DIR / "omega_eta_grid_two_target_maps.npz"            # DR4 maps and the exact orbits at Omega_b 32.914
FIG = "paper/disc_velocity_plane_and_halo_radial_phase_space_dr4_vs_bar_plus_slow_spiral"
CMAP = "RdBu_r"
DR4_CHEVRON = (0.277, 0.069)                                           # omega_eta_grid_two_target_scores.json "DR4"


def build(fn, cache):
    C = np.load(P.CACHE)
    nd = C["dill_n"]
    d = D.maps_from(nd)
    n_cells, _ = D.dr4_spatial()
    Hp, _ = D.model_hists(fn, n_cells)
    coef, _, _ = D.fit_amplitudes(Hp, nd)
    A = D.maps_from(sum(c * Hp[n]["W"] for c, n in zip(coef, D.POPS)))["A"]
    plane = G.plane_scores(fn, d, nd, n_cells)
    dpk = P.stream_peaks(C["f6_R"].astype(float), C["f6_vR"].astype(float), nboot=100)
    halo = G.halo_scores(fn, dpk)
    sim = np.load(tp.OUT / fn)
    meta = dict(file=fn, eta=float(sim["eta"]), omega_i=float(sim["omega_i"]), spirals=str(sim["spirals"][0]),
                Omega=float(sim["fit_Omega"]))
    np.savez(cache, A=A, plane=json.dumps(plane, default=float), halo=json.dumps(halo, default=float), dpk=json.dumps(dpk, default=float),
             meta=json.dumps(meta))
    return dict(np.load(cache))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-file", default=RUN)
    ap.add_argument("--replot", action="store_true")
    a = ap.parse_args()
    cache = DATA_DIR / f"paper_disc_halo_resonances_cache_{a.run_file.replace('.npz', '')}.npz"
    Z = dict(np.load(cache)) if a.replot and cache.exists() else build(a.run_file, cache)
    plane, halo, dpk, meta = (json.loads(str(Z[k])) for k in ("plane", "halo", "dpk", "meta"))
    M = np.load(MAPS)
    set_style()
    plt.rcParams.update({"axes.labelsize": 13, "xtick.labelsize": 11, "ytick.labelsize": 11, "legend.fontsize": 9.5})

    W, H0, top = 7.1, 3.75, 0.70
    H = H0 + top
    fig = plt.figure(figsize=(W, H))
    l, b, w, h, gap = 0.62, 1.02, 2.72, 2.62, 0.78
    ax1 = fig.add_axes([l / W, b / H, w / W, h / H])
    ax2 = fig.add_axes([(l + w + gap) / W, b / H, w / W, h / H])
    box = dict(boxstyle="round,pad=0.25", fc="white", ec="0.6", lw=0.6, alpha=0.9)

    # (a) v_R - v_phi plane
    foot = M["dr4_foot"].astype(bool)
    ext = [D.VB[0][0], D.VB[0][-1], D.VB[1][0], D.VB[1][-1]]
    xc, yc = 0.5 * (D.VB[0][1:] + D.VB[0][:-1]), 0.5 * (D.VB[1][1:] + D.VB[1][:-1])
    im1 = ax1.imshow(np.ma.masked_where(~foot | ~np.isfinite(M["dr4_A"]), M["dr4_A"]).T, origin="lower", extent=ext, aspect="auto",
                     cmap=CMAP, vmin=-0.5, vmax=0.5, rasterized=True)
    Am = np.ma.masked_where(~foot, gaussian_filter(np.where(foot & np.isfinite(Z["A"]), Z["A"], 0.0), 0.6))
    ax1.contour(xc, yc, Am.T, levels=[0.15, 0.4], colors=INK, linewidths=[0.9, 1.5], linestyles="solid")
    ax1.contour(xc, yc, Am.T, levels=[-0.4, -0.15], colors=INK, linewidths=[1.5, 0.9], linestyles="dashed")
    ax1.set(xlim=(-350, 350), ylim=(-60, 380), xlabel=r"$v_R$ [km s$^{-1}$]", ylabel=r"$L_z / R_0$ [km s$^{-1}$]")
    ax1.set_xticks([-300, -150, 0, 150, 300])
    sg = plane["sign"]
    ax1.text(0.97, 0.03, f"disc features {plane['shift_disc']['best_shift']:+.0f} km/s too high\n"
             f"signs agree: disc {sg['disc_Lz_150_up']['sign_agree']:.0%}, low $L_z$ {sg['halo_hot_Lz_below_150']['sign_agree']:.0%}",
             transform=ax1.transAxes, ha="right", va="bottom", fontsize=8.5, bbox=box)

    # (b) R - v_R plane
    ext6 = [P.RB6[0], P.RB6[-1], P.VB6[0], P.VB6[-1]]
    im2 = ax2.imshow(M["dr4_A6"].T, origin="lower", extent=ext6, aspect="auto", cmap=CMAP, vmin=-0.02, vmax=0.02, rasterized=True)
    ax2.plot(M["res_Rg"], M["track_CR_32.914"], ls="--", color=ACCENT, lw=1.4)
    ax2.plot(M["res_Rg"], M["track_OLR_32.914"], ls="--", color=BLUE_RAMP[5], lw=1.4)
    Rd = np.array(dpk["R"], float)
    mp = halo["peaks"]
    Rm = np.array(mp["R"], float)
    for R, pk, face, edge in ((Rd, dpk, INK, "white"), (Rm, mp, ACCENT, INK)):
        ip, be = np.array(pk["iphicles"], float), np.array(pk["beret"], float)
        ax2.plot(R[R <= 8.5], ip[R <= 8.5], ls="none", marker="o", ms=5.5, mfc=face, mec=edge, mew=0.7, zorder=5)
        ax2.plot(R, be, ls="none", marker="s", ms=5.0, mfc="white", mec=face, mew=1.4, zorder=5)
    ax2.set(xlim=(5.5, 10.5), ylim=(-420, 100), xlabel=r"$R$ [kpc]", ylabel=r"$v_R$ [km s$^{-1}$]")
    ax2.text(0.97, 0.03, f"model − DR4: Iphicles {halo['mean_iphicles']:+.0f}, Beret {halo['mean_beret']:+.0f} km/s\n"
             f"CR / OLR chevron {halo['cr_box']:.2f} / {halo['olr_box']:.2f} (DR4 {DR4_CHEVRON[0]:.2f} / {DR4_CHEVRON[1]:.2f})",
             transform=ax2.transAxes, ha="right", va="bottom", fontsize=8.5, bbox=box)

    tag = dict(boxstyle="round,pad=0.2", fc="white", ec="0.6", lw=0.6, alpha=0.9)
    ax1.text(0.03, 0.97, r"(a) $|R - R_0| < 1$ kpc", transform=ax1.transAxes, ha="left", va="top", fontsize=10.5, bbox=tag)
    ax2.text(0.03, 0.97, r"(b) $0 < L_z < 500$ kpc km s$^{-1}$", transform=ax2.transAxes, ha="left", va="top", fontsize=10.5, bbox=tag)
    cb_h, cb_dy = 0.09, 0.62
    for a_, im, ticks, lab in ((ax1, im1, [-0.5, -0.25, 0, 0.25, 0.5], r"$A = \frac{n(v_R) - n(-v_R)}{n(v_R) + n(-v_R)}$"),
                               (ax2, im2, [-0.02, -0.01, 0, 0.01, 0.02], r"$[n(v_R) - n(-v_R)]\,/\,n(R)$")):
        p = a_.get_position()
        cax = fig.add_axes([p.x0, p.y0 - cb_dy / H, p.width, cb_h / H])
        fig.colorbar(im, cax=cax, orientation="horizontal", ticks=ticks)
        cax.set_xlabel(lab, fontsize=11.5, labelpad=2)
        cax.tick_params(labelsize=10)
    hs = [Line2D([], [], color=INK, lw=1.2, ls="-", label="model, $A > 0$"),
          Line2D([], [], color=INK, lw=1.2, ls="--", label="model, $A < 0$"),
          Line2D([], [], ls="none", marker="o", ms=5.5, mfc=INK, mec="white", label="DR4 Iphicles"),
          Line2D([], [], ls="none", marker="s", ms=5.0, mfc="white", mec=INK, mew=1.4, label="DR4 Beret"),
          Line2D([], [], ls="none", marker="o", ms=5.5, mfc=ACCENT, mec=INK, mew=0.7, label="model Iphicles"),
          Line2D([], [], ls="none", marker="s", ms=5.0, mfc="white", mec=ACCENT, mew=1.4, label="model Beret"),
          Line2D([], [], ls="--", color=ACCENT, lw=1.4, label="exact CR orbit"),
          Line2D([], [], ls="--", color=BLUE_RAMP[5], lw=1.4, label="exact OLR orbit")]      # column-first fill: one pair per column
    spi = "slow $m = 2$ spiral" if "Om" in meta["spirals"] else "no spiral"
    fig.legend(handles=hs, loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=4, handletextpad=0.4, columnspacing=1.0, labelspacing=0.3,
               borderaxespad=0.0, title=rf"Gaia DR4 (colour) vs model: bar $\Omega_b = {meta['Omega']:.1f}$ km s$^{{-1}}$ kpc$^{{-1}}$, "
               rf"$\eta = {meta['eta']:g}$ + {spi}", title_fontsize=10.5)
    out = FIG_DIR / f"{FIG}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    for ext_ in (".png", ".pdf"):
        fig.savefig(out.with_suffix(ext_), pad_inches=0.05)
    print(f"saved {rel(out)} (+ .pdf); run {meta['file']} (eta {meta['eta']}, Omega_i {meta['omega_i']:.2f}, spirals {meta['spirals']})")
    print(f"disc: features {plane['shift_disc']['best_shift']:+.1f} km/s too high (corr {plane['shift_disc']['corr_at_0']:+.2f} -> "
          f"{plane['shift_disc']['corr_best']:+.2f}); signs disc {sg['disc_Lz_150_up']['sign_agree']:.2f}, low L_z "
          f"{sg['halo_hot_Lz_below_150']['sign_agree']:.2f}; mix {plane['fitted_fraction']}")
    print(f"halo: Iphicles {halo['mean_iphicles']:+.1f} (rms {halo['rms_iphicles']:.1f}), Beret {halo['mean_beret']:+.1f} "
          f"(rms {halo['rms_beret']:.1f}) km/s; CR / OLR chevron {halo['cr_box']:.3f} / {halo['olr_box']:.3f}")


if __name__ == "__main__":
    main()
