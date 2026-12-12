"""Paper figure: Gaia DR4 local resonance structure against the best model with the slow spiral. (a) DR4 and (b) the model in the v_R-v_phi
plane in the style of Dillamore et al. (2025) Fig. 4; (c) the halo R-v_R plane with the stream peaks, in the style of the (Omega_b, eta)
grid panels.

Asked by the user (2026-12-12): "combine the left panel for the vR-vphi and the right panel as the R-vR version. Like in the style of this
one [figures/omega_eta_grid_halo_radial_phase_space_streams_vs_gaia_dr4.png]. The vR-vphi one is okay, but we have a version that has the
slow-spiral in, right. That can explain more structure". Decisions (user, AskUserQuestion): a NEW run of the adopted bar at Omega_b 32.914,
eta 0.0015 (bar age fixed, t_f 7.072) + the slow m = 2 spiral of search solution #69 (run_bar_plus_spiral69_eta0.0015.sh).
Correction (user, 2026-12-12): the v_R-v_phi panels must be in the Dillamore Fig. 4 style of
figures/paper/dillamore_style_disc_velocity_plane_antisymmetric_excess_dr4_vs_best_model.png ("Why cannot you use this style for the
vR-vphi panel???"); a first version drew DR4's signed asymmetry in colour with model contours instead.

(a), (b) As plot_paper_dillamore_style_resonances_dr4_vs_best_model (same functions): the positive antisymmetric component
    n(v_R) - n(-v_R) in (v_R, L_z/R0), Dillamore Fig. 4 volume (|R - R0| < 1 kpc, |phi - phi_sun| < 15 deg, |z| < 2 kpc, parallax/error
    > 10), black contours (20 log levels over 4 decades) where significant (p < 0.01) in 8-connected islands of >= 4 pixels. Model:
    this run, scattered by the DR4 distance errors, reweighted to DR4's spatial cells, population mix fitted. Coloured: the trapping
    regions of the adopted bar at a STEADY Omega_b 32.914 (resonance_separatrices_adopted_model.py; the spiral is not included in them).
(c) Background: DR4 [n(v_R) - n(-v_R)] / column total of n(R, v_R), 0 < L_z < 500, |phi - phi_sun| < 15 deg, |z| < 2 kpc (Dillamore Fig. 6).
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
import plot_paper_dillamore_style_resonances_dr4_vs_best_model as F
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
import solar_neighbourhood_resonances_test_particles as tp
from common import ACCENT, BLUE_RAMP, DATA_DIR, FIG_DIR, INK, RESULTS_DIR, rel, set_style

RUN = "hunter24_vcfit_slowing_eta0.0015_grid_omega32.914_spiral69_m2.npz"
MAPS = RESULTS_DIR / "omega_eta_grid_two_target_maps.npz"            # DR4 halo map and the exact orbits at Omega_b 32.914
FIG = "paper/disc_velocity_plane_and_halo_radial_phase_space_dr4_vs_bar_plus_slow_spiral"
DR4_CHEVRON = (0.277, 0.069)                                           # omega_eta_grid_two_target_scores.json "DR4"


def build(fn, cache):
    C = np.load(P.CACHE)
    nd = C["dill_n"].astype(float)
    d = D.maps_from(nd)
    n_cells, _ = D.dr4_spatial()
    Hp, _ = D.model_hists(fn, n_cells)
    coef, _, _ = D.fit_amplitudes(Hp, nd)
    n4 = sum(c * Hp[n]["W"] for c, n in zip(coef, D.POPS))
    v4 = sum(c ** 2 * Hp[n]["W2"] for c, n in zip(coef, D.POPS))
    plane = G.plane_scores(fn, d, nd, n_cells)
    dpk = P.stream_peaks(C["f6_R"].astype(float), C["f6_vR"].astype(float), nboot=100)
    halo = G.halo_scores(fn, dpk)
    sim = np.load(tp.OUT / fn)
    meta = dict(file=fn, eta=float(sim["eta"]), omega_i=float(sim["omega_i"]), spirals=str(sim["spirals"][0]),
                Omega=float(sim["fit_Omega"]))
    np.savez(cache, dr4_n4=nd, mod_n4=n4, mod_v4=v4, plane=json.dumps(plane, default=float), halo=json.dumps(halo, default=float),
             dpk=json.dumps(dpk, default=float), meta=json.dumps(meta))
    return dict(np.load(cache))


def vplane(ax, ex, Z, title):
    """Dillamore Fig. 4 style panel: significant positive excess as black contours + the trapping regions."""
    xc, yc = 0.5 * (D.VB[0][1:] + D.VB[0][:-1]), 0.5 * (D.VB[1][1:] + D.VB[1][:-1])
    ax.contour(xc, yc, ex.T, levels=ex.max() * np.logspace(-4.0, -0.05, 20), colors=INK, linewidths=0.5)
    for nm, _, col in F.RES:
        ax.contour(Z["vR"], Z["vphi"], gaussian_filter(Z[nm.replace(":", "to")].astype(float), 0.7).T, levels=[0.5], colors=[col],
                   linewidths=1.3)
    ax.set(xlim=(-400, 400), ylim=(-150, 350), xlabel=r"$v_R$ [km s$^{-1}$]")
    ax.set_xticks([-300, 0, 300])
    ax.set_xticks(np.arange(-400, 401, 100), minor=True)
    ax.set_title(title, fontsize=12)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-file", default=RUN)
    ap.add_argument("--replot", action="store_true")
    a = ap.parse_args()
    cache = DATA_DIR / f"paper_disc_halo_resonances_cache_{a.run_file.replace('.npz', '')}.npz"
    Z = dict(np.load(cache)) if a.replot and cache.exists() and "mod_n4" in np.load(cache).files else build(a.run_file, cache)
    plane, halo, dpk, meta = (json.loads(str(Z[k])) for k in ("plane", "halo", "dpk", "meta"))
    M = np.load(MAPS)
    S = np.load(F.SEPS)
    set_style()
    plt.rcParams.update({"axes.labelsize": 12, "xtick.labelsize": 10.5, "ytick.labelsize": 10.5, "legend.fontsize": 9})

    W, H = 7.15, 3.55
    fig = plt.figure(figsize=(W, H))
    l, b, w, h, g1, g2 = 0.56, 0.98, 1.98, 1.98, 0.10, 0.66
    ax1 = fig.add_axes([l / W, b / H, w / W, h / H])
    ax2 = fig.add_axes([(l + w + g1) / W, b / H, w / W, h / H], sharey=ax1)
    ax3 = fig.add_axes([(l + 2 * w + g1 + g2) / W, b / H, w / W, h / H])

    # (a), (b): Dillamore Fig. 4 style
    vplane(ax1, F.excess(Z["dr4_n4"]), S, "(a) Gaia DR4")
    vplane(ax2, F.excess(Z["mod_n4"], Z["mod_v4"]), S, "(b) Model")
    ax1.set_ylabel(r"$L_z / R_0$ [km s$^{-1}$]")
    ax2.tick_params(labelleft=False)
    for txt, xy, kw in (("Hercules", (190, 62), dict(ha="center")), ("Sirius/Horn", (-150, 285), dict(ha="right")), ("Hat", (70, 330), {}),
                        ("Iphicles", (-120, -55), dict(fontweight="bold", ha="center")),
                        ("Beret", (-318, -32), dict(fontweight="bold", ha="center"))):
        ax1.text(*xy, txt, fontsize=8.5, color=INK, va="center", **kw)
    for nm, xy, col in (("CR", (-118, 160), "tab:blue"), ("OLR", (-235, 172), "tab:orange"), ("1:1", (-305, 205), "tab:green"),
                        ("3:2", (-365, 165), "tab:red")):
        ax2.text(*xy, nm, fontsize=8.5, color=col, ha="center", va="center", fontweight="bold")
    # the model's inward Sirius/Horn excess (v_R -75...-5 at L_z/R0 250-290) joins the Hercules/CR contours across v_R = 0: label it
    # (user, 2026-12-12: "We have shown that we can explain Sirius with the slow-spiral right? Why that is not shown in the model?")
    ax2.text(-150, 285, "Sirius/Horn", fontsize=8.5, color=INK, va="center", ha="right")

    # (c): halo R - v_R, grid-figure style
    ext6 = [P.RB6[0], P.RB6[-1], P.VB6[0], P.VB6[-1]]
    im = ax3.imshow(M["dr4_A6"].T, origin="lower", extent=ext6, aspect="auto", cmap="RdBu_r", vmin=-0.02, vmax=0.02, rasterized=True)
    ax3.plot(M["res_Rg"], M["track_CR_32.914"], ls="--", color=ACCENT, lw=1.3)
    ax3.plot(M["res_Rg"], M["track_OLR_32.914"], ls="--", color=BLUE_RAMP[5], lw=1.3)
    mp = halo["peaks"]
    for R, pk, face, edge in ((np.array(dpk["R"], float), dpk, INK, "white"), (np.array(mp["R"], float), mp, ACCENT, INK)):
        ip, be = np.array(pk["iphicles"], float), np.array(pk["beret"], float)
        ax3.plot(R[R <= 8.5], ip[R <= 8.5], ls="none", marker="o", ms=4.5, mfc=face, mec=edge, mew=0.6, zorder=5)
        ax3.plot(R, be, ls="none", marker="s", ms=4.0, mfc="white", mec=face, mew=1.2, zorder=5)
    ax3.set(xlim=(5.5, 10.5), ylim=(-420, 100), xlabel=r"$R$ [kpc]")
    ax3.set_ylabel(r"$v_R$ [km s$^{-1}$]", labelpad=1)
    ax3.set_title(r"(c) $0 < L_z < 500$ kpc km s$^{-1}$", fontsize=12)
    box = dict(boxstyle="round,pad=0.2", fc="white", ec="0.6", lw=0.6, alpha=0.9)
    ax3.text(0.97, 0.03, f"model − DR4: Iphicles {halo['mean_iphicles']:+.0f},\nBeret {halo['mean_beret']:+.0f} km s$^{{-1}}$",
             transform=ax3.transAxes, ha="right", va="bottom", fontsize=8, bbox=box)
    p = ax3.get_position()
    cax = fig.add_axes([p.x0, p.y0 - 0.60 / H, p.width, 0.08 / H])
    fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[-0.02, 0, 0.02])
    cax.set_xlabel(r"$[n(v_R) - n(-v_R)]\,/\,n(R)$", fontsize=10, labelpad=1)
    cax.tick_params(labelsize=9.5)
    # legend for (c), under (a) and (b)
    hs = [Line2D([], [], ls="none", marker="o", ms=5, mfc=INK, mec="white", label="DR4 Iphicles"),
          Line2D([], [], ls="none", marker="s", ms=4.5, mfc="white", mec=INK, mew=1.2, label="DR4 Beret"),
          Line2D([], [], ls="none", marker="o", ms=5, mfc=ACCENT, mec=INK, mew=0.6, label="model Iphicles"),
          Line2D([], [], ls="none", marker="s", ms=4.5, mfc="white", mec=ACCENT, mew=1.2, label="model Beret"),
          Line2D([], [], ls="--", color=ACCENT, lw=1.3, label="exact CR orbit"),
          Line2D([], [], ls="--", color=BLUE_RAMP[5], lw=1.3, label="exact OLR orbit")]
    fig.legend(handles=hs, loc="lower left", bbox_to_anchor=(l / W, 0.005), ncol=3, handletextpad=0.3, columnspacing=0.9, labelspacing=0.25,
               borderaxespad=0.0, title="(c):", title_fontsize=9, alignment="left")
    spi = r" + slow $m = 2$ spiral" if "Om" in meta["spirals"] else ""
    fig.suptitle(rf"Resonances at $\Omega_b = {meta['Omega']:.1f}$ km s$^{{-1}}$ kpc$^{{-1}}$ (model: $\eta = {meta['eta']:g}${spi})",
                 fontsize=12.5, y=0.995)
    out = FIG_DIR / f"{FIG}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    for ext_ in (".png", ".pdf"):
        fig.savefig(out.with_suffix(ext_), pad_inches=0.05)
    sg = plane["sign"]
    print(f"saved {rel(out)} (+ .pdf); run {meta['file']} (eta {meta['eta']}, Omega_i {meta['omega_i']:.2f})")
    print(f"disc: signs disc {sg['disc_Lz_150_up']['sign_agree']:.2f}, low L_z {sg['halo_hot_Lz_below_150']['sign_agree']:.2f}; shift "
          f"{plane['shift_disc']['best_shift']:+.1f} (corr {plane['shift_disc']['corr_at_0']:+.2f} -> {plane['shift_disc']['corr_best']:+.2f})")
    print(f"halo: Iphicles {halo['mean_iphicles']:+.1f}, Beret {halo['mean_beret']:+.1f} km/s; CR / OLR chevron {halo['cr_box']:.3f} / "
          f"{halo['olr_box']:.3f}")


if __name__ == "__main__":
    main()
