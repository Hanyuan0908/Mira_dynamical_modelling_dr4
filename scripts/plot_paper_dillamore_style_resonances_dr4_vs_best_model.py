"""Paper figures in the style of Dillamore et al. (2025, arXiv:2503.02926) Figs. 4 and 6: Gaia DR4 against our best model.

Asked by the user (2026-12-12): "Make plots in similar style as Dillamore et al. 2025's Fig4 and 6" (after the two-panel figure
plot_paper_local_resonances_disc_and_halo_best_model.py). Their style, read off the arXiv source figures (data_sim_seps.pdf, R_vR.pdf):
  Fig. 4: two panels "Data" | "Simulation" in (v_R, L_z/R0), v_R -400..400, L_z/R0 -150..350; the POSITIVE antisymmetric component
          n(v_R, L_z/R0) - n(-v_R, L_z/R0) as many black contours; resonance curves coloured CR blue, OLR orange, 1:1 green, 3:2 red
          (matplotlib defaults); moving groups labelled on the data panel, resonances on the simulation panel; suptitle with Omega_b.
  Fig. 6: 2 x 2, "Data" / "Sim" rows; left n(R, v_R) (magma, log), right the positive v_R-asymmetric excess (greys); exact resonant
          orbits for L_z = 250 kpc km/s dashed on the simulation's excess panel; Iphicles and Beret labelled on the data's excess panel.
Differences from theirs, stated:
  * Fig. 4 curves: the resonance TRAPPING REGIONS (separatrices) of the adopted bar, Dillamore's recipe (resonance_separatrices_adopted_model.py:
    5 km/s grid at the Sun, 4 Gyr, slow-angle libration), but for a STEADY bar at Omega_b 32.914 (Dillamore draw a decelerating bar,
    eta 0.003, whose pockets are smaller); boundary = 0.5 contour of the 0.7-px-smoothed trapped indicator.
  * Contours shown only where the excess is significant (p < 0.01: binomial for DR4, normal test on the weighted counts for the model),
    in 8-connected regions of >= 4 pixels (single-pixel speckle removed); 20 log-spaced levels over 4 decades. With ~0.6 M test particles in
    the volume (DR4 30.8 M stars) the model's low-L_z halo excess is not significant here; it is shown in the Fig. 6-style figure.
  * Fig. 6 excess panels: square-root grey stretch (the bar-region excess at R ~ 3 kpc would otherwise saturate the scale).
  * Model: the adopted v_c-rescaled Hunter+24 bar, Omega_b today 32.914, eta 0.0015 (Decision (user) 2026-12-12), forward test particles
    scattered by the DR4 distance errors; Fig. 4: all populations reweighted to DR4's spatial distribution and the mix fitted
    (dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models); Fig. 6: hot disc + halo, 'fig6' error profile
    (omega_eta_grid_two_target_maps). Volumes as Dillamore: Fig. 4 |R - R0| < 1 kpc, |phi - phi_sun| < 15 deg, |z| < 2 kpc,
    parallax/error > 10; Fig. 6 0 < L_z < 500 kpc km/s, |phi - phi_sun| < 15 deg, |z| < 2 kpc.
Run: python plot_paper_dillamore_style_resonances_dr4_vs_best_model.py [--replot]   (cache: data/paper_dillamore_style_resonances_cache.npz)
Out: figures/paper/dillamore_style_disc_velocity_plane_antisymmetric_excess_dr4_vs_best_model.{png,pdf}
     figures/paper/dillamore_style_halo_radial_phase_space_dr4_vs_best_model.{png,pdf}
"""
import sys

import agama
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm
from matplotlib.colors import PowerNorm
from scipy.ndimage import gaussian_filter, label

import dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models as D
import model_distance_error_scatter as MS
import omega_eta_grid_two_target_scores as G
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
import resonance_check_stream_peaks_gaia_dr4 as sp
import solar_neighbourhood_resonances_test_particles as tp
from common import DATA_DIR, FIG_DIR, INK, RESULTS_DIR, rel, set_style

OM, ETA, KEY = 32.914, 0.0015, "hunter24_vcfit"
CACHE = DATA_DIR / "paper_dillamore_style_resonances_cache.npz"
FIG4 = "paper/dillamore_style_disc_velocity_plane_antisymmetric_excess_dr4_vs_best_model"
FIG6 = "paper/dillamore_style_halo_radial_phase_space_dr4_vs_best_model"
RES = (("CR", 0.0, "tab:blue"), ("OLR", 0.5, "tab:orange"), ("1:1", 1.0, "tab:green"), ("3:2", 1.5, "tab:red"))
RB = np.arange(0.0, 16.01, 0.25)                    # Fig. 6 bins (Dillamore: 0-20 kpc; DR4 reaches 14.1)
VB6 = np.arange(-400, 401, 10)
P_SIG = 0.01
SEPS = RESULTS_DIR / "resonance_separatrices_adopted_model_constant_omega32.914.npz"   # resonance_separatrices_adopted_model.py
MIN_PIX = 4


def build():
    C = np.load(P.CACHE)
    out = {"dr4_n4": C["dill_n"].astype(float)}
    n_cells, _ = D.dr4_spatial()
    fn = G.run_file(OM, ETA)
    Hp, _ = D.model_hists(fn, n_cells)
    coef, _, mix = D.fit_amplitudes(Hp, out["dr4_n4"])
    out["mod_n4"] = sum(c * Hp[n]["W"] for c, n in zip(coef, D.POPS))
    out["mod_v4"] = sum(c ** 2 * Hp[n]["W2"] for c, n in zip(coef, D.POPS))
    out["mix"] = mix
    sim = np.load(tp.OUT / fn)
    rw, pop = sim["rows"], sim["pop"]
    Lz0 = rw[:, 0] * rw[:, 4]
    pre = (pop >= 1) & (Lz0 > -300) & (Lz0 < 800) & (np.abs(rw[:, 1]) < 20) & (np.abs(rw[:, 2]) < 2.5)
    sc, keep = MS.scatter_rows(rw[pre], "fig6")
    sc = sc[keep]
    Lz = sc[:, 0] * sc[:, 4]
    m = (Lz > 0) & (Lz < 500) & (np.abs(sc[:, 1]) < 15) & (np.abs(sc[:, 2]) < 2)
    out["dr4_n6"] = np.histogram2d(C["f6_R"].astype(float), C["f6_vR"].astype(float), bins=(RB, VB6))[0]
    out["mod_n6"] = np.histogram2d(sc[m, 0], sc[m, 3], bins=(RB, VB6))[0]
    RL = P.resonance_lines(KEY, OM)
    out["res_VR"], out["res_VP"], out["res_r"] = RL["VR"], RL["VP"], RL["r"]
    pot = tp.axi_potential(KEY)
    af = agama.ActionFinder(pot)
    Rg = np.linspace(1.0, 16, 400)
    out["track_R"] = Rg
    for nm, rv, _ in RES:
        out[f"track_{nm}"] = sp.track(pot, af, tp.R0, OM, rv, Rg)
    np.savez(CACHE, **out)
    print(f"cache written: {rel(CACHE)}; model mix cold/hot/halo {np.round(mix, 3)}; Fig. 6 model stars {int(m.sum())}, "
          f"DR4 {len(C['f6_R'])}")
    return dict(np.load(CACHE))


def excess(n, var=None, smooth=0.8, sig=True):
    """Positive antisymmetric excess n(v_R) - n(-v_R) (axis 0 = v_R), smoothed; sig: kept only where significant (p < P_SIG)."""
    d = D.maps_from(n, var)
    s = gaussian_filter(n, smooth)
    ex = np.clip(s - s[::-1], 0, None)
    keep = ((d["p"] < P_SIG) if sig else True) & (ex > 0)
    lab, nl = label(keep, structure=np.ones((3, 3)))              # drop islands < MIN_PIX pixels (8-connected: diagonal neighbours count;
    # with 4-connectivity DR4's Beret, 7 significant pixels touching diagonally, was removed)
    size = np.bincount(lab.ravel(), minlength=nl + 1)
    keep &= size[lab] >= MIN_PIX
    return np.where(keep, ex, 0.0)


def excess_dillamore2025_style(n):
    """Positive antisymmetric excess drawn so that the Beret shows as in Dillamore et al. (2025) Fig. 4 (user, 2026-12-14: "make Beret more
    prominent, similar to Dillamore et al. 2025"). Dillamore: smooth contours of the positive antisymmetric part, no mask, log levels; their
    significance test (binomial p < 0.01) uses 20 km/s cells. Here (style G, check_contour_style_beret_prominence.py and PROGRESS
    2026-12-14): n smoothed by 1 px (10 km/s) before the difference; kept where EITHER our 10 km/s test (p < 0.01, islands >= 4 px) OR
    their 20 km/s test (p < 0.01 in 2 x 2 rebinned cells, islands >= 2 cells) passes; the mask is smoothed by 0.7 px so the contours round
    off. Returns (map, levels): 20 log-spaced levels over 5 decades below the peak.
    Why both tests: the 20 km/s test alone (style E) brings out the Beret but washes out the narrow Hat arc along the OLR (Hat share inside
    the OLR at Omega_b 33.0: 0.15 vs 0.71); with both, DR4's Beret reaches 6 levels (2 with excess()), Iphicles 9 (6), the Hat arc 14 (13),
    and the Hat share is 0.69."""
    from scipy.stats import binom

    def islands(k, nmin):
        lab, q = label(k, structure=np.ones((3, 3)))
        return k & (np.bincount(lab.ravel(), minlength=q + 1)[lab] >= nmin)
    s = gaussian_filter(n, 1.0)
    anti = np.clip(s - s[::-1], 0, None)
    nv, nl = n.shape
    m = np.pad(n, ((0, 0), (0, nl % 2)))
    r = m.reshape(nv // 2, 2, m.shape[1] // 2, 2).sum(axis=(1, 3))
    k20 = islands(binom.sf(np.round(r) - 1, np.round(r + r[::-1]), 0.5) < 0.01, 2)
    k20 = np.repeat(np.repeat(k20, 2, 0), 2, 1)[:, :nl]
    k10 = islands(D.maps_from(n)["p"] < 0.01, 4)
    ex = anti * gaussian_filter((k10 | k20).astype(float), 0.7)
    return ex, ex.max() * np.logspace(-5.0, -0.05, 20)


def fig4(M):
    Z = np.load(SEPS)
    W, H = 7.1, 3.35
    fig, ax = plt.subplots(1, 2, figsize=(W, H), sharey=True)
    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.15, top=0.80, wspace=0.06)
    xc = 0.5 * (D.VB[0][1:] + D.VB[0][:-1])
    yc = 0.5 * (D.VB[1][1:] + D.VB[1][:-1])
    # both: significant excess only (DR4 binomial, model normal test on the weighted counts; p < 0.01) in islands of >= 4 pixels. Tried
    # without the test for the model (2026-12-12): contours then fill the whole v_R > 0 disc quadrant and shot noise dominates at low L_z
    for a, ex, title in ((ax[0], excess(M["dr4_n4"]), "Gaia DR4"), (ax[1], excess(M["mod_n4"], M["mod_v4"]), rf"Model ($\eta = {ETA:g}$)")):
        lv = ex.max() * np.logspace(-4.0, -0.05, 20)              # 4 decades: halo excess (Iphicles, Beret) is 1e-3..2e-4 of Hercules
        a.contour(xc, yc, ex.T, levels=lv, colors=INK, linewidths=0.55)
        for nm, rv, col in RES:                                   # trapping regions (separatrices) of the adopted bar, steady at Omega_b
            a.contour(Z["vR"], Z["vphi"], gaussian_filter(Z[nm.replace(":", "to")].astype(float), 0.7).T, levels=[0.5], colors=[col],
                      linewidths=1.4)
        a.set(xlim=(-400, 400), ylim=(-150, 350), xlabel=r"$v_R$ [km s$^{-1}$]")
        a.set_xticks(np.arange(-300, 301, 100))
        a.set_title(title, fontsize=13)
    ax[0].set_ylabel(r"$L_z / R_0$ [km s$^{-1}$]")
    for txt, xy, kw in (("Hercules", (182, 98), {}), ("Sirius/Horn", (-160, 268), dict(ha="right")), ("Hat", (88, 338), {}),
                        ("Iphicles", (-150, -55), dict(fontweight="bold", ha="center")),
                        ("Beret", (-305, -55), dict(fontweight="bold", ha="center"))):
        ax[0].text(*xy, txt, fontsize=10.5, color=INK, va="center", **kw)
    for nm, xy, col in (("CR", (-118, 152), "tab:blue"), ("OLR", (-240, 160), "tab:orange"), ("1:1", (-312, 185), "tab:green"),
                        ("3:2", (-362, 150), "tab:red")):
        ax[1].text(*xy, nm, fontsize=10.5, color=col, ha="center", va="center", fontweight="bold")
    fig.suptitle(rf"Resonances at $\Omega_b = {OM:.1f}$ km s$^{{-1}}$ kpc$^{{-1}}$", fontsize=14, y=0.98)
    return fig, ax


def fig6(M):
    W = 7.0
    fig, ax = plt.subplots(2, 2, figsize=(W, 7.1), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.105, right=0.985, bottom=0.075, top=0.885, wspace=0.07, hspace=0.17)
    ext = [RB[0], RB[-1], VB6[0], VB6[-1]]
    for i, (n, lab) in enumerate(((M["dr4_n6"], "Gaia DR4"), (M["mod_n6"], "Model"))):
        a = ax[i, 0]
        a.imshow(np.ma.masked_where(n <= 0, n).T, origin="lower", extent=ext, aspect="auto", cmap="magma",
                 norm=LogNorm(vmin=max(1, n[n > 0].min()), vmax=n.max()), rasterized=True)
        a.set_title(lab, fontsize=13)
        ex = np.clip(n - n[:, ::-1], 0, None)                     # raw positive excess n(R, v_R) - n(R, -v_R), as Dillamore
        ex = np.ma.masked_where(ex <= 0, ex)
        a = ax[i, 1]
        a.imshow(ex.T, origin="lower", extent=ext, aspect="auto", cmap="Greys",
                 norm=PowerNorm(0.5, vmin=0, vmax=np.percentile(ex.compressed(), 99)), rasterized=True)
        a.set_title(rf"{lab}, $v_R$ asymmetric excess", fontsize=13)
    for nm, rv, colr in RES:
        v = M[f"track_{nm}"]
        for s in (1, -1):
            ax[1, 1].plot(M["track_R"], s * v, ls="--", color=colr, lw=1.2)
    for txt, xy, xyt in (("Iphicles", (9.6, -105), (13.2, 30)), ("Beret", (10.0, -262), (13.4, -330))):
        ax[0, 1].annotate(txt, xy=xy, xytext=xyt, fontsize=11.5, color=INK, ha="center", va="center",
                          arrowprops=dict(arrowstyle="-", color=INK, lw=1.2, shrinkA=6, shrinkB=0))
    for a in ax[:, 0]:
        a.set_ylabel(r"$v_R$ [km s$^{-1}$]")
    for a in ax[1]:
        a.set_xlabel(r"$R$ [kpc]")
    for a in ax.ravel():
        a.set(xlim=(RB[0], RB[-1]), ylim=(-400, 400))
    fig.suptitle(r"Radial phase space ($|\phi - \phi_\odot| < 15^\circ$, $0 < L_z < 500$ kpc km s$^{-1}$)" + "\n"
                 rf"model: $\Omega_b = {OM:.1f}$ km s$^{{-1}}$ kpc$^{{-1}}$, $\eta = {ETA:g}$", fontsize=13.5, y=0.995)
    return fig, ax


def save(fig, name):
    out = FIG_DIR / f"{name}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    for ext in (".png", ".pdf"):
        fig.savefig(out.with_suffix(ext), pad_inches=0.05)
    print(f"saved {rel(out)} (+ .pdf)")


def main():
    set_style()
    M = dict(np.load(CACHE)) if "--replot" in sys.argv and CACHE.exists() else build()
    f, a = fig4(M)
    save(f, FIG4)
    f, a = fig6(M)
    save(f, FIG6)


if __name__ == "__main__":
    main()
