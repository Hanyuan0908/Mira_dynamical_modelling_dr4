"""The two target maps for every point of the (Omega_b today, eta) grid of the adopted bar, next to Gaia DR4 (Decision (user) 2026-12-11:
first match the v_R-v_phi plane in the 1 kpc volume and the halo R-v_R pattern). Scores: omega_eta_grid_two_target_scores.py.

Figure 1: the signed asymmetry A = [n(v_R) - n(-v_R)] / [n(v_R) + n(-v_R)] in the (v_R, L_z/R0) plane of Dillamore et al. (2025) Fig. 4.
- Volume |R - R0| < 1, |phi - phi_sun| < 15 deg, |z| < 2, parallax/error > 10.
- Models as dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models.py: scattered, reweighted to DR4's spatial distribution,
  population mix fitted. Shown inside DR4's footprint.
- Dashed: CR / 4:1 OLR / OLR of each panel's own Omega_b.
Figure 2: the antisymmetric part [n(v_R) - n(-v_R)] / column total of n(R, v_R) for 0 < L_z < 500, Dillamore et al. Fig. 6.
- |phi - phi_sun| < 15 deg, |z| < 2; models: hot disc + halo, scattered ('fig6' profile).
- Black symbols: DR4 stream peaks. Coloured: the model's (Iphicles filled circles, Beret open squares).
- Dashed: exact CR / OLR orbits at L_z = 250 for each panel's own Omega_b.
Rows: constant bar, eta 0.0005, 0.0015, 0.003 (bar age fixed). Columns: DR4, Omega_b 31, 32.914, 35.
Usage: python omega_eta_grid_two_target_maps.py   (maps cached in results/omega_eta_grid_two_target_maps.npz; --replot reuses them)
Output: figures/omega_eta_grid_1kpc_velocity_plane_signed_asymmetry_vs_gaia_dr4.png,
        figures/omega_eta_grid_halo_radial_phase_space_streams_vs_gaia_dr4.png
"""
import json
import sys

import numpy as np

import solar_neighbourhood_resonances_test_particles as tp
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
import model_distance_error_scatter as MS
import dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models as D
import omega_eta_grid_two_target_scores as G
from common import RESULTS_DIR, set_style, savefig, ACCENT, BLUE_RAMP, INK

CACHE = RESULTS_DIR / "omega_eta_grid_two_target_maps.npz"
KEY = "hunter24_vcfit"


def halo_map(R6, v6):
    h6 = np.histogram2d(R6, v6, bins=(P.RB6, P.VB6))[0]
    return (h6 - h6[:, ::-1]) / np.maximum(h6.sum(1, keepdims=True), 1)


def build():
    C = np.load(P.CACHE)
    nd = C["dill_n"]
    d = D.maps_from(nd)
    n_cells, _ = D.dr4_spatial()
    out = dict(dr4_A=d["A"], dr4_foot=d["foot"], dr4_A6=halo_map(C["f6_R"], C["f6_vR"]))
    for om in G.OMS:
        for eta in G.ETAS:
            fn = G.run_file(om, eta)
            Hp, _ = D.model_hists(fn, n_cells)
            coef, _, _ = D.fit_amplitudes(Hp, nd)
            out[f"A_{om:g}_{eta:g}"] = D.maps_from(sum(c * Hp[n]["W"] for c, n in zip(coef, D.POPS)))["A"]
            sim = np.load(tp.OUT / fn)
            rw, pop = sim["rows"], sim["pop"]
            Lz0 = rw[:, 0] * rw[:, 4]
            pre = (pop >= 1) & (Lz0 > -300) & (Lz0 < 800) & (np.abs(rw[:, 1]) < 20) & (np.abs(rw[:, 2]) < 2.5)
            sc, keep = MS.scatter_rows(rw[pre], "fig6")
            sc = sc[keep]
            Lz = sc[:, 0] * sc[:, 4]
            m = (Lz > 0) & (Lz < 500) & (np.abs(sc[:, 1]) < 15) & (np.abs(sc[:, 2]) < 2)
            out[f"A6_{om:g}_{eta:g}"] = halo_map(sc[m, 0], sc[m, 3])
            print(f"maps done: Omega {om:g}, eta {eta:g}", flush=True)
    for om in G.OMS:
        RL = P.resonance_lines(KEY, om)
        out[f"res_r_{om:g}"] = RL["r"]
        out["res_VR"], out["res_VP"], out["res_Rg"] = RL["VR"], RL["VP"], RL["Rg"]
        for nm in ("CR", "OLR"):
            out[f"track_{nm}_{om:g}"] = RL["tracks"][nm]
    np.savez(CACHE, **out)
    return dict(np.load(CACHE))


def main():
    import matplotlib.pyplot as plt
    set_style()
    M = dict(np.load(CACHE)) if "--replot" in sys.argv and CACHE.exists() else build()
    S = json.load(open(RESULTS_DIR / "omega_eta_grid_two_target_scores.json"))
    C = np.load(P.CACHE)
    dpk = P.stream_peaks(C["f6_R"].astype(float), C["f6_vR"].astype(float), nboot=100)
    ext = [D.VB[0][0], D.VB[0][-1], D.VB[1][0], D.VB[1][-1]]
    ext6 = [P.RB6[0], P.RB6[-1], P.VB6[0], P.VB6[-1]]
    rowlab = {0.0: "constant bar", 0.0005: "η = 0.0005", 0.0015: "η = 0.0015", 0.003: "η = 0.003"}
    box = dict(boxstyle="round,pad=0.25", fc="white", ec="0.6", lw=0.6, alpha=0.9)
    # ---------------- figure 1: the 1 kpc plane
    fig, ax = plt.subplots(len(G.ETAS), 4, figsize=(22, 5.5 * len(G.ETAS)), layout="constrained")
    for i, eta in enumerate(G.ETAS):
        for j in range(4):
            a = ax[i, j]
            if j == 0:
                A, lab = M["dr4_A"], f"Gaia DR4 (row: {rowlab[eta]})"
            else:
                om = G.OMS[j - 1]
                A, lab = M[f"A_{om:g}_{eta:g}"], f"$\\Omega_b$ {om:g}, {rowlab[eta]}"
                for nm, rv, col in (("CR", 0.0, ACCENT), ("4:1 OLR", 0.25, BLUE_RAMP[3]), ("OLR", 0.5, BLUE_RAMP[5])):
                    a.contour(M["res_VR"], M["res_VP"], M[f"res_r_{om:g}"], levels=[rv], colors=[col], linewidths=1.3, linestyles="--")
                r = S["runs"][f"{om:g}_{eta:g}"]["plane"]
                a.text(0.97, 0.03, f"disc features {r['shift_disc']['best_shift']:+.0f} km/s too high (corr {r['shift_disc']['corr_best']:+.2f})\n"
                       f"signs agree: disc {r['sign']['disc_Lz_150_up']['sign_agree']:.0%}, halo/hot {r['sign']['halo_hot_Lz_below_150']['sign_agree']:.0%}",
                       transform=a.transAxes, ha="right", va="bottom", fontsize=10.5, bbox=box)
            im = a.imshow(np.ma.masked_where(~M["dr4_foot"].astype(bool) | ~np.isfinite(A), A).T, origin="lower", extent=ext, aspect="auto",
                          cmap="RdBu_r", vmin=-0.6, vmax=0.6)
            a.set(xlim=(-350, 350), ylim=(-60, 380), xlabel=r"$v_R$ [km s$^{-1}$]", ylabel=r"$L_z / R_0$ [km s$^{-1}$]")
            P.tag(a, lab)
    for nm, col in (("CR", ACCENT), ("4:1 OLR", BLUE_RAMP[3]), ("OLR", BLUE_RAMP[5])):
        ax[0, 1].plot([], [], "--", color=col, lw=1.3, label=nm)
    ax[0, 1].legend(loc="upper right", fontsize=10.5, title="each panel's own $\\Omega_b$", title_fontsize=10)
    fig.colorbar(im, ax=ax, location="bottom", shrink=0.5, aspect=40, pad=0.01,
                 label=r"$A = [n(v_R) - n(-v_R)] / [n(v_R) + n(-v_R)]$ (red: excess at that $v_R$)")
    fig.suptitle("Target 1, the 1 kpc velocity plane (Dillamore et al. 2025 Fig. 4 volume): Gaia DR4 against the adopted bar at three "
                 "pattern speeds today and four deceleration rates (bar age fixed)\nmodels scattered by the DR4 distance errors, reweighted "
                 "to DR4's spatial distribution, population mix fitted; shown inside DR4's footprint", fontsize=14)
    savefig(fig, "omega_eta_grid_1kpc_velocity_plane_signed_asymmetry_vs_gaia_dr4")
    plt.close(fig)
    # ---------------- figure 2: the halo R - v_R pattern
    fig, ax = plt.subplots(len(G.ETAS), 4, figsize=(22, 5.2 * len(G.ETAS)), layout="constrained")
    Rc = np.array(dpk["R"])
    for i, eta in enumerate(G.ETAS):
        for j in range(4):
            a = ax[i, j]
            if j == 0:
                A6, lab = M["dr4_A6"], f"Gaia DR4 (row: {rowlab[eta]})"
            else:
                om = G.OMS[j - 1]
                A6, lab = M[f"A6_{om:g}_{eta:g}"], f"$\\Omega_b$ {om:g}, {rowlab[eta]}"
                for nm, col in (("CR", ACCENT), ("OLR", BLUE_RAMP[5])):
                    a.plot(M["res_Rg"], M[f"track_{nm}_{om:g}"], "--", color=col, lw=1.4)
                h = S["runs"][f"{om:g}_{eta:g}"]["halo"]
                q = h["peaks"]
                a.plot(Rc[Rc <= 8.5], np.array(q["iphicles"], float)[Rc <= 8.5], "o", ms=7, color=ACCENT, mec="white", mew=0.8)
                a.plot(Rc, np.array(q["beret"], float), "s", ms=7, mfc="none", mec=ACCENT, mew=1.8)
                a.text(0.97, 0.03, f"model − DR4: Iphicles {h['mean_iphicles']:+.0f}, Beret {h['mean_beret']:+.0f} km/s\n"
                       f"CR / OLR chevron {h['cr_box']:+.2f} / {h['olr_box']:+.2f} (DR4 +0.28 / +0.07)", transform=a.transAxes, ha="right",
                       va="bottom", fontsize=10.5, bbox=box)
            im = a.imshow(A6.T, origin="lower", extent=ext6, aspect="auto", cmap="RdBu_r", vmin=-0.02, vmax=0.02)
            a.plot(Rc[Rc <= 8.5], np.array(dpk["iphicles"], float)[Rc <= 8.5], "o", ms=6, color=INK)
            a.plot(Rc, np.array(dpk["beret"], float), "s", ms=6, mfc="none", mec=INK, mew=1.5)
            a.set(xlim=(5.5, 10.5), ylim=(-420, 100), xlabel="R [kpc]", ylabel=r"$v_R$ [km s$^{-1}$]")
            P.tag(a, lab)
    for args, kw in ((("o",), dict(color=INK, label="DR4 Iphicles (CR stream)")), (("s",), dict(mfc="none", mec=INK, label="DR4 Beret (OLR stream)")),
                     (("o",), dict(color=ACCENT, label="model Iphicles")), (("s",), dict(mfc="none", mec=ACCENT, mew=1.8, label="model Beret")),
                     (("--",), dict(color=ACCENT, label="exact CR orbit, L$_z$ 250")), (("--",), dict(color=BLUE_RAMP[5], label="exact OLR orbit, L$_z$ 250"))):
        ax[0, 0].plot([], [], *args, **kw)
    ax[0, 0].legend(loc="lower right", fontsize=9.5, ncol=2, framealpha=0.9, frameon=True)
    fig.colorbar(im, ax=ax, location="bottom", shrink=0.5, aspect=40, pad=0.01, label=r"$[n(v_R) - n(-v_R)]$ / column total (red: excess at that $v_R$)")
    fig.suptitle(r"Target 2, the halo $R$–$v_R$ pattern ($0 < L_z < 500$, Dillamore et al. 2025 Fig. 6; inward half shown): Gaia DR4 against the "
                 "adopted bar at three pattern speeds today and four deceleration rates\nmodels (hot disc + halo) scattered by the DR4 distance "
                 "errors; symbols: stream peaks (Dillamore recipe)", fontsize=14)
    savefig(fig, "omega_eta_grid_halo_radial_phase_space_streams_vs_gaia_dr4")


if __name__ == "__main__":
    main()
