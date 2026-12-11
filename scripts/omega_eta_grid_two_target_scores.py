"""Scores of the (Omega_b today, eta) grid of the adopted bar (run_omega_eta_grid_adopted_bar.sh) on the TWO targets chosen by the user
(Decision (user) 2026-12-11: "first match the vR-vphi space (in 1 kpc volume), and the R-vR pattern in the halo").

T1, the v_R - L_z/R0 plane in Dillamore et al.'s 1 kpc volume (dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models.py: scattered,
reweighted to DR4's spatial distribution, population mix fitted):
- the best L_z/R0 shift of the disc features (L_z/R0 150-330; positive = model too high; 0 wanted) and the correlation there;
- the sign agreement of DR4's significant pixels (disc and halo/hot regions).
T2, the halo R - v_R streams (Dillamore et al. Fig. 6 recipe, hot disc + halo, scattered with the 'fig6' profile, as
bar_plus_spiral_forward_comparisons.py):
- mean model - DR4 peak v_R of Iphicles (R <= 8.5) and Beret (all R): 0 wanted, positive = model inside DR4;
- the CR / OLR chevron strengths (inward-fraction excess at R 7-9; DR4 +0.28 / +0.07).
Grid: Omega_b {31, 32.914, 35} x eta {0 (constant), 0.0005, 0.0015, 0.003}; runs missing so far are skipped.
Usage: python omega_eta_grid_two_target_scores.py
Output: results/omega_eta_grid_two_target_scores.json, figures/omega_eta_grid_two_targets_disc_feature_shift_and_halo_stream_offsets.png
"""
import json

import numpy as np

import solar_neighbourhood_resonances_test_particles as tp
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
import model_distance_error_scatter as MS
import dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models as D
import dillamore_fig4_full_plane_feature_shift_vs_dr4 as SH
from halo_chevrons_deceleration_scan_vs_dr4 import box_excess
from common import RESULTS_DIR, set_style, savefig, INK, BLUE_RAMP

OMS = (31.0, 32.914, 35.0)
ETAS = (0.0, 0.0005, 0.0015, 0.003)                  # 0.0005: the small-deceleration row (user, 2026-12-11)
OM_LO, OM_HI = 31.71, 34.04
ECOL = {0.0: "0.45", 0.0005: BLUE_RAMP[2], 0.0015: BLUE_RAMP[4], 0.003: BLUE_RAMP[6]}


def run_file(om, eta):
    if abs(om - 32.914) < 1e-6 and eta == 0.003:
        return "hunter24_vcfit_slowing.npz"                                  # the adopted run (2026-12-09), same set-up
    if eta == 0.0:
        return f"hunter24_vcfit_constant_grid_omega{om:g}.npz"
    return f"hunter24_vcfit_slowing_eta{eta:g}_grid_omega{om:g}.npz"


def halo_scores(fn, dpk):
    sim = np.load(tp.OUT / fn)
    rw, pop, pid = sim["rows"], sim["pop"], sim["pid"]
    Lz0 = rw[:, 0] * rw[:, 4]
    pre = (pop >= 1) & (Lz0 > -300) & (Lz0 < 800) & (np.abs(rw[:, 1]) < 20) & (np.abs(rw[:, 2]) < 2.5)
    sc, keep = MS.scatter_rows(rw[pre], "fig6")
    sc, pk = sc[keep], pid[pre][keep]
    Lz = sc[:, 0] * sc[:, 4]
    m = (Lz > 0) & (Lz < 500) & (np.abs(sc[:, 1]) < 15) & (np.abs(sc[:, 2]) < 2)
    q = P.stream_peaks(sc[m, 0], sc[m, 3], pid=pk[m], nboot=50)
    Rc = np.array(dpk["R"])
    r = dict(peaks=q)
    for k, use in (("iphicles", Rc <= 8.5), ("beret", np.ones(len(Rc), bool))):
        dd = (np.array(q[k], float) - np.array(dpk[k], float))[use]
        r[f"mean_{k}"], r[f"rms_{k}"] = float(np.nanmean(dd)), float(np.sqrt(np.nanmean(dd ** 2)))
    r["cr_box"] = box_excess(sc[m, 0], sc[m, 3], 7, 9, 120, 200)
    r["olr_box"] = box_excess(sc[m, 0], sc[m, 3], 7, 9, 250, 330)
    r["n_halo_sample"] = int(m.sum())
    return r


def plane_scores(fn, d, nd, n_cells):
    Hp, info = D.model_hists(fn, n_cells)
    coef, rms, frac = D.fit_amplitudes(Hp, nd)
    W = sum(c * Hp[n]["W"] for c, n in zip(coef, D.POPS))
    mp = D.maps_from(W)
    r = dict(fitted_fraction={n: float(f) for n, f in zip(D.POPS, frac)}, log_density_rms=rms, sign=D.score(d, mp, SH.LC))
    for reg, sel in SH.REGIONS:
        c0, b, cb = SH.best_shift(d, mp, sel)
        r[f"shift_{reg}"] = dict(corr_at_0=c0, best_shift=b, corr_best=cb)
    return r


def main():
    import matplotlib.pyplot as plt
    set_style()
    C = np.load(P.CACHE)
    nd = C["dill_n"]
    d = D.maps_from(nd)
    n_cells, _ = D.dr4_spatial()
    dpk = P.stream_peaks(C["f6_R"].astype(float), C["f6_vR"].astype(float), nboot=100)
    cr_d = box_excess(C["f6_R"], C["f6_vR"], 7, 9, 120, 200)
    olr_d = box_excess(C["f6_R"], C["f6_vR"], 7, 9, 250, 330)
    out = dict(DR4=dict(cr_box=cr_d, olr_box=olr_d), runs={})
    for om in OMS:
        for eta in ETAS:
            fn = run_file(om, eta)
            if not (tp.OUT / fn).exists():
                print(f"missing: {fn}", flush=True)
                continue
            r = dict(Omega=om, eta=eta, file=fn, plane=plane_scores(fn, d, nd, n_cells), halo=halo_scores(fn, dpk))
            out["runs"][f"{om:g}_{eta:g}"] = r
            p, h = r["plane"], r["halo"]
            print(f"Omega {om:6.3f} eta {eta:<6g} | T1 disc shift {p['shift_disc']['best_shift']:+5.1f} km/s (corr {p['shift_disc']['corr_at_0']:+.2f}"
                  f" -> {p['shift_disc']['corr_best']:+.2f}), sign agree disc {p['sign']['disc_Lz_150_up']['sign_agree']:.2f} halo "
                  f"{p['sign']['halo_hot_Lz_below_150']['sign_agree']:.2f} | T2 Iphicles {h['mean_iphicles']:+5.1f} (rms {h['rms_iphicles']:4.1f}), "
                  f"Beret {h['mean_beret']:+5.1f} (rms {h['rms_beret']:4.1f}), CR / OLR box {h['cr_box']:+.3f} / {h['olr_box']:+.3f} "
                  f"(DR4 {cr_d:+.3f} / {olr_d:+.3f})", flush=True)
    json.dump(out, open(RESULTS_DIR / "omega_eta_grid_two_target_scores.json", "w"), indent=1, default=float)
    panels = ((lambda r: r["plane"]["shift_disc"]["best_shift"], r"T1: disc features, best $L_z/R_0$ shift [km s$^{-1}$]", 0.0,
               "(a) 1 kpc plane: how far the model's disc features sit too high"),
              (lambda r: r["plane"]["sign"]["disc_Lz_150_up"]["sign_agree"], "T1: sign agreement, disc pixels", None,
               "(b) 1 kpc plane: sign agreement in DR4's significant disc pixels"),
              (lambda r: r["plane"]["sign"]["halo_hot_Lz_below_150"]["sign_agree"], "T1: sign agreement, halo/hot pixels", None,
               r"(c) 1 kpc plane: sign agreement at $L_z/R_0$ < 150"),
              (lambda r: r["halo"]["mean_iphicles"], r"T2: Iphicles, model − DR4 peak $v_R$ [km s$^{-1}$]", 0.0,
               "(d) halo CR stream (R ≤ 8.5): positive = model inside DR4"),
              (lambda r: r["halo"]["mean_beret"], r"T2: Beret, model − DR4 peak $v_R$ [km s$^{-1}$]", 0.0,
               "(e) halo OLR stream: positive = model inside DR4"),
              (lambda r: r["halo"]["cr_box"], "T2: CR chevron strength (R 7–9)", cr_d, "(f) halo CR chevron strength (dashed: DR4)"))
    fig, ax = plt.subplots(2, 3, figsize=(20, 11), layout="constrained")
    for a, (f, ylab, ref, ttl) in zip(ax.ravel(), panels):
        a.axvspan(OM_LO, OM_HI, color=BLUE_RAMP[0], alpha=0.8, lw=0)
        for eta in ETAS:
            xs = [om for om in OMS if f"{om:g}_{eta:g}" in out["runs"]]
            ys = [f(out["runs"][f"{om:g}_{eta:g}"]) for om in xs]
            if xs:
                a.plot(xs, ys, "o-", color=ECOL[eta], lw=2, ms=8, label="constant bar" if eta == 0 else f"η = {eta:g}")
        if ref is not None:
            a.axhline(ref, color=INK, ls="--", lw=1.3)
        a.set(xlabel=r"bar pattern speed today $\Omega_b$ [km s$^{-1}$ kpc$^{-1}$]", ylabel=ylab, title=ttl, xlim=(30.5, 35.5))
    ax[0, 0].legend(loc="best", fontsize=11)
    fig.suptitle("Adopted bar (shape and $v_c$ fixed): pattern speed today × deceleration rate (bar age fixed), scored on the two targets; "
                 r"shaded: our Mira $\Omega_b$ 16–84%; models scattered by the DR4 distance errors", fontsize=14)
    savefig(fig, "omega_eta_grid_two_targets_disc_feature_shift_and_halo_stream_offsets")


if __name__ == "__main__":
    main()
