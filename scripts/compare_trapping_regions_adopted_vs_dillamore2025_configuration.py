"""Why do our corotation (and OLR) trapping regions sit differently on the DR4 features than in Dillamore et al. (2025) Fig. 4?

Asked by the user (2026-12-13): "If you see Dillamore+2025's Fig.4, the model matches DR4 very closely with pattern speed 32.5 and eta=0.003,
but why the same setup for us can't reproduce their results? And we see the mismatch between the CR contour and data?"
Configurations (steady-bar trapping regions, resonance_separatrices_adopted_model.py, 5 km/s grid at the Sun, 4 Gyr):
  * adopted:          our Mira fit, Omega_b 32.914, phi_b 24.05, S_L 1.173, S_A 1.066, S_Vc 1.026
  * adopted, phi 30:  the same with the Sun 30 deg from the bar
  * Dillamore 2025:   the published Hunter+24 bar (S_L = S_A = S_Vc = 1), Omega_b 32.5, phi_b 30
Measure: the share of DR4's significant positive v_R excess (n(v_R) - n(-v_R), p < 0.01, Dillamore Fig. 4 volume) in each feature box that
falls inside the matching trapping region: Iphicles / CR (v_R < 0, L_z/R0 < 150), Hercules / CR (v_R > 0, 100-250), Beret / OLR
(v_R -360...-240, L_z/R0 -40...100), Hat / OLR (v_R > 0, L_z/R0 > 270).
Run: python compare_trapping_regions_adopted_vs_dillamore2025_configuration.py
Out: results/trapping_regions_adopted_vs_dillamore2025_configuration.json,
     figures/trapping_regions_on_dr4_adopted_bar_vs_dillamore2025_configuration.png
"""
import json

import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import gaussian_filter

import dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models as D
import plot_paper_dillamore_style_resonances_dr4_vs_best_model as F
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
from common import INK, RESULTS_DIR, savefig, set_style

CONF = {"adopted (Ω_b 32.91, φ_b 24°, rescaled bar)": "resonance_separatrices_adopted_model_constant_omega32.914.npz",
        "adopted bar, φ_b 30°": "resonance_separatrices_adopted_model_constant_omega32.914_adopted_bar_phib30.npz",
        "Dillamore 2025 (published H24, Ω_b 32.5, φ_b 30°)": "resonance_separatrices_adopted_model_constant_omega32.500_dillamore2025_published_hunter24_phib30.npz"}
LS = ["-", "--", ":"]
BOX = {"Iphicles / CR": ("CR", (-400, 0), (-150, 150)), "Hercules / CR": ("CR", (0, 400), (100, 250)),
       "Beret / OLR": ("OLR", (-360, -240), (-40, 100)), "Hat / OLR": ("OLR", (0, 400), (270, 400))}


def main():
    C = np.load(P.CACHE)
    ex = F.excess(C["dill_n"].astype(float))
    xc, yc = 0.5 * (D.VB[0][1:] + D.VB[0][:-1]), 0.5 * (D.VB[1][1:] + D.VB[1][:-1])
    out = {}
    for lab, fn in CONF.items():
        S = np.load(RESULTS_DIR / fn)
        iv = np.clip(np.searchsorted(S["vR"], xc), 0, len(S["vR"]) - 1)
        ip = np.clip(np.searchsorted(S["vphi"], yc), 0, len(S["vphi"]) - 1)
        o = {}
        for bn, (res, vr, lz) in BOX.items():
            box = ((xc >= vr[0]) & (xc < vr[1]))[:, None] & ((yc >= lz[0]) & (yc < lz[1]))[None, :]
            inside = S[res.replace(":", "to")][np.ix_(iv, ip)]
            tot = ex[box].sum()
            o[bn] = dict(share_inside=float(ex[box & inside].sum() / tot) if tot > 0 else None,
                         pocket_pixels_in_box=int((box & inside).sum()))
        out[lab] = o
        print(lab + ": " + "; ".join(f"{bn} {v['share_inside']:.2f}" for bn, v in o.items()))
    json.dump(out, open(RESULTS_DIR / "trapping_regions_adopted_vs_dillamore2025_configuration.json", "w"), indent=1)

    set_style()
    fig, ax = plt.subplots(1, 2, figsize=(15, 6.6), layout="constrained")
    for a, res, col in ((ax[0], "CR", "tab:blue"), (ax[1], "OLR", "tab:orange")):
        a.contour(xc, yc, ex.T, levels=ex.max() * np.logspace(-4.0, -0.05, 20), colors=INK, linewidths=0.5)
        for (lab, fn), ls in zip(CONF.items(), LS):
            S = np.load(RESULTS_DIR / fn)
            a.contour(S["vR"], S["vphi"], gaussian_filter(S[res].astype(float), 0.7).T, levels=[0.5], colors=[col], linewidths=2,
                      linestyles=ls)
            a.plot([], [], ls=ls, color=col, lw=2, label=lab + ": " + ", ".join(
                f"{bn.split(' /')[0]} {out[lab][bn]['share_inside']:.0%}" for bn in BOX if BOX[bn][0] == res))
        a.set(xlim=(-400, 400), ylim=(-150, 350), xlabel="v_R [km/s]", ylabel="L_z / R0 [km/s]",
              title=f"{res} trapping regions (steady bar) on DR4's significant positive v_R excess")
        a.legend(loc="upper left", fontsize=10)
    fig.suptitle("Share of DR4's excess inside the trapping region: our adopted bar vs Dillamore et al. (2025)'s configuration", fontsize=13)
    savefig(fig, "trapping_regions_on_dr4_adopted_bar_vs_dillamore2025_configuration")


if __name__ == "__main__":
    main()
