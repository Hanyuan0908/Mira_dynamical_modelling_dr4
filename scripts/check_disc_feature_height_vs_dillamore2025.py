"""Why do our model's disc resonance features (CR / Hercules, OLR, the spiral's Sirius) sit HIGHER in v_phi (L_z/R0) than DR4's, while
Dillamore et al. (2025)'s CR matches DR4's Hercules?

Asked by the user (2026-12-13): "the CR (high-vphi) matches the observed signature very nicely in their plot, but ours seems to predict a
higher vphi than the observed CR signature in the high-vphi disk, and then because of that, the vR asymmetry features of OLR and Sirius
(from spiral) are both seems to be higher than the observed signature".
Part 1, measured heights for the steps of compare_dillamore2025_reproduction_to_our_model_step_by_step.py (A their bar + their DF; B our
bar + their DF; C our pipeline; D C + spiral #69), Dillamore Fig. 4 volume:
  * best L_z/R0 shift of the model's disc region (150-330) against DR4 (dillamore_fig4_full_plane_feature_shift_vs_dr4.best_shift;
    positive = model features too high);
  * along the density-weighted mean A(L_z/R0) over v_R 10-100 km/s: the Hercules (CR) peak (max at 130-230) and the end of the outward
    region (first zero crossing above that peak).
Part 2, exact resonance angular momenta of circular orbits (plot_solar_neighbourhood_resonances_data_vs_test_particles.resonance_lines,
Lres / R0) for Omega_b 32.5 / 32.914 x v_c scale 1 / 1.026 (the bar's shape does not enter: S_L, S_A change only the non-axisymmetric part).
Run: python check_disc_feature_height_vs_dillamore2025.py -> results/disc_feature_height_vs_dillamore2025.json
"""
import json

import numpy as np
from scipy.ndimage import gaussian_filter

import dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models as D
import dillamore_fig4_full_plane_feature_shift_vs_dr4 as SH
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
import solar_neighbourhood_resonances_test_particles as tp
from compare_dillamore2025_reproduction_to_our_model_step_by_step import STEPS, pipeline_maps, true_maps
from common import RESULTS_DIR

xc, yc = 0.5 * (D.VB[0][1:] + D.VB[0][:-1]), SH.LC


def profile_features(n):
    s = gaussian_filter(n, 1.0)
    A = np.where(s + s[::-1] > 0, (s - s[::-1]) / np.maximum(s + s[::-1], 1e-12), np.nan)
    w = s + s[::-1]
    band = (xc >= 10) & (xc < 100)
    prof = np.array([np.nansum((A * w)[band, j]) / max(np.nansum(w[band, j][np.isfinite(A[band, j])]), 1e-12) for j in range(len(yc))])
    win = (yc >= 130) & (yc <= 230)
    jp = np.flatnonzero(win)[np.argmax(prof[win])]
    jz = next((j for j in range(jp, len(yc) - 1) if prof[j] > 0 >= prof[j + 1]), None)
    zc = None if jz is None else float(yc[jz] + (yc[jz + 1] - yc[jz]) * prof[jz] / (prof[jz] - prof[jz + 1]))
    return dict(hercules_peak=float(yc[jp]), outward_end=zc, profile=prof.tolist())


def main():
    C = np.load(P.CACHE)
    nd = C["dill_n"].astype(float)
    d = D.maps_from(nd)
    n_cells, _ = D.dr4_spatial()
    disc = dict(SH.REGIONS)["disc"]
    out = dict(DR4=profile_features(nd), steps={}, resonances={})
    print(f"DR4: Hercules peak L_z/R0 {out['DR4']['hercules_peak']:.0f}, outward region ends at {out['DR4']['outward_end']:.0f}")
    for lab, fn, kind in STEPS:
        n4 = (true_maps(fn) if kind == "true" else pipeline_maps(fn, nd, n_cells))[0]
        c0, sh, cb = SH.best_shift(d, D.maps_from(n4), disc)
        pf = profile_features(n4)
        out["steps"][lab] = dict(best_shift=sh, corr0=c0, corr_best=cb, **pf)
        print(f"{lab:52s} disc best shift {sh:+5.1f} km/s (corr {c0:+.2f} -> {cb:+.2f}); Hercules peak {pf['hercules_peak']:.0f}; "
              'outward region ends ' + ('none (stays outward)' if pf['outward_end'] is None else f"{pf['outward_end']:.0f}"), flush=True)
    fit0 = tp.fit
    for om in (32.5, 32.914):
        for vc in (1.0, 1.0261):
            tp.fit = lambda k, om=om, vc=vc: {**fit0("hunter24_vcfit"), "Omega": om, "vc": vc}
            L = P.resonance_lines("hunter24_vcfit", om)["Lres"]
            out["resonances"][f"Omega {om:g}, vc x {vc:g}"] = {k: v / tp.R0 for k, v in L.items()}
            print(f"Omega_b {om:6.3f}, v_c x {vc:.4f}: circular-orbit resonances L_z/R0 = " + ", ".join(f"{k} {v / tp.R0:.1f}" for k, v in L.items()),
                  flush=True)
    tp.fit = fit0
    json.dump(out, open(RESULTS_DIR / "disc_feature_height_vs_dillamore2025.json", "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
