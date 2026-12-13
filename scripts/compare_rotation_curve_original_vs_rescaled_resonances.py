"""The adopted bar with the ORIGINAL Hunter+24 rotation curve (v_c x 1, v_c(R0) 228.8) against the adopted v_c x 1.026 (234.8), bar alone and
with the slow spiral #69, eta 0.003: every disc and halo score against Gaia DR4.

Asked by the user (2026-12-13): "But we also showed that with a slower deceleration rate, we can't reproduce Sirius. How about you make a
resonance plot with the original Hunter+24 rotation curve and we see".
Scores (all models through the paper pipeline: scattered by the DR4 distance errors, reweighted to DR4's spatial cells, mix fitted;
Dillamore Fig. 4 volume for the disc, 'fig6' profile for the halo):
  disc: best L_z/R0 shift of the disc region (positive = model features too high) and the correlations at 0 / at the best shift; sign
        agreement in DR4's significant pixels (disc L_z/R0 >= 150, low L_z < 150); the Hercules peak of the mean A(L_z/R0) over v_R 10-100;
        the Sirius boxes, mean A over v_R 10-100 at L_z/R0 240-265 and 265-285 (negative = inward, DR4 -0.17 / -0.12);
  halo: model - DR4 stream peaks (Iphicles R <= 8.5, Beret), and the CR / OLR stream peaks minus the model's own exact track (L_z 250).
Run: python compare_rotation_curve_original_vs_rescaled_resonances.py -> results/rotation_curve_original_vs_rescaled_resonance_scores.json
"""
import json

import agama
import numpy as np

import dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models as D
import dillamore_fig4_full_plane_feature_shift_vs_dr4 as SH
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
import resonance_check_stream_peaks_gaia_dr4 as sp
import solar_neighbourhood_resonances_test_particles as tp
from check_disc_feature_height_vs_dillamore2025 import profile_features
from compare_dillamore2025_reproduction_to_our_model_step_by_step import pipeline_maps
from common import RESULTS_DIR

RUNS = [("v_c x 1.026 (adopted), bar", "hunter24_vcfit_slowing.npz", "hunter24_vcfit"),
        ("v_c x 1.026 (adopted), bar + #69", "hunter24_vcfit_slowing_spiral69_m2.npz", "hunter24_vcfit"),
        ("v_c x 1 (original H24), bar", "hunter24_vcfit_vc1_slowing.npz", "hunter24_vcfit_vc1"),
        ("v_c x 1 (original H24), bar + #69", "hunter24_vcfit_vc1_slowing_spiral69_m2.npz", "hunter24_vcfit_vc1")]


def sirius_boxes(n):
    s = np.where(np.isfinite(n), n, 0.0)
    from scipy.ndimage import gaussian_filter
    g = gaussian_filter(s, 1.0)
    A = np.where(g + g[::-1] > 0, (g - g[::-1]) / np.maximum(g + g[::-1], 1e-12), np.nan)
    w = g + g[::-1]
    xc = 0.5 * (D.VB[0][1:] + D.VB[0][:-1])
    out = []
    for lo, hi in ((240, 265), (265, 285)):
        m = ((xc >= 10) & (xc < 100))[:, None] & ((SH.LC >= lo) & (SH.LC < hi))[None, :]
        ok = m & np.isfinite(A)
        out.append(float(np.sum(A[ok] * w[ok]) / np.sum(w[ok])))
    return out


def main():
    agama.setUnits(mass=1, length=1, velocity=1)
    C = np.load(P.CACHE)
    nd = C["dill_n"].astype(float)
    d = D.maps_from(nd)
    n_cells, _ = D.dr4_spatial()
    dpk = P.stream_peaks(C["f6_R"].astype(float), C["f6_vR"].astype(float), nboot=0)
    Rc = np.array(dpk["R"])
    disc = dict(SH.REGIONS)["disc"]
    out = dict(DR4=dict(sirius=sirius_boxes(nd), hercules_peak=profile_features(nd)["hercules_peak"]), runs={})
    print(f"DR4: Sirius boxes {out['DR4']['sirius'][0]:+.2f} / {out['DR4']['sirius'][1]:+.2f}; Hercules peak {out['DR4']['hercules_peak']:.0f}")
    for lab, fn, key in RUNS:
        n4, R6, v6 = pipeline_maps(fn, nd, n_cells)
        mp = D.maps_from(n4)
        c0, shift, cb = SH.best_shift(d, mp, disc)
        sg = D.score(d, mp, SH.LC)
        pk = P.stream_peaks(R6, v6, nboot=0)
        b = tp.fit(key)
        pot = tp.axi_potential(key)
        af = agama.ActionFinder(pot)
        tr = {nm: sp.track(pot, af, tp.R0, b["Omega"], rv, Rc) for nm, rv in (("CR", 0.0), ("OLR", 0.5))}
        ip, be = np.array(pk["iphicles"], float), np.array(pk["beret"], float)
        sel = Rc <= 8.5
        r = dict(file=fn, disc_shift=shift, corr0=c0, corr_best=cb,
                 signs_disc=sg["disc_Lz_150_up"]["sign_agree"], signs_lowLz=sg["halo_hot_Lz_below_150"]["sign_agree"],
                 hercules_peak=profile_features(n4)["hercules_peak"], sirius=sirius_boxes(n4),
                 iphicles_minus_dr4=float(np.nanmean((ip - np.array(dpk["iphicles"], float))[sel])),
                 beret_minus_dr4=float(np.nanmean(be - np.array(dpk["beret"], float))),
                 iphicles_minus_own_CR_track=float(np.nanmean((ip - tr["CR"])[sel])), beret_minus_own_OLR_track=float(np.nanmean(be - tr["OLR"])))
        out["runs"][lab] = r
        print(f"{lab:36s} disc shift {shift:+5.1f} (corr {c0:+.2f} -> {cb:+.2f}); signs disc {r['signs_disc']:.2f} / low {r['signs_lowLz']:.2f}; "
              f"Hercules {r['hercules_peak']:.0f}; Sirius {r['sirius'][0]:+.2f} / {r['sirius'][1]:+.2f} | halo - DR4: Iphicles "
              f"{r['iphicles_minus_dr4']:+.1f}, Beret {r['beret_minus_dr4']:+.1f}; - own track: CR {r['iphicles_minus_own_CR_track']:+.1f}, "
              f"OLR {r['beret_minus_own_OLR_track']:+.1f}", flush=True)
    json.dump(out, open(RESULTS_DIR / "rotation_curve_original_vs_rescaled_resonance_scores.json", "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
