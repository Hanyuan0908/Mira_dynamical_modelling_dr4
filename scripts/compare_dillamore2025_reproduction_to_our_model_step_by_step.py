"""From Dillamore et al. (2025)'s set-up to our paper model, one change at a time, each scored against Gaia DR4 on both targets.

Asked by the user (2026-12-13): "To show your point, try to reproduce their result exactly and then you can tell the difference."
Steps:
  A  their bar (published Hunter+24, Omega_b 32.5, phi_b 30, eta 0.003) + their DF (hot disc + halo), TRUE positions  [the reproduction]
  B  OUR bar (Omega_b 32.914, phi_b 24.05, S_L 1.173, S_A 1.066, S_Vc 1.026, eta 0.003) + their DF, TRUE positions
  C  our bar, ALL populations (cold disc + hot disc + halo), scattered by the DR4 distance errors, reweighted to DR4's spatial cells, mix
     fitted (the paper pipeline; disc) / hot disc + halo scattered ('fig6' profile; halo)
  D  C + the slow m = 2 spiral #69 (eta 0.003)
Disc target (Dillamore Fig. 4 volume): sign agreement with DR4's significant pixels (|A| > 0.1, p < 0.01) at L_z/R0 >= 150 (disc) and
< 150 (low L_z), D.score; correlation of the signed asymmetry A with DR4 inside DR4's footprint.
Halo target: stream peaks (Dillamore recipe) minus DR4's, Iphicles (R <= 8.5) and Beret; positive = model at smaller |v_R|.
Run: python compare_dillamore2025_reproduction_to_our_model_step_by_step.py -> results/dillamore2025_to_our_model_step_by_step.json
"""
import json

import numpy as np

import dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models as D
import dillamore_fig4_full_plane_feature_shift_vs_dr4 as SH
import model_distance_error_scatter as MS
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
import solar_neighbourhood_resonances_test_particles as tp
from common import RESULTS_DIR

STEPS = [("A their bar + their DF, true positions", "dillamore2025_slowing_reproduction.npz", "true"),
         ("B our bar + their DF, true positions", "hunter24_vcfit_slowing.npz", "true"),
         ("C our bar, all populations, scattered + reweighted", "hunter24_vcfit_slowing.npz", "pipeline"),
         ("D C + slow spiral #69", "hunter24_vcfit_slowing_spiral69_m2.npz", "pipeline")]


def true_maps(fn):
    z = np.load(tp.OUT / fn)
    rw, pop = z["rows"].astype(float), z["pop"]
    rw = rw[pop >= 1]
    v4 = (np.abs(rw[:, 0] - tp.R0) < 1) & (np.abs(rw[:, 1]) < 15) & (np.abs(rw[:, 2]) < 2)
    n4 = np.histogram2d(rw[v4, 3], rw[v4, 0] * rw[v4, 4] / tp.R0, bins=D.VB)[0]
    Lz = rw[:, 0] * rw[:, 4]
    v6 = (Lz > 0) & (Lz < 500) & (np.abs(rw[:, 1]) < 15) & (np.abs(rw[:, 2]) < 2)
    return n4, rw[v6, 0], rw[v6, 3]


def pipeline_maps(fn, nd, n_cells):
    Hp, _ = D.model_hists(fn, n_cells)
    coef, _, _ = D.fit_amplitudes(Hp, nd)
    n4 = sum(c * Hp[n]["W"] for c, n in zip(coef, D.POPS))
    z = np.load(tp.OUT / fn)
    rw, pop = z["rows"], z["pop"]
    Lz0 = rw[:, 0] * rw[:, 4]
    pre = (pop >= 1) & (Lz0 > -300) & (Lz0 < 800) & (np.abs(rw[:, 1]) < 20) & (np.abs(rw[:, 2]) < 2.5)
    sc, keep = MS.scatter_rows(rw[pre], "fig6")
    sc = sc[keep]
    Lz = sc[:, 0] * sc[:, 4]
    m = (Lz > 0) & (Lz < 500) & (np.abs(sc[:, 1]) < 15) & (np.abs(sc[:, 2]) < 2)
    return n4, sc[m, 0].astype(float), sc[m, 3].astype(float)


def main():
    C = np.load(P.CACHE)
    nd = C["dill_n"].astype(float)
    d = D.maps_from(nd)
    n_cells, _ = D.dr4_spatial()
    dpk = P.stream_peaks(C["f6_R"].astype(float), C["f6_vR"].astype(float), nboot=0)
    Rc = np.array(dpk["R"])
    out = {}
    for lab, fn, kind in STEPS:
        if not (tp.OUT / fn).exists():
            print(f"missing {fn}")
            continue
        n4, R6, v6 = true_maps(fn) if kind == "true" else pipeline_maps(fn, nd, n_cells)
        mp = D.maps_from(n4)
        sc = D.score(d, mp, SH.LC)
        both = d["foot"] & mp["foot"] & np.isfinite(d["A"]) & np.isfinite(mp["A"])
        corr = float(np.corrcoef(d["A"][both], mp["A"][both])[0, 1])
        pk = P.stream_peaks(R6, v6, nboot=0)
        di = (np.array(pk["iphicles"], float) - np.array(dpk["iphicles"], float))[Rc <= 8.5]
        db = np.array(pk["beret"], float) - np.array(dpk["beret"], float)
        out[lab] = dict(file=fn, kind=kind, sign=sc, corr_A=corr, iphicles_minus_dr4=float(np.nanmean(di)), beret_minus_dr4=float(np.nanmean(db)))
        print(f"{lab:52s} disc signs {sc['disc_Lz_150_up']['sign_agree']:.2f} (covers {sc['disc_Lz_150_up']['model_covers']:.2f}), "
              f"low-L_z signs {sc['halo_hot_Lz_below_150']['sign_agree']:.2f} (covers {sc['halo_hot_Lz_below_150']['model_covers']:.2f}), "
              f"corr(A) {corr:+.2f} | Iphicles {np.nanmean(di):+.1f}, Beret {np.nanmean(db):+.1f} km/s", flush=True)
    json.dump(out, open(RESULTS_DIR / "dillamore2025_to_our_model_step_by_step.json", "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
