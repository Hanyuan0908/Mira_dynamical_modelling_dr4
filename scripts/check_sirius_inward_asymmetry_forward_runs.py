"""Sirius/Horn in the FORWARD test-particle runs, Dillamore et al. (2025) Fig. 4 volume (|R - R0| < 1 kpc, |phi - phi_sun| < 15 deg,
|z| < 2 kpc, parallax/error > 10): density-weighted mean signed asymmetry A = [n(v_R) - n(-v_R)] / [n(v_R) + n(-v_R)] (1-px smoothed) over
v_R 10-100 km/s (the v_R > 0 half; negative = inward excess, like Sirius/Horn) in the v_phi (L_z/R0) boxes of the 2026-12-10 backward test.
Models as dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models (scattered, reweighted to DR4's spatial cells, mix fitted); also
the cold disc alone.
Asked by the user (2026-12-12): "We have shown that we can explain Sirius with the slow-spiral right? Why that is not shown in the model?"
Run: python check_sirius_inward_asymmetry_forward_runs.py -> results/sirius_inward_asymmetry_forward_runs_dillamore_volume.json
"""
import sys, json
import numpy as np
import dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models as D
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
from common import RESULTS_DIR
from scipy.ndimage import gaussian_filter
xc, yc = 0.5 * (D.VB[0][1:] + D.VB[0][:-1]), 0.5 * (D.VB[1][1:] + D.VB[1][:-1])
BOX = [(150, 190), (190, 215), (215, 235), (240, 265), (265, 285), (285, 310)]
def A_of(n):
    s = gaussian_filter(n, 1.0)
    return np.where(s + s[::-1] > 0, (s - s[::-1]) / np.maximum(s + s[::-1], 1e-12), np.nan), s + s[::-1]
def prof(n, vr=(10, 100)):
    A, w = A_of(n)
    out = []
    for lo, hi in BOX:
        m = ((xc >= vr[0]) & (xc < vr[1]))[:, None] & ((yc >= lo) & (yc < hi))[None, :]
        out.append(float(np.nansum(A[m] * w[m]) / np.sum(w[m][np.isfinite(A[m])])))
    return out
C = np.load(P.CACHE); nd = C["dill_n"].astype(float)
n_cells, _ = D.dr4_spatial()
rows = {"DR4": dict(total=prof(nd))}
RUNS = [("bar, eta 0.003 (adopted run)", "hunter24_vcfit_slowing.npz"),
        ("bar, eta 0.0015", "hunter24_vcfit_slowing_eta0.0015_grid_omega32.914.npz"),
        ("bar + #69, eta 0.003", "hunter24_vcfit_slowing_spiral69_m2.npz"),
        ("bar + #254, eta 0.003", "hunter24_vcfit_slowing_spiral254_m2.npz"),
        ("bar + #69, eta 0.0015 (new)", "hunter24_vcfit_slowing_eta0.0015_grid_omega32.914_spiral69_m2.npz")]
for lab, fn in RUNS:
    Hp, info = D.model_hists(fn, n_cells)
    coef, _, frac = D.fit_amplitudes(Hp, nd)
    tot = sum(c * Hp[k]["W"] for c, k in zip(coef, D.POPS))
    rows[lab] = dict(total=prof(tot), cold=prof(Hp["cold disc"]["W"]), cold_particles=info["cold disc"]["particles"], mix=[float(f) for f in frac])
    print(lab, "done", flush=True)
print(f"{'v_phi box':32s}" + "".join(f"{lo}-{hi:>4}  " for lo, hi in BOX))
for lab, r in rows.items():
    print(f"{lab + ' (mix)':32s}" + "".join(f"{v:+.2f}     " for v in r["total"]))
    if "cold" in r:
        print(f"{lab + ' (cold only)':32s}" + "".join(f"{v:+.2f}     " for v in r["cold"]) + f"  [{r['cold_particles']:,} cold particles]")
json.dump(rows, open(RESULTS_DIR / "sirius_inward_asymmetry_forward_runs_dillamore_volume.json", "w"), indent=1)
print("-> results/sirius_inward_asymmetry_forward_runs_dillamore_volume.json")
