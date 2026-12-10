"""How far in L_z/R0 the models' features sit from DR4's in the Dillamore et al. (2025) Fig. 4 volume (full plane). User, 2026-12-11:
"all resonance predictions seem to be larger than the data shown".

Method:
- Each model's signed-asymmetry map (as in dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models.py: scattered, spatially
  reweighted, population mix fitted) is shifted by k x 10 km/s in L_z/R0. Positive best shift = model features sit that much too high.
- It is correlated with DR4's map inside both footprints, separately for the disc (L_z/R0 150-330) and halo/hot (0-150) regions.
- The best shift is refined with a parabola through the correlation peak.
Usage: python dillamore_fig4_full_plane_feature_shift_vs_dr4.py
"""
import numpy as np

import dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models as D
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
C = np.load(P.CACHE); nd = C["dill_n"]
d = D.maps_from(nd)
n_cells, N = D.dr4_spatial()
lc = 0.5 * (D.VB[1][1:] + D.VB[1][:-1])
for lab, fn in D.RUNS:
    Hp, info = D.model_hists(fn, n_cells)
    coef, rms, frac = D.fit_amplitudes(Hp, nd)
    W = sum(c * Hp[n]["W"] for c, n in zip(coef, D.POPS))
    m = D.maps_from(W)
    out = []
    for reg, sel in (("disc L/R0 150-330", (lc >= 150) & (lc <= 330)), ("halo/hot L/R0 0-150", (lc >= 0) & (lc < 150))):
        cs = []
        for k in range(-6, 7):                        # shift the MODEL by k bins (10 km/s): model(L + 10k) compared with DR4(L)
            ms = np.roll(m["A"], -k, axis=1)
            ok = d["foot"] & sel[None, :] & np.isfinite(d["A"]) & np.isfinite(ms) & m["foot"]
            if k > 0: ok[:, -k:] = False
            if k < 0: ok[:, :-k] = False
            a, b = d["A"][ok], ms[ok]
            cs.append(np.corrcoef(a, b)[0, 1])
        cs = np.array(cs); j = int(np.argmax(cs)); ks = np.arange(-6, 7) * 10
        if 0 < j < len(cs) - 1:                         # parabolic refinement
            den = cs[j - 1] - 2 * cs[j] + cs[j + 1]
            best = ks[j] + 5 * (cs[j - 1] - cs[j + 1]) / den if den != 0 else ks[j]
        else:
            best = ks[j]
        out.append(f"{reg}: corr at shift 0 {cs[6]:+.2f}; best shift {best:+.0f} km/s (corr {cs[j]:+.2f})")
    print(f"{lab}: " + " | ".join(out))
