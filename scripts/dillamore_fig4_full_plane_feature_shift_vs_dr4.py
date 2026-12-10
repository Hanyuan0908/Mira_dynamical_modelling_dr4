"""How far in L_z/R0 the models' features sit from DR4's in the Dillamore et al. (2025) Fig. 4 volume (full plane). User, 2026-12-11:
"all resonance predictions seem to be larger than the data shown".

Method:
- Each model's signed-asymmetry map (as in dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models.py: scattered, spatially
  reweighted, population mix fitted) is shifted by k x 10 km/s in L_z/R0. Positive best shift = model features sit that much too high.
- It is correlated with DR4's map inside both footprints, separately for the disc (L_z/R0 150-330) and halo/hot (0-150) regions.
- The best shift is refined with a parabola through the correlation peak.
Usage: python dillamore_fig4_full_plane_feature_shift_vs_dr4.py      (library: best_shift(dmap, mmap, sel))
"""
import numpy as np

import dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models as D
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P

LC = 0.5 * (D.VB[1][1:] + D.VB[1][:-1])
REGIONS = (("disc", (LC >= 150) & (LC <= 330)), ("halo_hot", (LC >= 0) & (LC < 150)))


def best_shift(d, m, sel, kmax=6):
    """d, m: maps_from() dicts of DR4 and model; sel: boolean over the L_z/R0 bins. Returns (corr at 0, best shift [km/s], corr there)."""
    cs = []
    for k in range(-kmax, kmax + 1):                  # the MODEL shifted by k bins (10 km/s): model(L + 10k) against DR4(L)
        ms = np.roll(m["A"], -k, axis=1)
        mf = np.roll(m["foot"], -k, axis=1)
        ok = d["foot"] & sel[None, :] & np.isfinite(d["A"]) & np.isfinite(ms) & mf
        if k > 0:
            ok[:, -k:] = False
        if k < 0:
            ok[:, :-k] = False
        cs.append(np.corrcoef(d["A"][ok], ms[ok])[0, 1])
    cs = np.array(cs)
    ks = np.arange(-kmax, kmax + 1) * 10.0
    j = int(np.argmax(cs))
    best = ks[j]
    if 0 < j < len(cs) - 1:
        den = cs[j - 1] - 2 * cs[j] + cs[j + 1]
        if den != 0:
            best = ks[j] + 5.0 * (cs[j - 1] - cs[j + 1]) / den
    return float(cs[kmax]), float(best), float(cs[j])


def main():
    C = np.load(P.CACHE)
    nd = C["dill_n"]
    d = D.maps_from(nd)
    n_cells, N = D.dr4_spatial()
    for lab, fn in D.RUNS:
        Hp, info = D.model_hists(fn, n_cells)
        coef, rms, frac = D.fit_amplitudes(Hp, nd)
        m = D.maps_from(sum(c * Hp[n]["W"] for c, n in zip(coef, D.POPS)))
        out = []
        for reg, sel in REGIONS:
            c0, b, cb = best_shift(d, m, sel)
            out.append(f"{reg}: corr at shift 0 {c0:+.2f}; best shift {b:+.0f} km/s (corr {cb:+.2f})")
        print(f"{lab}: " + " | ".join(out))


if __name__ == "__main__":
    main()
