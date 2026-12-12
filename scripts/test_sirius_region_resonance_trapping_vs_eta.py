"""Is the eta-dependent v_R dipole at the bar's 4:1 OLR (Sirius region) carried by stars TRAPPED in that resonance? Trapped fraction vs eta.

Context (user, 2026-12-12): "prove to me why the bar deceleration rate affect that structure". The resonance attribution
(test_sirius_eta_dependence_resonance_attribution.py) found the Sirius-box asymmetry of the bar-only forward runs concentrated at the
bar's 4:1 OLR, with a dipole that is NON-monotonic in eta: constant -0.04, eta 0.0005 +0.14, 0.0015 +0.33, 0.003 +0.04.
Hypothesis under test: the dipole is made by stars captured into the 4:1 OLR as the slowing bar swept it outward (no sweep for a constant
bar; capture fails if the sweep is too fast), so the trapped fraction should follow the dipole across eta.

Method: for each matched forward run (bar alone at eta 0 / 0.0005 / 0.0015 / 0.003; bar + #69 at 0.003 / 0.0015; Omega_b today 32.914,
bar age fixed), a random subsample (N_SUB) of cold-disc stars (true positions) in the Dillamore volume and the box L_z/R0 240-285,
10 < |v_R| < 100. Each star is integrated 4 Gyr in TODAY's barred potential at constant Omega_b 32.914 (the bar alone, no spiral) and
classified with the slow-angle libration test of resonance_separatrices_gaia_dr4.trapped for the 4:1 OLR (l, m) = (1, 4) and the OLR (1, 2).
Frames: the runs' rows are in a counter-clockwise bar frame with the Sun at azimuth -phi_b (observe()); the trapping code uses the
clockwise convention of the pipeline (Omega = -|Omega_b|); the bar is mirror-symmetric, so y -> -y maps one onto the other. Checked: the
initial conditions return each star's v_R and v_phi.
Run: python test_sirius_region_resonance_trapping_vs_eta.py   (~6 min)
Out: results/sirius_region_resonance_trapping_vs_eta.json
"""
import json
import time

import agama
import numpy as np

import steady_state_likelihood as ssl
import solar_neighbourhood_resonances_test_particles as tp
from resonance_separatrices_gaia_dr4 import NT, T_GYR, trapped
from common import RESULTS_DIR

KEY = "hunter24_vcfit"
RUNS = {"bar, constant": ("hunter24_vcfit_constant_grid_omega32.914.npz", 0.0),
        "bar, η 0.0005": ("hunter24_vcfit_slowing_eta0.0005_grid_omega32.914.npz", 0.0005),
        "bar, η 0.0015": ("hunter24_vcfit_slowing_eta0.0015_grid_omega32.914.npz", 0.0015),
        "bar, η 0.003": ("hunter24_vcfit_slowing.npz", 0.003),
        "bar + #69, η 0.0015": ("hunter24_vcfit_slowing_eta0.0015_grid_omega32.914_spiral69_m2.npz", 0.0015),
        "bar + #69, η 0.003": ("hunter24_vcfit_slowing_spiral69_m2.npz", 0.003)}
RES = {"4:1 OLR": (1, 4), "OLR": (1, 2)}
N_SUB, BOX = 6000, (240.0, 285.0)


def main():
    agama.setUnits(mass=1, length=1, velocity=1)
    axi, bar, _, _, b = tp.potentials(KEY, "constant")
    pot = agama.Potential(axi, bar)
    af = agama.ActionFinder(axi)
    rng = np.random.default_rng(3)
    out = {}
    for lab, (fn, eta) in RUNS.items():
        z = np.load(tp.OUT / fn)
        rw, pop = z["rows"], z["pop"]
        m = (pop == 0) & (np.abs(rw[:, 0] - tp.R0) < 1) & (np.abs(rw[:, 1]) < 15) & (np.abs(rw[:, 2]) < 2)
        L = rw[:, 0] * rw[:, 4] / tp.R0
        sel = np.flatnonzero(m & (L >= BOX[0]) & (L < BOX[1]) & (np.abs(rw[:, 3]) > 10) & (np.abs(rw[:, 3]) < 100))
        sel = rng.choice(sel, min(N_SUB, len(sel)), replace=False)
        w = rw[sel].astype(float)
        psi = np.radians(b["phi_b"] - w[:, 1])                     # clockwise bar frame: psi' = -(-phi_b + dphi)
        R, vR, vphi = w[:, 0], w[:, 3], w[:, 4]
        ic = np.column_stack([R * np.cos(psi), R * np.sin(psi), w[:, 2], vR * np.cos(psi) + vphi * np.sin(psi),
                              vR * np.sin(psi) - vphi * np.cos(psi), w[:, 5]])
        chk_vR = (ic[:, 0] * ic[:, 3] + ic[:, 1] * ic[:, 4]) / R
        chk_vphi = -(ic[:, 0] * ic[:, 4] - ic[:, 1] * ic[:, 3]) / R        # prograde-positive for clockwise rotation
        assert np.allclose(chk_vR, vR, atol=1e-6) and np.allclose(chk_vphi, vphi, atol=1e-6)
        t0 = time.time()
        res = {k: np.zeros(len(ic), bool) for k in list(RES) + ["_finite"]}
        for a in range(0, len(ic), 1000):
            orbs = agama.orbit(potential=pot, ic=ic[a:a + 1000], time=T_GYR / ssl.TIME_UNIT_GYR, trajsize=NT, Omega=-abs(b["Omega"]),
                               accuracy=1e-6, **ssl.ORBIT_KW)
            r = trapped(af, np.stack(orbs[:, 1]), RES)
            for k in res:
                res[k][a:a + 1000] = r[k]
        sgn = np.sign(vR)
        N = len(ic)
        o = dict(file=fn, eta=eta, n_box_subsample=N, A_box=float(sgn.sum() / N), finite=float(res["_finite"].mean()))
        for k in RES:
            t = res[k]
            o[k] = dict(trapped_fraction=float(t.mean()), A_from_trapped=float(sgn[t].sum() / N), A_from_untrapped=float(sgn[~t].sum() / N),
                        A_within_trapped=float(sgn[t].mean()) if t.any() else None)
        out[lab] = o
        print(f"{lab:22s} N {N} A_box {o['A_box']:+.3f} | " + " | ".join(
            f"{k}: trapped {o[k]['trapped_fraction']:.3f}, A from trapped {o[k]['A_from_trapped']:+.3f}, from the rest "
            f"{o[k]['A_from_untrapped']:+.3f}" for k in RES) + f"  ({time.time() - t0:.0f} s)", flush=True)
    json.dump(out, open(RESULTS_DIR / "sirius_region_resonance_trapping_vs_eta.json", "w"), indent=1)


if __name__ == "__main__":
    main()
