"""Resonance trapping regions ("separatrices", Dillamore et al. 2025 Sect. 2.2) in local velocity space for the ADOPTED model
(v_c-rescaled Hunter+24 bar, Decision (user) 2026-12-09), for the Dillamore-style paper figure (user, 2026-12-12: "Make plots in
similar style as Dillamore et al. 2025's Fig4 and 6").

Recipe: exactly resonance_separatrices_gaia_dr4.py (initial, trapped): a 5 km/s grid of present-day (v_R, v_phi) at the Sun (x = -R0 of the
standard frame, v_z 0.5 km/s), rotated by +phi_b into the bar frame, integrated 4 Gyr at CONSTANT Omega_b in the barred potential; for each
resonance (l, m) the slow angle theta_s = l theta_R + m (theta_phi - phi_b) from AGAMA angles in the azimuthally averaged potential;
trapped if theta_s librates (returns twice without circulating). Dillamore's figure uses a decelerating bar (eta 0.003): its pockets
are smaller; these are the steady-bar pockets at today's pattern speed.
Potential: solar_neighbourhood_resonances_test_particles.potentials("hunter24_vcfit") -- axisymmetrised part + CylSpline bar at the
chain median (S_L 1.173, S_A 1.066, S_Vc 1.026, phi_b 24.05), Omega_b 32.914.
Resonances: CR (0, 2), OLR (1, 2), 1:1 (2, 2), 3:2 (3, 2) -- Dillamore's four.
Run: python resonance_separatrices_adopted_model.py [--omega --phib --S --f --vc --tag]   (~2 min)
Out: results/resonance_separatrices_adopted_model_constant_omega32.914.npz
"""
import argparse
import time

import agama
import numpy as np

import steady_state_likelihood as ssl
import solar_neighbourhood_resonances_test_particles as tp
from resonance_separatrices_gaia_dr4 import NT, T_GYR, initial, trapped
from common import RESULTS_DIR

KEY = "hunter24_vcfit"
RES = {"CR": (0, 2), "OLR": (1, 2), "1:1": (2, 2), "3:2": (3, 2)}
DV = 5.0


def main():
    ap = argparse.ArgumentParser()
    # overrides (user, 2026-12-13: why our CR pocket differs from Dillamore et al. 2025 Fig. 4): their configuration is the PUBLISHED
    # Hunter+24 bar (S = bar_frac = vc = 1) at Omega_b 32.5 with the Sun 30 deg from the bar
    ap.add_argument("--omega", type=float)
    ap.add_argument("--phib", type=float)
    ap.add_argument("--S", type=float)
    ap.add_argument("--f", type=float)
    ap.add_argument("--vc", type=float)
    ap.add_argument("--tag", default="")
    a = ap.parse_args()
    fit0 = tp.fit
    ov = {k: v for k, v in (("Omega", a.omega), ("phi_b", a.phib), ("S", a.S), ("f", a.f), ("vc", a.vc)) if v is not None}
    if ov:
        tp.fit = lambda k: {**fit0(k), **ov}
    agama.setUnits(mass=1, length=1, velocity=1)
    axi, bar, _, _, b = tp.potentials(KEY, "constant")
    pot = agama.Potential(axi, bar)                                          # static bar in the bar frame; integrated with Omega = -|Omega_b|
    af = agama.ActionFinder(axi)
    vr_g, vp_g = np.arange(-400, 400.01, DV), np.arange(-150, 400.01, DV)
    VR, VP = np.meshgrid(vr_g, vp_g, indexing="ij")
    ic = initial(tp.R0, b["phi_b"], VR.ravel(), VP.ravel())
    out = {n: np.zeros(VR.size, bool) for n in list(RES) + ["_finite"]}
    t0 = time.time()
    for i0 in range(0, len(ic), 1000):
        orbs = agama.orbit(potential=pot, ic=ic[i0:i0 + 1000], time=T_GYR / ssl.TIME_UNIT_GYR, trajsize=NT, Omega=-abs(b["Omega"]),
                           accuracy=1e-6, **ssl.ORBIT_KW)
        r = trapped(af, np.stack(orbs[:, 1]), RES)
        for n in out:
            out[n][i0:i0 + 1000] = r[n]
        print(f"{i0 + 1000}/{len(ic)} orbits, {time.time() - t0:.0f} s", flush=True)
    f = RESULTS_DIR / f"resonance_separatrices_adopted_model_constant_omega{b['Omega']:.3f}{a.tag}.npz"
    np.savez(f, vR=vr_g, vphi=vp_g, R0=tp.R0, **{k: v for k, v in b.items()},
             **{n.replace(":", "to").lstrip("_"): v.reshape(VR.shape) for n, v in out.items()})
    print(f"{VR.size:,} orbits in {(time.time() - t0) / 60:.1f} min; Omega {b['Omega']:.3f}, phi_b {b['phi_b']:.2f}, S {b['S']:.3f}, "
          f"f {b['f']:.3f}, vc {b['vc']:.4f}; finite {out['_finite'].mean():.3f}; trapped: "
          + ", ".join(f"{n} {v.mean():.3f}" for n, v in out.items() if n != "_finite") + f" -> {f}")


if __name__ == "__main__":
    main()
