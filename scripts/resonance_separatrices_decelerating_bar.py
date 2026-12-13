"""Resonance trapping regions (separatrices) for a DECELERATING bar, as drawn in Dillamore et al. (2025) Fig. 4 ("To match the simulation
these are calculated with a decelerating bar (eta = 0.003) so enclose smaller volumes than in the steadily rotating case").

Asked by the user (2026-12-13): "To show your point, try to reproduce their result exactly and then you can tell the difference".
Recipe (Dillamore Sect. "Calculation of separatrices"): a 5 km/s grid of present-day (v_R, v_phi) at the Sun (v_z 0.5 km/s), integrated
FORWARD 4 Gyr from the fiducial time t_f in the bar's time-dependent potential -- for the decelerating history the bar keeps slowing
(eta constant) and lengthening (scale Omega_0 / Omega_b(t)) -- in the inertial frame. For each resonance (l, m) the slow angle
theta_s = l theta_R + m (theta_phi - alpha(t)), with AGAMA angles in the axisymmetrised potential and alpha(t) the bar's inertial angle;
trapped if theta_s returns to its initial value twice without circulating through 2 pi (as resonance_separatrices_gaia_dr4.trapped).
Frame: solar_neighbourhood_resonances_test_particles (counter-clockwise rotation, bar along +x at t_f, Sun at azimuth -phi_b).
Validation: --history constant must reproduce the steady pockets of resonance_separatrices_adopted_model.py (independent code, clockwise
rotating frame).
Run: python resonance_separatrices_decelerating_bar.py --model dillamore2025|hunter24_vcfit --history slowing|constant [--test]
Out: results/resonance_separatrices_<model>_<history>.npz
"""
import argparse
import time

import agama
import numpy as np

import steady_state_likelihood as ssl
import solar_neighbourhood_resonances_test_particles as tp
from common import RESULTS_DIR

RES = {"CR": (0, 2), "OLR": (1, 2), "1:1": (2, 2), "3:2": (3, 2)}
T_GYR, NT, DV = 4.0, 2001, 5.0


def potential_extended(k, history, t_extra):
    """As tp.potentials, but the bar's history tables run to t_f + t_extra (the module's stop just after t_f)."""
    mo, b = tp.FITS[k], tp.fit(k)
    F = ssl.family_files(mo["galaxy"])
    axi = tp.axi_potential(k)
    q = b["vc"] ** 2
    diff = agama.Potential(agama.Potential(file=str(F["baryon_full"]), scale=[q * b["f"] * b["S"], b["S"]]),
                           agama.Potential(file=str(F["baryon_axi"]), scale=[-q * b["f"] * b["S"], b["S"]]))
    bar = agama.Potential(type="CylSpline", potential=diff, mmax=8, symmetry="triaxial", **ssl.NBODY_GRID)
    Om0 = b["Omega"]
    tf = tp.t_fiducial(Om0, history)
    t_end = tf + t_extra + 0.05
    tt = np.linspace(0, t_end, 400001)
    Om = tp.omega_t(tt, Om0, history)
    alpha = np.concatenate([[0], np.cumsum(0.5 * (Om[1:] + Om[:-1]) * np.diff(tt))])
    alpha -= np.interp(tf, tt, alpha)
    ts = np.linspace(0, t_end, 12001)
    xi = np.clip(2 * ts / tp.T1 - 1, -1, 1)
    beta = 3 / 16 * xi ** 5 - 5 / 8 * xi ** 3 + 15 / 16 * xi + 0.5
    L = Om0 / tp.omega_t(ts, Om0, history) if history == "slowing" else np.ones_like(ts)
    bar_t = agama.Potential(potential=bar, rotation=np.column_stack([ts, np.interp(ts, tt, alpha)]),
                            scale=np.column_stack([ts, beta * L, L]))
    return axi, agama.Potential(axi, bar_t), tf, (lambda t: np.interp(t, tt, alpha)), b


def trapped_slow(theta_s):
    ts = np.unwrap(theta_s, axis=1)
    d = ts - ts[:, :1]
    circ = (d.max(1) - d.min(1)) >= 2 * np.pi
    cross = (np.sign(d[:, 1:]) != np.sign(d[:, :-1])).sum(1)
    return (~circ) & (cross >= 2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", required=True)
    ap.add_argument("--history", choices=["slowing", "constant"], required=True)
    ap.add_argument("--test", action="store_true")
    a = ap.parse_args()
    agama.setUnits(mass=1, length=1, velocity=1)
    T = T_GYR / ssl.TIME_UNIT_GYR
    axi, pot, tf, alpha_fn, b = potential_extended(a.model, a.history, T)
    af = agama.ActionFinder(axi)
    vr_g, vp_g = np.arange(-400, 400.01, DV), np.arange(-150, 400.01, DV)
    VR, VP = np.meshgrid(vr_g, vp_g, indexing="ij")
    vR, vphi = VR.ravel(), VP.ravel()
    if a.test:
        sel = np.random.default_rng(0).choice(len(vR), 400, replace=False)
        vR, vphi = vR[sel], vphi[sel]
    psi = -np.radians(b["phi_b"])                                         # Sun trails the bar (along +x at t_f) by phi_b
    R0 = tp.R0
    ic = np.column_stack([np.full(len(vR), R0 * np.cos(psi)), np.full(len(vR), R0 * np.sin(psi)), np.zeros(len(vR)),
                          vR * np.cos(psi) - vphi * np.sin(psi), vR * np.sin(psi) + vphi * np.cos(psi), np.full(len(vR), 0.5)])
    t_samp = tf + np.linspace(0, T, NT)
    al = alpha_fn(t_samp)
    out = {n: np.zeros(len(vR), bool) for n in list(RES) + ["finite"]}
    t0 = time.time()
    for i0 in range(0, len(ic), 1000):
        o = agama.orbit(potential=pot, ic=ic[i0:i0 + 1000], timestart=tf, time=T, trajsize=NT, accuracy=1e-6, **ssl.ORBIT_KW)
        tr = np.stack(o[:, 1])
        n = len(tr)
        ang = np.asarray(af(tr.reshape(-1, 6), actions=True, angles=True, frequencies=False)[1]).reshape(n, NT, 3)
        thR, thphi = ang[..., 0], ang[..., 2]                            # counter-clockwise: theta_phi grows for prograde orbits
        ok = np.isfinite(ang).all(axis=(1, 2))
        out["finite"][i0:i0 + n] = ok
        for name, (l, m) in RES.items():
            out[name][i0:i0 + n] = ok & trapped_slow(l * thR + m * (thphi - al[None, :]))
        print(f"{i0 + n}/{len(ic)} orbits, {time.time() - t0:.0f} s", flush=True)
    msg = (f"{a.model} {a.history}: {len(ic):,} orbits in {(time.time() - t0) / 60:.1f} min; Omega_b(t_f) {b['Omega']}, phi_b {b['phi_b']}, "
           f"t_f {tf:.3f}, Omega at t_f + 4 Gyr {tp.omega_t(np.array([tf + T]), b['Omega'], a.history)[0]:.2f}; finite {out['finite'].mean():.3f}; "
           "trapped: " + ", ".join(f"{k} {v.mean():.3f}" for k, v in out.items() if k != "finite"))
    print(msg)
    if not a.test:
        f = RESULTS_DIR / f"resonance_separatrices_{a.model}_{a.history}.npz"
        np.savez(f, vR=vr_g, vphi=vp_g, R0=R0, history=a.history, t_f=tf, **{k: v for k, v in b.items()},
                 **{n.replace(":", "to"): v.reshape(VR.shape) for n, v in out.items()})
        print(f"-> {f}")


if __name__ == "__main__":
    main()
