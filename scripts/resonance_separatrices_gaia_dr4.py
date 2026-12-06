"""Trapping regions ("pockets") of the bar resonances in local velocity space, as Dillamore et al. (2025, Sect. 2.2) (user, 2026-12-06:
"in the vR, vphi plane, would it take long to make those little pockets like Dillamore et al. 2025?").

Recipe (theirs): a grid of orbits at the Sun's position in (v_R, v_phi), v_z ~ 0 (here 0.5 km/s: AGAMA returns all-zero angles for
exactly planar points in this flattened potential -- checked 2026-12-06), integrated forward for 4 Gyr in the BARRED potential;
for each resonance (l, m) the slow angle theta_s = l theta_R + m (theta_phi - phi_b) from AGAMA ActionFinder angles in the azimuthally
averaged potential; an orbit is TRAPPED if theta_s returns to its initial value twice without circulating through 2 pi. Constant
pattern speed here (Dillamore also show a decelerating bar).
Models: the frame-fixed fits (symmetrised, stationarity tau 0.1, geo20) in the standard solar frame (resonance_check_gaia_dr4.MODELS):
  Hunter+24  Omega_b 32.15, phi_b 23.07, S 1.142, bar_frac 1.043      Sormani+22  Omega_b 35.50, phi_b 22.78, S 1.403, bar_frac 1.061
The Sun is placed at angle phi_b behind the bar's major axis (bar frame: stars rotated by +phi_b, as the pipeline). AGAMA's
orbit(..., Omega=) takes inertial initial conditions and returns positions in the rotating (bar) frame; the velocities it returns are
checked below to be inertial velocities in rotating axes (a circular orbit keeps |v| = v_c), so ActionFinder on the returned points
gives theta_phi measured from the bar axis, i.e. theta_phi - phi_b.
Usage: python resonance_separatrices_gaia_dr4.py --test [--n 400]   (timing + checks)
       python resonance_separatrices_gaia_dr4.py --run [--dv 5] --plot (full grid, both models; figure)
Output: results/resonance_separatrices_gaia_dr4_<model>.npz, figures/gaia_dr4_local_velocity_space_with_resonance_trapping_regions.png
"""
import argparse
import time

import numpy as np
import agama

import steady_state_likelihood as ssl
import resonance_check_gaia_dr4 as rc
from common import RESULTS_DIR

BAR = {"hunter24": dict(phi_b=23.07, S=1.142, f=1.043), "sormani22": dict(phi_b=22.78, S=1.403, f=1.061)}
RESONANCES = {"CR": (0, 2), "4:1 OLR": (1, 4), "OLR": (1, 2), "1:1": (2, 2)}
T_GYR, NT = 4.0, 2001


def initial(R0, phi_b, vR, vphi):
    """Galactocentric (Sun at x = -R0; at the Sun v_R = -v_x, prograde v_phi = v_y), rotated by +phi_b into the bar frame."""
    n = len(vR)
    w = np.column_stack([np.full(n, -R0), np.zeros(n), np.zeros(n), -vR, vphi, np.full(n, 0.5)])   # v_z = 0.5 km/s: exactly planar points give zero AGAMA angles
    return ssl.rotate_z(w, np.radians(phi_b))


def trapped(af, traj, res):
    """traj (n, NT, 6) in the bar frame. Returns {name: bool (n,)} using the slow angles."""
    n = len(traj)
    a = af(traj.reshape(-1, 6), actions=True, angles=True, frequencies=False)[1]
    a = np.asarray(a).reshape(n, NT, 3)
    thR, thphi = a[..., 0], -a[..., 2]                       # prograde-positive azimuthal angle, from the bar axis
    ok = np.isfinite(a).all(axis=(1, 2))                     # unbound orbits give NaN angles: never count them as trapped
    out = {"_finite": ok}
    for name, (l, m) in res.items():
        ts = np.unwrap(l * thR + m * thphi, axis=1)
        d = ts - ts[:, :1]
        circ = (d.max(1) - d.min(1)) >= 2 * np.pi
        cross = (np.sign(d[:, 1:]) != np.sign(d[:, :-1])).sum(1)
        out[name] = ok & (~circ) & (cross >= 2)
    return out


def run_model(k, vR, vphi, chunk=1000):
    mo, b = rc.MODELS[k], BAR[k]
    pot = ssl.bar_aligned_potential(b["f"], b["S"], mo["galaxy"])
    af = agama.ActionFinder(rc.axi(mo))
    ic = initial(mo["R0"], b["phi_b"], vR, vphi)
    res = {name: np.zeros(len(vR), bool) for name in list(RESONANCES) + ["_finite"]}
    t_int = t_ang = 0.0
    for a in range(0, len(ic), chunk):
        t0 = time.time()
        orbs = agama.orbit(potential=pot, ic=ic[a:a + chunk], time=T_GYR / ssl.TIME_UNIT_GYR, trajsize=NT, Omega=-abs(mo["Omega"]),
                           accuracy=1e-6, **ssl.ORBIT_KW)
        tr = np.stack(orbs[:, 1])
        t1 = time.time()
        tp = trapped(af, tr, RESONANCES)
        t_int += t1 - t0
        t_ang += time.time() - t1
        for name in res:
            res[name][a:a + chunk] = tp[name]
    return res, t_int, t_ang, pot


def plot():
    """Trapped regions (contour at 0.5 of the trapped indicator) over the Gaia DR4 antisymmetric local velocity map (Dillamore Fig. 5)."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    from common import set_style, savefig
    set_style()
    fig, ax = plt.subplots(1, 2, figsize=(18, 7.4), layout="constrained")
    for a_, k in zip(ax, rc.MODELS):
        mo = rc.MODELS[k]
        z = np.load(RESULTS_DIR / f"resonance_separatrices_gaia_dr4_{k}.npz")
        f = np.load(rc.DIR / f"local_{k}.npz")
        c = list(f["cols"])
        H = f["halo"]
        bins = (np.arange(-420, 421, 10), np.arange(-150, 401, 10))
        h, _, _ = np.histogram2d(H[:, c.index("vR")], H[:, c.index("Lz")] / mo["R0"], bins=bins)
        A = np.clip(rc.antisym(h), 0, None)
        im = a_.imshow(np.ma.masked_equal(A, 0).T, origin="lower", extent=[bins[0][0], bins[0][-1], bins[1][0], bins[1][-1]], aspect="auto",
                       cmap="Greys", norm=LogNorm(1, max(A.max(), 2)))
        fig.colorbar(im, ax=a_, label="n(v_R) − n(−v_R), positive part (Gaia DR4)")
        VR, VP = np.meshgrid(z["vR"], z["vphi"], indexing="ij")
        for (name, (l, m_)), col in zip(RESONANCES.items(), [rc.RES[0][2], rc.RES[2][2], rc.RES[1][2], rc.RES[3][2]]):
            key = name.replace(":", "to").replace(" ", "_")
            a_.contour(VR, VP, z[key].astype(float), levels=[0.5], colors=[col], linewidths=1.6)
            a_.plot([], [], color=col, label=f"{name} trapped region ({z[key].mean() * 100:.1f}% of the grid)")
        a_.contour(VR, VP, z["finite"].astype(float), levels=[0.5], colors=["#999999"], linewidths=0.8, linestyles=":")
        a_.plot([], [], ":", color="#999999", label="beyond: unbound (no angles)")
        a_.set(xlabel="v_R [km/s]", ylabel="L_z / R0 [km/s] (= v_φ at the Sun)", xlim=(-420, 420), ylim=(-150, 400),
               title=f"{mo['label']}: Ω_b = {mo['Omega']:g} (constant), φ_b = {float(z['phi_b']):.1f}°, S = {float(z['S']):.2f}, bar_frac = {float(z['f']):.2f}")
        a_.legend(frameon=False, fontsize=8, loc="upper left")
    fig.suptitle("Gaia DR4 local velocity space (|R − R0| < 1 kpc, |φ − φ☉| < π/12, |z| < 2 kpc, (ϖ − bias)/σ > 10; standard solar frame) with the "
                 "resonance trapping regions of our fitted bars (Dillamore et al. 2025 method: 4 Gyr, slow-angle libration)", fontsize=10.5, x=0.01, ha="left")
    savefig(fig, "gaia_dr4_local_velocity_space_with_resonance_trapping_regions")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--test", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--n", type=int, default=400)
    ap.add_argument("--dv", type=float, default=5.0)
    a = ap.parse_args()
    agama.setUnits(mass=1, length=1, velocity=1)
    if a.test:
        k = "hunter24"
        mo, b = rc.MODELS[k], BAR[k]
        pot0 = rc.axi(mo)
        vc = float(np.sqrt(-pot0.force([mo["R0"], 0, 0])[0] * mo["R0"]))
        ic = initial(mo["R0"], b["phi_b"], np.array([0.0]), np.array([vc]))
        o = agama.orbit(potential=pot0, ic=ic, time=1 / ssl.TIME_UNIT_GYR, trajsize=11, Omega=-abs(mo["Omega"]), **ssl.ORBIT_KW)
        tr = np.stack(o[:, 1])[0]
        print(f"check: circular orbit in the axisymmetric potential, v_c = {vc:.1f}; returned |v| = {np.round(np.hypot(tr[:, 3], tr[:, 4])[:4], 1)} "
              f"(inertial if ~v_c); returned R = {np.round(np.hypot(tr[:, 0], tr[:, 1])[:4], 3)}")
        rng = np.random.default_rng(0)
        vR, vphi = rng.uniform(-400, 400, a.n), rng.uniform(-150, 400, a.n)
        res, ti, ta, _ = run_model(k, vR, vphi, chunk=a.n)
        print(f"{a.n} orbits x {T_GYR} Gyr, {NT} samples: integration {ti:.1f} s, angles + slow angles {ta:.1f} s -> "
              f"{(ti + ta) / a.n * 1e3:.1f} ms per orbit; trapped fractions: " + ", ".join(f"{n} {v.mean():.3f}" for n, v in res.items()))
        ngrid = int((800 / a.dv + 1) * (550 / a.dv + 1))
        print(f"full grid at {a.dv:g} km/s: {ngrid:,} orbits -> ~{ngrid * (ti + ta) / a.n / 60:.0f} min per model and pattern speed")
    if a.run:
        vr_g, vp_g = np.arange(-400, 400.01, a.dv), np.arange(-150, 400.01, a.dv)
        VR, VP = np.meshgrid(vr_g, vp_g, indexing="ij")
        for k in rc.MODELS:
            t0 = time.time()
            res, ti, ta, _ = run_model(k, VR.ravel(), VP.ravel())
            np.savez(RESULTS_DIR / f"resonance_separatrices_gaia_dr4_{k}.npz", vR=vr_g, vphi=vp_g, Omega=rc.MODELS[k]["Omega"], **BAR[k],
                     **{n.replace(":", "to").replace(" ", "_").lstrip("_"): v.reshape(VR.shape) for n, v in res.items()})
            print(f"\n{k}: {VR.size:,} orbits in {(time.time() - t0) / 60:.1f} min; finite angles {res['_finite'].mean():.3f}; trapped: "
                  + ", ".join(f"{n} {v.mean():.3f}" for n, v in res.items() if n != "_finite"), flush=True)
    if a.plot:
        plot()


if __name__ == "__main__":
    main()
