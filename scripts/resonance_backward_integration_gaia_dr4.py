"""Model v_R asymmetry and density of the local velocity space from our fitted bars, by backward integration (Dehnen 2000) -- to
compare like with like with the Gaia DR4 asymmetry (user, 2026-12-06: "why is the corotation pocket big in the test particles but
not seen in the contrast map? What if we make a v_R asymmetry plot too, to match the background v_R asymmetry? The contrast map is
again too chaotic to read").

Method (Dehnen 2000; Monari et al. 2019; Khalil et al. 2024): a regular grid of present-day velocities (v_R, v_phi) at the Sun
(standard solar frame, R0 8.178; Sun at phi_b behind the bar's major axis; z = 0, v_z = 0.5 km/s) is integrated BACKWARD in time,
in the rotating frame (constant Omega_b), through the bar's history:
    Phi(t) = Phi_axi + A(t) * bar_frac [Phi_bary_full(x/S) - Phi_bary_axi(x/S)]   (the fitted family; bar term re-expanded alone)
with A(t) = 1 for the last T_STEADY = 5 Gyr (~26 bar periods) and growing from 0 to 1 over T_GROW = 2 Gyr before that (Dehnen 2000
eq. 4), via AGAMA's time-dependent `scale` modifier. At the end point (bar absent) the axisymmetric DF is evaluated on the actions
in Phi_axi; by Liouville f there = the present-day phase-space density at that velocity (noise-free model of n(v_R, v_phi)).
DF (prograde J_phi > 0; our disc has L_z < 0, so J_phi is flipped): a cold disc, QuasiIsothermal (R_disk 2.6 kpc, H 0.3 kpc,
sigma_R = 35 km/s at R0 with R_sigma = 2 R_disk), plus the halo of Dillamore et al. (2025): DoublePowerLaw, J0 500, slopes 1 / 4,
coefJr 0.2, coefJz 2.5, with the same total mass as the disc (their choice). Constant pattern speed only (no deceleration).
f is averaged over 4 x 4 sub-pixel velocities per pixel (coarse-graining; many orbits are chaotic over 7 Gyr).
Compared on the same footing as the data: the FRACTIONAL asymmetry [n(v_R) - n(-v_R)] / [n(v_R) + n(-v_R)], and a density contrast.
Usage: python resonance_backward_integration_gaia_dr4.py [--dv 5] [--test]
Output: results/resonance_backward_integration_gaia_dr4_<model>.npz, figures/gaia_dr4_local_velocity_asymmetry_data_vs_backward_integration_model.png
"""
import argparse
import time

import numpy as np
import agama
from scipy.ndimage import gaussian_filter

import steady_state_likelihood as ssl
import resonance_check_gaia_dr4 as rc
from resonance_separatrices_gaia_dr4 import BAR, RESONANCES, initial
from common import RESULTS_DIR, set_style, savefig

T_STEADY, T_GROW = 5.0, 2.0          # Gyr
R_DISK, H_DISK, SIG_R0_LOCAL = 2.6, 0.3, 35.0


def potentials(k):
    mo, b = rc.MODELS[k], BAR[k]
    F = ssl.family_files(mo["galaxy"])
    fixed = agama.Potential(str(ssl.galaxy_info(mo["galaxy"])["pot_dir"] / "fixed.ini"))
    axi = agama.Potential(fixed, agama.Potential(file=str(F["baryon_axi"])))
    diff = agama.Potential(agama.Potential(file=str(F["baryon_full"]), scale=[b["f"] * b["S"], b["S"]]),
                           agama.Potential(file=str(F["baryon_axi"]), scale=[-b["f"] * b["S"], b["S"]]))
    bar = agama.Potential(type="CylSpline", potential=diff, mmax=8, symmetry="triaxial", **ssl.NBODY_GRID)
    tu = ssl.TIME_UNIT_GYR
    t = np.linspace(-(T_STEADY + T_GROW), 0.0, 701)                     # Gyr
    xi = np.clip(2 * (t + T_STEADY + T_GROW) / T_GROW - 1, -1, 1)
    A = np.where(t >= -T_STEADY, 1.0, 3 / 16 * xi ** 5 - 5 / 8 * xi ** 3 + 15 / 16 * xi + 0.5)
    bar_t = agama.Potential(potential=bar, scale=np.column_stack([t / tu, A, np.ones_like(t)]))
    return axi, agama.Potential(axi, bar_t), A


def dfs(axi):
    sig0 = SIG_R0_LOCAL * np.exp(rc.MODELS["hunter24"]["R0"] / (2 * R_DISK))
    disc = agama.DistributionFunction(type="QuasiIsothermal", potential=axi, Sigma0=1.0, Rdisk=R_DISK, Hdisk=H_DISK, sigmar0=sig0,
                                      Rsigmar=2 * R_DISK)
    halo = agama.DistributionFunction(type="DoublePowerLaw", norm=1.0, J0=500.0, slopeIn=1.0, slopeOut=4.0,
                                      coefJrIn=0.2, coefJzIn=2.5, coefJrOut=0.2, coefJzOut=2.5)
    halo = agama.DistributionFunction(type="DoublePowerLaw", norm=disc.totalMass() / halo.totalMass(), J0=500.0, slopeIn=1.0,
                                      slopeOut=4.0, coefJrIn=0.2, coefJzIn=2.5, coefJrOut=0.2, coefJzOut=2.5)
    return disc, halo


def model(k, vr_g, vp_g, chunk=4000, nsub=4):
    """Coarse-grained: f averaged over nsub x nsub sub-pixel velocities per pixel (many orbits are chaotic over 7 Gyr -- in a
    backward-forward test 32% (Hunter+24) and 69% (Sormani+22) of orbits do not return within 1 km/s -- so a single backward orbit
    per pixel gives a noisy, effectively random f; averaging is the coarse-graining a forward simulation does implicitly)."""
    mo, b = rc.MODELS[k], BAR[k]
    axi, pot, A = potentials(k)
    disc, halo = dfs(axi)
    af = agama.ActionFinder(axi)
    VR, VP = np.meshgrid(vr_g, vp_g, indexing="ij")
    dv = vr_g[1] - vr_g[0]
    off = (np.arange(nsub) + 0.5) / nsub - 0.5
    oR, oP = np.meshgrid(off * dv, off * dv, indexing="ij")
    vR_all = (VR.ravel()[:, None] + oR.ravel()[None, :]).ravel()
    vP_all = (VP.ravel()[:, None] + oP.ravel()[None, :]).ravel()
    ic = initial(mo["R0"], b["phi_b"], vR_all, vP_all)
    out = np.zeros((len(ic), 2))
    T = (T_STEADY + T_GROW) / ssl.TIME_UNIT_GYR
    for a in range(0, len(ic), chunk):
        o = agama.orbit(potential=pot, ic=ic[a:a + chunk], time=-T, timestart=0.0, trajsize=2, Omega=-abs(mo["Omega"]),
                        accuracy=1e-6, **ssl.ORBIT_KW)
        end = np.stack([x[-1] for x in o[:, 1]])
        J = af(end, actions=True)
        J[:, 2] *= -1                                                     # prograde J_phi > 0 for the DFs
        out[a:a + chunk, 0], out[a:a + chunk, 1] = disc(J), halo(J)
    m = nsub * nsub
    return VR, VP, out[:, 0].reshape(-1, m).mean(1).reshape(VR.shape), out[:, 1].reshape(-1, m).mean(1).reshape(VR.shape)


def frac_asym(n, min_n=0.0):
    s = n + n[::-1, :]
    return np.where(s > min_n, (n - n[::-1, :]) / np.where(s > 0, s, 1), np.nan)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dv", type=float, default=5.0)
    ap.add_argument("--test", action="store_true")
    a = ap.parse_args()
    agama.setUnits(mass=1, length=1, velocity=1)
    if a.test:
        vr_g, vp_g = np.arange(-100, 100.01, 20.0), np.arange(150, 260.01, 20.0)
        t0 = time.time()
        VR, VP, fd, fh = model("hunter24", vr_g, vp_g)
        n = VR.size
        print(f"test: {n} orbits in {time.time() - t0:.1f} s -> full {int((840 / a.dv + 1) * (550 / a.dv + 1)):,}-point grid ~"
              f"{(time.time() - t0) / n * (840 / a.dv + 1) * (550 / a.dv + 1) / 60:.1f} min per model")
        print("disc DF at (v_R, v_phi) = (0, 230) vs (0, 170):", float(fd[np.argmin(abs(vr_g))][np.argmin(abs(vp_g - 230))]),
              float(fd[np.argmin(abs(vr_g))][np.argmin(abs(vp_g - 170))]))
        print("fractional asymmetry (disc), rows v_R -100..100, cols v_phi 150..250:\n", np.round(frac_asym(fd)[:, ::1], 2))
        return
    vr_g, vp_g = np.arange(-420, 420.01, a.dv), np.arange(-150, 400.01, a.dv)
    for k in rc.MODELS:
        t0 = time.time()
        VR, VP, fd, fh = model(k, vr_g, vp_g)
        np.savez(RESULTS_DIR / f"resonance_backward_integration_gaia_dr4_{k}.npz", vR=vr_g, vphi=vp_g, f_disc=fd, f_halo=fh,
                 T_steady=T_STEADY, T_grow=T_GROW, **BAR[k], Omega=rc.MODELS[k]["Omega"])
        print(f"{k}: {VR.size:,} pixels x 16 sub-pixel orbits backward {T_STEADY + T_GROW:g} Gyr in {(time.time() - t0) / 60:.1f} min", flush=True)
    plot()


def plot():
    import matplotlib.pyplot as plt
    set_style()
    fig, ax = plt.subplots(2, 4, figsize=(30, 14), layout="constrained")
    for row, k in enumerate(rc.MODELS):
        mo = rc.MODELS[k]
        m = np.load(RESULTS_DIR / f"resonance_backward_integration_gaia_dr4_{k}.npz")
        z = np.load(RESULTS_DIR / f"resonance_separatrices_gaia_dr4_{k}.npz")
        f = np.load(rc.DIR / f"local_{k}.npz")
        c = list(f["cols"])
        H, D = f["halo"], f["disc"]
        dv = float(m["vR"][1] - m["vR"][0])
        edges = (np.append(m["vR"] - dv / 2, m["vR"][-1] + dv / 2), np.append(m["vphi"] - dv / 2, m["vphi"][-1] + dv / 2))
        h1, _, _ = np.histogram2d(H[:, c.index("vR")], H[:, c.index("Lz")] / mo["R0"], bins=edges)
        dsun = np.sqrt((D[:, 0] + mo["R0"]) ** 2 + D[:, 1] ** 2 + (D[:, 2] - rc.Z_SUN) ** 2)
        L = D[dsun < 0.3]
        h2, _, _ = np.histogram2d(L[:, c.index("vR")], L[:, c.index("Lz")] / mo["R0"], bins=edges)
        nm = m["f_disc"] + m["f_halo"]
        ext = [edges[0][0], edges[0][-1], edges[1][0], edges[1][-1]]
        lognm = np.log10(np.where(nm > 0, nm, np.nan))
        con = lognm - np.log10(gaussian_filter(np.where(nm > 0, nm, 0), 6.0 / dv) + 1e-300)
        panels = [(frac_asym(h1, 20), "RdBu_r", (-0.4, 0.4), "fractional asymmetry", f"DATA: Dillamore et al. volume ({len(H):,} stars)"),
                  (frac_asym(h2, 20), "RdBu_r", (-0.4, 0.4), "fractional asymmetry", f"DATA: within 300 pc ({len(L):,} stars)"),
                  (frac_asym(nm, 0), "RdBu_r", (-0.4, 0.4), "fractional asymmetry", "MODEL: backward integration at the Sun"),
                  (con, "RdBu_r", (-0.1, 0.1), "log10 f − log10 (f ∗ Gaussian 6 km/s)", "MODEL: density contrast")]
        for col, (img, cmap, (lo, hi), lab, title) in enumerate(panels):
            a_ = ax[row, col]
            im = a_.imshow(np.ma.masked_invalid(img).T, origin="lower", extent=ext, aspect="auto", cmap=cmap, vmin=lo, vmax=hi)
            fig.colorbar(im, ax=a_, shrink=0.85, label=lab + (" [n(v_R) − n(−v_R)] / [n(v_R) + n(−v_R)] (red: excess at this v_R)" if "asym" in lab else ""))
            VR, VP = np.meshgrid(z["vR"], z["vphi"], indexing="ij")
            for name in RESONANCES:
                key = name.replace(":", "to").replace(" ", "_")
                a_.contour(VR, VP, z[key].astype(float), levels=[0.5], colors=[{"CR": rc.RES[0][2], "4:1 OLR": rc.RES[2][2], "OLR": rc.RES[1][2], "1:1": rc.RES[3][2]}[name]],
                           linewidths=1.3)
            a_.set(xlabel="v_R [km/s]", ylabel="L_z / R0 [km/s] (= v_φ at the Sun)", xlim=(-350, 350), ylim=(-100, 380))
            a_.set_title(f"{mo['label']}: Ω_b = {mo['Omega']:g} (constant)\n{title}", fontsize=9.5)
    fig.suptitle("Local velocity space: v_R asymmetry of Gaia DR4 vs a backward-integration model of our fitted bars (Dehnen 2000; bar grown over 2 Gyr, "
                 "then 5 Gyr steady; cold disc + Dillamore et al. halo DF); contours: trapping regions (CR orange, 4:1 OLR light blue, OLR dark blue, 1:1 green)",
                 fontsize=11, x=0.01, ha="left")
    savefig(fig, "gaia_dr4_local_velocity_asymmetry_data_vs_backward_integration_model")


if __name__ == "__main__":
    main()
