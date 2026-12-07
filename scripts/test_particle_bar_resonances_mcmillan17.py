"""Test particles in McMillan17 + a rotating Dehnen bar (Omega_b = 33 km/s/kpc): energy - angular momentum maps of density and mean
radial velocity, as for the Gaia XP DR4 stars in the user's figure (~/Downloads/ELz_FeH_GaiaXPDR4.png), with the bar resonance lines
(user, 2026-12-07).

  run   Tracers sampled in equilibrium in McMillan17 (agama data/McMillan17.ini): a disc (QuasiIsothermal, R_disk 2.6 kpc, H_disk 0.3 kpc,
        sigma_R(0) 90 km/s with R_sigma 10 kpc, i.e. ~40 km/s at the Sun) and a stellar halo (isotropic QuasiSpherical DF of a Spheroid density,
        gamma 2.3, beta 4.6, r_s 25 kpc, as Dillamore et al. 2024). Bar: Dehnen (2000) quadrupole, purely m = 2 (so the rotation curve and the
        resonance lines of McMillan17 are unchanged),
            Phi_b = A (R/r)^2 U(r) cos 2(phi - phi_b(t)),  U = -(R_b/r)^3 (r >= R_b), (r/R_b)^3 - 2 (r < R_b),  A = alpha v0^2/3 (R0/R_b)^3,
        alpha 0.01, R_b 5 kpc, v0 = v_c(8.2 kpc); built as a CylSpline from that function, rotated with agama's time-dependent `rotation`
        modifier (phi_b = phi_0 + Omega_b t) and switched on over T_grow with Dehnen's smooth polynomial via the `scale` modifier.
        Integration in the inertial frame for T_TOT; phi_0 chosen so that at the end the bar is 27 deg from the Sun-GC line with its near end
        at l > 0 (frame: rotation counterclockwise seen from +z, L_z > 0 prograde, Sun at (-8.2, 0, 0.0208) kpc, so l = 90 deg is -y).
        -> data/test_particles_mcmillan17_dehnen_bar_omega33.npz (initial and final phase space, population labels)
  plot  Stars within D_LOCAL of the Sun at the final time (and, as a control, the same selection of the initial conditions). E = v^2/2 + Phi_McMillan17
        (axisymmetric part, as for the data and the resonance lines); L_z = x v_y - y v_x; v_r = spherical radial velocity. Rows: density / peak
        and <v_r> (as the user's figure); columns: all tracers, halo, disc. Resonance lines (example_bar_resonance_lines_energy_angular_momentum
        _mcmillan17.frequencies): CR, outer 4:1, OLR, l/m = 1, 3/2, 2.
        -> figures/test_particles_mcmillan17_dehnen_bar_omega33_energy_vs_angular_momentum_density_and_mean_vr_with_resonances.png
  stack (added after the first plot: only 123,237 of the 1.6M tracers end within 5 kpc of the Sun and the <v_r> maps were noise, disc rms
        7.2 km/s with the bar vs 6.8 without): once the bar is grown the system is steady in the bar frame, so the final states are
        integrated for T_STACK more with the bar at full strength, N_SNAP snapshots are rotated so the bar is at 27 deg, and the stars within
        D_LOCAL of the Sun are stacked (E, L_z, v_r do not change under the rotation; only the selection does). Control: the same initial
        conditions integrated and stacked in McMillan17 alone.
        -> data/test_particles_mcmillan17_dehnen_bar_omega33_stacked_local.npz (bar and control)
  plot  uses the stacked local samples (bar and control) if present; energy range from the samples (McMillan17 energies are not the
        zero point of the user's Gaia figure).
  stack_near (user, 2026-12-07: "If we primarily focus on particles near the Sun, will the kinematic feature change?"): as stack but with
        N_SNAP_NEAR snapshots, keeping stars within D_NEAR_MAX of the Sun OR of the bar-symmetric point (+R0, 0, z_sun) (the m = 2 bar is
        invariant under a rotation by pi, so the two positions are equivalent and double the samples), storing each sample's distance to
        both. -> data/test_particles_mcmillan17_dehnen_bar_omega33_stacked_near_sun_with_distance.npz (bar and control)
Run: python scripts/test_particle_bar_resonances_mcmillan17.py run | stack | stack_near | plot
"""
import argparse
import os
import time

import agama
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

from common import DATA_DIR, INK, INK_2, set_style, savefig
from example_bar_resonance_lines_energy_angular_momentum_mcmillan17 import midplane_profiles, frequencies

agama.setUnits(length=1, velocity=1, mass=1)
POT_FILE = os.path.join(os.path.dirname(agama.__file__), "data", "McMillan17.ini")
OUT = DATA_DIR / "test_particles_mcmillan17_dehnen_bar_omega33.npz"
OM_B, R0, Z_SUN, R_BAR, ALPHA, BAR_DEG = 33.0, 8.2, 0.0208, 5.0, 0.01, 27.0
T_GROW, T_TOT = 2.0, 4.0                                  # time unit kpc / (km/s) = 0.9778 Gyr
N_DISC, N_HALO, CHUNK = 1_000_000, 600_000, 100_000
D_LOCAL = 5.0
T_STACK, N_SNAP, CHUNK_STACK = 2.0, 50, 50_000
STACKED = DATA_DIR / "test_particles_mcmillan17_dehnen_bar_omega33_stacked_local.npz"
N_SNAP_NEAR, D_NEAR_MAX = 100, 3.0
STACKED_NEAR = DATA_DIR / "test_particles_mcmillan17_dehnen_bar_omega33_stacked_near_sun_with_distance.npz"
RES_LINES = [("ILR", -0.5), ("inner 4:1", -0.25), ("CR", 0.0), ("outer 4:1", 0.25), ("OLR", 0.5), ("l/m = 1", 1.0), ("l/m = 3/2", 1.5),
             ("l/m = 2", 2.0)]


def bar_potential(mw):
    v0 = np.sqrt(-R0 * mw.force([R0, 0, 0])[0])
    A = ALPHA * v0 ** 2 / 3 * (R0 / R_BAR) ** 3

    def dehnen(xyz):
        x, y, z = xyz[:, 0], xyz[:, 1], xyz[:, 2]
        R2 = x * x + y * y
        r = np.sqrt(R2 + z * z) + 1e-12
        U = np.where(r >= R_BAR, -(R_BAR / r) ** 3, (r / R_BAR) ** 3 - 2)
        return A * (R2 / r ** 2) * U * (x * x - y * y) / np.maximum(R2, 1e-24)
    bar = agama.Potential(type="CylSpline", potential=dehnen, mmax=2, symmetry="triaxial", gridSizeR=40, gridSizez=30, Rmin=0.1, Rmax=60,
                          zmin=0.1, zmax=40)
    ts = np.linspace(0, T_TOT, 801)
    xi = np.clip(2 * ts / T_GROW - 1, -1, 1)
    grow = 3 / 16 * xi ** 5 - 5 / 8 * xi ** 3 + 15 / 16 * xi + 0.5
    phi0 = np.radians(BAR_DEG) - OM_B * T_TOT
    return agama.Potential(potential=bar, rotation=np.column_stack([ts, phi0 + OM_B * ts]), scale=np.column_stack([ts, grow, np.ones_like(ts)])), v0, A


def run():
    mw = agama.Potential(POT_FILE)
    barT, v0, A = bar_potential(mw)
    tot = agama.Potential(mw, barT)
    print(f"v0 {v0:.1f} km/s; bar amplitude A {A:.0f} (km/s)^2; Omega_b {OM_B}; R_b {R_BAR} kpc; grow {T_GROW * 0.9778:.2f} Gyr; total {T_TOT * 0.9778:.2f} Gyr")
    t0 = time.time()
    disc = agama.DistributionFunction(type="QuasiIsothermal", potential=mw, Sigma0=1.0, Rdisk=2.6, Hdisk=0.3, sigmar0=90.0, Rsigmar=10.0)
    halo = agama.DistributionFunction(type="QuasiSpherical", potential=mw,
                                      density=agama.Density(type="Spheroid", densityNorm=1.0, gamma=2.3, beta=4.6, alpha=1.0, scaleRadius=25.0))
    ic_d, _ = agama.GalaxyModel(mw, disc).sample(N_DISC)
    ic_h, _ = agama.GalaxyModel(mw, halo).sample(N_HALO)
    ic = np.vstack([ic_d, ic_h])
    pop = np.concatenate([np.zeros(N_DISC, np.int8), np.ones(N_HALO, np.int8)])        # 0 disc, 1 halo
    print(f"sampled {len(ic):,} tracers in {time.time() - t0:.0f} s; disc v_phi at R 7-9 kpc, |z| < 0.5: median "
          f"{np.median((ic_d[:, 0] * ic_d[:, 4] - ic_d[:, 1] * ic_d[:, 3])[(np.hypot(ic_d[:, 0], ic_d[:, 1]) > 7) & (np.hypot(ic_d[:, 0], ic_d[:, 1]) < 9) & (np.abs(ic_d[:, 2]) < 0.5)] / 8):.0f} km/s")
    fin = np.empty_like(ic)
    t0 = time.time()
    for i in range(0, len(ic), CHUNK):
        out = agama.orbit(potential=tot, ic=ic[i:i + CHUNK], time=T_TOT, timestart=0.0, trajsize=2)
        fin[i:i + CHUNK] = np.array([o[1][-1] for o in out])
        print(f"  integrated {min(i + CHUNK, len(ic)):,} / {len(ic):,} ({time.time() - t0:.0f} s)", flush=True)
    np.savez_compressed(OUT, ic=ic.astype(np.float32), fin=fin.astype(np.float32), pop=pop)
    print(f"wrote {OUT} ({OUT.stat().st_size / 1e6:.0f} MB)")


def stack(n_snap=None, d_max=None, out_file=None, mirror=False):
    mw = agama.Potential(POT_FILE)
    f = np.load(OUT)
    pop = f["pop"]
    v0 = np.sqrt(-R0 * mw.force([R0, 0, 0])[0])
    _, _, A = bar_potential(mw)
    phi0 = np.radians(BAR_DEG) - OM_B * T_TOT
    ts = np.linspace(T_TOT, T_TOT + T_STACK, 401)

    def dehnen(xyz):
        x, y, z = xyz[:, 0], xyz[:, 1], xyz[:, 2]
        R2 = x * x + y * y
        r = np.sqrt(R2 + z * z) + 1e-12
        U = np.where(r >= R_BAR, -(R_BAR / r) ** 3, (r / R_BAR) ** 3 - 2)
        return A * (R2 / r ** 2) * U * (x * x - y * y) / np.maximum(R2, 1e-24)
    bar = agama.Potential(type="CylSpline", potential=dehnen, mmax=2, symmetry="triaxial", gridSizeR=40, gridSizez=30, Rmin=0.1, Rmax=60,
                          zmin=0.1, zmax=40)
    barT = agama.Potential(potential=bar, rotation=np.column_stack([ts, phi0 + OM_B * ts]))
    n_snap = n_snap or N_SNAP
    d_max = d_max or D_LOCAL
    out_file = out_file or STACKED
    t_snap = T_TOT + np.linspace(0, T_STACK, n_snap + 1)[1:]
    out = {}
    for case, pot, start in [("bar", agama.Potential(mw, barT), f["fin"]), ("control", mw, f["ic"])]:
        rows = []
        t0 = time.time()
        for i in range(0, len(pop), CHUNK_STACK):
            o = agama.orbit(potential=pot, ic=start[i:i + CHUNK_STACK].astype(float), time=T_STACK, timestart=T_TOT, trajsize=n_snap + 1)
            traj = np.stack([oo[1][1:] for oo in o])                              # (n, N_SNAP, 6), snapshots after the start
            for k, tk in enumerate(t_snap):
                d_ang = np.radians(BAR_DEG) - (phi0 + OM_B * tk)                  # rotate so the bar is at BAR_DEG
                c, s = np.cos(d_ang), np.sin(d_ang)
                xv = traj[:, k]
                x = c * xv[:, 0] - s * xv[:, 1]
                y = s * xv[:, 0] + c * xv[:, 1]
                d = np.sqrt((x + R0) ** 2 + y ** 2 + (xv[:, 2] - Z_SUN) ** 2)
                if mirror:
                    d2 = np.sqrt((x - R0) ** 2 + y ** 2 + (xv[:, 2] - Z_SUN) ** 2)
                    m = np.minimum(d, d2) < d_max
                else:
                    m = d < d_max
                if m.any():
                    q = quantities(xv[m], mw)
                    extra = [d[m], d2[m]] if mirror else []
                    rows.append(np.column_stack([q["E"], q["L"], q["vr"], pop[i:i + CHUNK_STACK][m], np.full(m.sum(), k)] + extra).astype(np.float32))
            print(f"  {case}: {min(i + CHUNK_STACK, len(pop)):,} / {len(pop):,} orbits ({time.time() - t0:.0f} s)", flush=True)
        out[case] = np.vstack(rows).astype(np.float32)
        print(f"{case}: {len(out[case]):,} local samples from {n_snap} snapshots over {T_STACK * 0.9778:.2f} Gyr")
    np.savez_compressed(out_file, bar=out["bar"], control=out["control"])
    print(f"wrote {out_file} ({out_file.stat().st_size / 1e6:.0f} MB)")


def quantities(xv, mw):
    x, y, z, vx, vy, vz = xv.T.astype(float)
    r = np.sqrt(x * x + y * y + z * z)
    E = 0.5 * (vx ** 2 + vy ** 2 + vz ** 2) + mw.potential(xv[:, :3].astype(float))
    return dict(E=E, L=x * vy - y * vx, vr=(x * vx + y * vy + z * vz) / r, d=np.sqrt((x + R0) ** 2 + y ** 2 + (z - Z_SUN) ** 2))


def resonance_contours(mw, e_lo, e_hi):
    R, phi, vc2, Om, kappa = midplane_profiles(mw)
    Eg = np.linspace(e_lo, e_hi, 240)
    out = []
    for Lg in [np.linspace(-2950, -10, 120), np.linspace(10, 3350, 170)]:
        LL, EE = np.meshgrid(Lg, Eg, indexing="ij")
        OR, OP = np.full(LL.shape, np.nan), np.full(LL.shape, np.nan)
        for i, L in enumerate(Lg):
            for j, E in enumerate(Eg):
                OR[i, j], OP[i, j] = frequencies(E, L, R, phi)
        out.append((LL, EE, OR, OP))
    return out, R, vc2, phi


def binned_maps(E, L, vr, eL, eE, nmin):
    n = np.histogram2d(L, E, bins=[eL, eE])[0]
    s = np.histogram2d(L, E, bins=[eL, eE], weights=vr)[0]
    with np.errstate(invalid="ignore", divide="ignore"):
        mv = np.where(n >= nmin, s / n, np.nan)
    return n, mv


def plot():
    mw = agama.Potential(POT_FILE)
    st = np.load(STACKED)
    bar, ctl = st["bar"].astype(float), st["control"].astype(float)           # columns E, L_z, v_r, pop (0 disc, 1 halo), snapshot
    print(f"{STACKED.name}: bar {len(bar):,} local samples, control {len(ctl):,} (stars within {D_LOCAL:g} kpc of the Sun in {N_SNAP} snapshots)")
    e_lo = np.floor(np.percentile(bar[:, 0], 0.5) / 5e3) * 5e3
    e_hi = np.ceil(np.percentile(bar[:, 0], 99.5) / 5e3) * 5e3
    eLr = (-2900, 3300)
    print(f"  energy range (0.5-99.5% of the local samples): {e_lo:.0f} to {e_hi:.0f} (km/s)^2")
    grids, Rg, vc2, phig = resonance_contours(mw, e_lo, e_hi)
    Lc, Ec = Rg * np.sqrt(vc2), 0.5 * vc2 + phig
    cols = [("all tracers", bar, None, 25, 0.5e3), ("halo tracers", bar, 1, 50, 1e3), ("disc tracers", bar, 0, 25, 0.5e3),
            ("all tracers, no bar (control)", ctl, None, 25, 0.5e3)]
    NMIN = 10
    maps = []
    for lab, arr, pp, dl, de in cols:
        sel = np.ones(len(arr), bool) if pp is None else arr[:, 3] == pp
        eL, eE = np.arange(eLr[0], eLr[1] + dl, dl), np.arange(e_lo, e_hi + de, de)
        n, mv = binned_maps(arr[sel, 0], arr[sel, 1], arr[sel, 2], eL, eE, NMIN)
        f_ = np.isfinite(mv)
        w = n[f_]
        print(f"  {lab}: {int(sel.sum()):,} samples; <v_r> in bins with >= {NMIN}: {int(f_.sum())} bins, sample-weighted rms {np.sqrt(np.sum(w * mv[f_] ** 2) / w.sum()):.1f} km/s, "
              f"|<v_r>| > 10 km/s in {100 * np.mean(np.abs(mv[f_]) > 10):.1f}% of bins (> 5: {100 * np.mean(np.abs(mv[f_]) > 5):.1f}%)")
        maps.append((lab, int(sel.sum()), dl, de, eL, eE, n, mv))

    set_style()
    fig, axs = plt.subplots(2, 4, figsize=(21.5, 10.0), sharex=True, sharey=True)
    for c, (lab, N, dl, de, eL, eE, n, mv) in enumerate(maps):
        im0 = axs[0, c].pcolormesh(eL, eE / 1e3, np.ma.masked_equal(n.T / n.max(), 0), cmap="viridis", norm=LogNorm(1e-4, 1), rasterized=True)
        im1 = axs[1, c].pcolormesh(eL, eE / 1e3, mv.T, cmap="bwr", vmin=-20, vmax=20, rasterized=True)
        axs[0, c].set_title(f"{lab}\nN = {N:,}, {dl} kpc km/s × {de / 1e3:g} 10³ km²/s²", fontsize=10)
        for ax in axs[:, c]:
            for xv_ in (-500, 500):
                ax.axvline(xv_, color=INK, lw=0.8, ls="--")
            ax.axvline(0, color=INK, lw=0.8, ls=":")
            ok = (Lc < eLr[1]) & (Ec < e_hi)
            ax.plot(Lc[ok], Ec[ok] / 1e3, color=INK_2, lw=0.8)
            ax.plot(-Lc[ok], Ec[ok] / 1e3, color=INK_2, lw=0.8)
            for name, lm in RES_LINES:
                for g, (LL, EE, OR, OP) in enumerate(grids):
                    cs = ax.contour(LL, EE / 1e3, OP + lm * OR - OM_B, levels=[0], colors=[INK], linewidths=1.1)
                    if c == 0 and g == 1:
                        segs = [s_ for s_ in cs.allsegs[0] if len(s_) > 5]
                        if segs:
                            sg = max(segs, key=len)
                            k = np.argmax(sg[:, 0])
                            ax.annotate(name, sg[k], textcoords="offset points", xytext=(-2, 3), ha="right", fontsize=8, color=INK,
                                        bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.75))
            ax.set_xlim(*eLr)
            ax.set_ylim(e_lo / 1e3, e_hi / 1e3)
        axs[1, c].set_xlabel(r"$L_z$ [kpc km/s]")
    for r_ in range(2):
        axs[r_, 0].set_ylabel(r"$E$ [10$^3$ km$^2$/s$^2$]")
    fig.colorbar(im0, ax=axs[0, :], fraction=0.012, pad=0.01, label="density / peak")
    fig.colorbar(im1, ax=axs[1, :], fraction=0.012, pad=0.01, label=r"$\langle v_r \rangle$ [km/s]")
    fig.text(0.01, 0.005, f"Test particles in McMillan17 + Dehnen bar (α = {ALPHA}, R_b = {R_BAR:g} kpc, Ω_b = {OM_B:g} km/s/kpc, grown over {T_GROW * 0.9778:.1f} Gyr); "
             f"stars within {D_LOCAL:g} kpc of the Sun, stacked over {N_SNAP} snapshots in the next {T_STACK * 0.9778:.1f} Gyr with the bar at {BAR_DEG:g}° to the "
             f"Sun–GC line.\nRight: the same initial conditions without the bar. E with McMillan17; v_r spherical; ⟨v_r⟩ where a bin has ≥ {NMIN} samples. "
             "Black: resonance lines Ω_φ + (l/m) Ω_R = Ω_b (planar orbits); grey: circular orbits.", fontsize=8, color=INK_2)
    savefig(fig, "test_particles_mcmillan17_dehnen_bar_omega33_energy_vs_angular_momentum_density_and_mean_vr_with_resonances")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["run", "stack", "stack_near", "plot"])
    {"run": run, "stack": stack, "plot": plot,
     "stack_near": lambda: stack(n_snap=N_SNAP_NEAR, d_max=D_NEAR_MAX, out_file=STACKED_NEAR, mirror=True)}[ap.parse_args().stage]()


if __name__ == "__main__":
    main()
