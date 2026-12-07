"""Gaia DR4 stars in the solar neighbourhood in the energy - angular momentum plane, with bar resonance lines: do the lines fall where the
clumps and the radial-velocity asymmetry are? (user, 2026-12-07)

Data: the Gaia DR4 RV sample ((parallax - tentative_parallax_bias)/error > 5; ~/mira_dr4_runs/gaia_dr4_rv_plx5, 70,368,884 stars), the "disc"
local subset written by resonance_check_gaia_dr4.py --extract: all_source_astrometry, RUWE < 1.4, heliocentric distance 1/parallax_corrected
< 1.5 kpc, |z| < 1 kpc (28,628,000 stars); standard solar frame R0 8.178 kpc, v_sun (11.1, 247.4, 7.25) km/s, z_sun 20.8 pc (project axes;
L_z = R v_phi > 0 prograde). [M/H] = the sample's `mh`.
E = v^2/2 + Phi_McMillan17(x) (agama data/McMillan17.ini), so that the resonance lines (McMillan17, Omega_b = 33 km/s/kpc, planar orbits,
Omega_phi + (l/m) Omega_R = Omega_b; test_particle_bar_resonances_mcmillan17.resonance_contours) are in the same potential. v_r spherical.
Rows: density / peak (log) and <v_r> (bins with >= 10 stars); columns: all, [M/H] < -1, [M/H] > -0.5.
Comparison printed: in L_z slices (+-50 kpc km/s around 500 ... 2500), along E: (i) the clumps = local maxima of the density contrast
(log density minus its Gaussian-smoothed version, sigma 2 x 10^3 km^2/s^2), (ii) the zero crossings of <v_r> where it changes sign with
|<v_r>| > 3 km/s on both sides, and (iii) the energies of the resonance lines at that L_z.
Figure: figures/gaia_dr4_solar_neighbourhood_energy_vs_angular_momentum_density_and_mean_vr_mcmillan17_resonances_omega33.png
Run: python scripts/plot_gaia_dr4_solar_neighbourhood_energy_angular_momentum_resonances.py
"""
import os

import agama
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from scipy.ndimage import gaussian_filter1d

from common import INK, INK_2, set_style, savefig
from test_particle_bar_resonances_mcmillan17 import POT_FILE, OM_B, RES_LINES, resonance_contours

agama.setUnits(length=1, velocity=1, mass=1)
LOCAL = os.path.expanduser("~/mira_dr4_runs/gaia_dr4_rv_plx5/local_hunter24.npz")
NMIN = 10
SLICES = [500, 1000, 1500, 2000, 2500]


def main():
    f = np.load(LOCAL, allow_pickle=True)
    cols = list(f["cols"])
    a = f["disc"]
    print(f"{LOCAL}: 'disc' subset {len(a):,} stars (d < 1.5 kpc, |z| < 1 kpc)")
    xyz = a[:, :3].astype(float)
    v = a[:, 3:6].astype(float)
    mw = agama.Potential(POT_FILE)
    pot = np.concatenate([mw.potential(xyz[i:i + 2_000_000]) for i in range(0, len(xyz), 2_000_000)])
    E = 0.5 * np.sum(v ** 2, axis=1) + pot
    L = a[:, cols.index("Lz")].astype(float)
    r = np.linalg.norm(xyz, axis=1)
    vr = np.sum(xyz * v, axis=1) / r
    mh = a[:, cols.index("mh")].astype(float)
    del a, xyz, v, pot
    print(f"  E 0.05/50/99.95%: {np.percentile(E, [0.05, 50, 99.95]).round(0)}; L_z 0.05/50/99.95%: {np.percentile(L, [0.05, 50, 99.95]).round(0)}; "
          f"[M/H] finite {np.isfinite(mh).mean():.3f}")
    e_lo = np.floor(np.percentile(E, 0.05) / 5e3) * 5e3
    e_hi = min(np.ceil(np.percentile(E, 99.95) / 5e3) * 5e3, -0.9e5)
    eLr = (-2900, 3300)
    grids, Rg, vc2, phig = resonance_contours(mw, e_lo, e_hi)
    Lc_, Ec_ = Rg * np.sqrt(vc2), 0.5 * vc2 + phig

    # resonance energies at given L_z (prograde branch)
    def line_E(lm, Lq):
        LL, EE, OR, OP = grids[1]
        F = OP + lm * OR - OM_B
        cs = plt.figure().add_subplot().contour(LL, EE, F, levels=[0])
        segs = [s for s in cs.allsegs[0] if len(s) > 5]
        plt.close("all")
        if not segs:
            return np.nan
        sg = max(segs, key=len)
        sg = sg[np.argsort(sg[:, 0])]
        return np.interp(Lq, sg[:, 0], sg[:, 1], left=np.nan, right=np.nan)

    print(f"\ncomparison along E in L_z slices (all stars; E in 10^3 km^2/s^2; resonances for McMillan17, Omega_b = {OM_B:g}):")
    for Lq in SLICES:
        m = np.abs(L - Lq) < 50
        eE = np.arange(e_lo, e_hi + 1e3, 1e3)
        n = np.histogram(E[m], bins=eE)[0].astype(float)
        s = np.histogram(E[m], bins=eE, weights=vr[m])[0]
        ec = 0.5 * (eE[1:] + eE[:-1])
        with np.errstate(invalid="ignore", divide="ignore"):
            mv = np.where(n >= 200, s / n, np.nan)
            ln = np.log(np.where(n > 0, n, np.nan))
        ok = np.isfinite(ln)
        contrast = np.full_like(ln, np.nan)
        contrast[ok] = ln[ok] - gaussian_filter1d(np.interp(ec, ec[ok], ln[ok]), 2.0)[ok]
        peaks = [ec[i] for i in range(1, len(ec) - 1) if ok[i - 1:i + 2].all() and contrast[i] > 0.05
                 and contrast[i] >= contrast[i - 1] and contrast[i] >= contrast[i + 1] and n[i] >= 200]
        cross = [0.5 * (ec[i] + ec[i + 1]) for i in range(len(ec) - 1) if np.isfinite(mv[i]) and np.isfinite(mv[i + 1])
                 and np.sign(mv[i]) != np.sign(mv[i + 1]) and min(abs(mv[i]), abs(mv[i + 1])) > 3]
        res = {name: line_E(lm, Lq) for name, lm in RES_LINES}
        print(f"  L_z {Lq}: N {int(m.sum()):,}; density clumps at E {[round(p / 1e3, 1) for p in peaks]}; <v_r> sign changes at E "
              f"{[round(c_ / 1e3, 1) for c_ in cross]}")
        print("     resonance lines at this L_z: " + ", ".join(f"{k} {v_ / 1e3:.1f}" for k, v_ in res.items() if np.isfinite(v_)))

    panels = [("all stars", np.ones(len(E), bool), 25, 0.5e3), ("[M/H] < −1", mh < -1, 100, 2e3), ("[M/H] > −0.5", mh > -0.5, 25, 0.5e3)]
    set_style()
    fig, axs = plt.subplots(2, 3, figsize=(17.5, 10.5), sharex=True, sharey=True)
    for c, (lab, sel, dl, de) in enumerate(panels):
        eL, eE = np.arange(eLr[0], eLr[1] + dl, dl), np.arange(e_lo, e_hi + de, de)
        n = np.histogram2d(L[sel], E[sel], bins=[eL, eE])[0]
        s = np.histogram2d(L[sel], E[sel], bins=[eL, eE], weights=vr[sel])[0]
        with np.errstate(invalid="ignore", divide="ignore"):
            mv = np.where(n >= NMIN, s / n, np.nan)
        im0 = axs[0, c].pcolormesh(eL, eE / 1e3, np.ma.masked_equal(n.T / n.max(), 0), cmap="viridis", norm=LogNorm(1e-4, 1), rasterized=True)
        im1 = axs[1, c].pcolormesh(eL, eE / 1e3, mv.T, cmap="bwr", vmin=-20, vmax=20, rasterized=True)
        axs[0, c].set_title(f"{lab}\nN = {int(sel.sum()):,}, {dl} kpc km/s × {de / 1e3:g} 10³ km²/s²", fontsize=10)
        for ax in axs[:, c]:
            for xv_ in (-500, 500):
                ax.axvline(xv_, color=INK, lw=0.8, ls="--")
            ax.axvline(0, color=INK, lw=0.8, ls=":")
            ok = (Lc_ < eLr[1]) & (Ec_ < e_hi)
            ax.plot(Lc_[ok], Ec_[ok] / 1e3, color=INK_2, lw=0.8)
            ax.plot(-Lc_[ok], Ec_[ok] / 1e3, color=INK_2, lw=0.8)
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
        axs[r_, 0].set_ylabel(r"$E$ [10$^3$ km$^2$/s$^2$; McMillan17]")
    fig.colorbar(im0, ax=axs[0, :], fraction=0.012, pad=0.01, label="density / peak")
    fig.colorbar(im1, ax=axs[1, :], fraction=0.012, pad=0.01, label=r"$\langle v_r \rangle$ [km/s]")
    fig.text(0.01, 0.005, "Gaia DR4 RV stars, parallax/error > 5 (bias-corrected), RUWE < 1.4, d < 1.5 kpc, |z| < 1 kpc; standard solar frame (R0 8.178 kpc, "
             "v☉ (11.1, 247.4, 7.25) km/s). E in the McMillan17 potential; v_r spherical.\nBlack: resonance lines Ω_φ + (l/m) Ω_R = Ω_b for McMillan17 and "
             f"Ω_b = {OM_B:g} km/s/kpc (planar orbits); grey: circular orbits; dashed / dotted: L_z = ±500 / 0.", fontsize=8, color=INK_2)
    savefig(fig, "gaia_dr4_solar_neighbourhood_energy_vs_angular_momentum_density_and_mean_vr_mcmillan17_resonances_omega33")


if __name__ == "__main__":
    main()
