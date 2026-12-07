"""Resonance lines in the energy - angular momentum plane for a given pattern speed (user, 2026-12-07: "label the E-Lz space into lines
of different resonances ... give me the formula of how to get that line at a given pattern speed").

Theory (planar orbits in the axisymmetrised potential Phi_0(R) = Phi_0(R, z = 0)):
  Phi_eff(R) = Phi_0(R) + L_z^2 / (2 R^2); turning points R_p, R_a: Phi_eff = E.
  T_R = 2 int_{R_p}^{R_a} dR / sqrt(2 (E - Phi_eff)),  Omega_R = 2 pi / T_R
  Delta_phi = 2 int_{R_p}^{R_a} (L_z / R^2) dR / sqrt(2 (E - Phi_eff)),  Omega_phi = Delta_phi / T_R
  resonance (l, m):  m (Omega_phi - Omega_b) + l Omega_R = 0
     CR (0, 2): Omega_phi = Omega_b;  ILR (-1, 2): Omega_phi - Omega_R / 2 = Omega_b;  OLR (+1, 2): Omega_phi + Omega_R / 2 = Omega_b;
     inner / outer 4:1 (-1, 4) / (+1, 4): Omega_phi -/+ Omega_R / 4 = Omega_b.
  Each line is the zero contour of that function over a grid in (L_z, E). Near-circular limit: Omega_R -> kappa, Omega_phi -> Omega, so
  every line starts on the circular-orbit curve at the epicyclic radius where Omega -/+ kappa / 2 (or / 4) = Omega_b.
  Integrals: R = Rbar - Delta cos(psi), psi in [0, pi] (removes the turning-point singularities), 64-point Gauss-Legendre.
Potential: the N-body's axisymmetric AGAMA expansion (mock/nbody_potential/Nbody_axi.ini). Particle energies in the same potential:
E = v^2 / 2 + Phi_0(R, z) (so the E axis differs slightly from the earlier figures, which used the simulation's own barred pot_sim).
Data: N-body t = 7, all 2,000,000 star particles; density and mean v_R per bin (>= 20 particles), whole galaxy, as before.
Check printed: epicyclic resonance radii from Phi_0 against results/nbody_ground_truth.json.
Figure: figures/nbody_t7_energy_vs_angular_momentum_resonance_lines_omega<Omega_b>.png
Run: python scripts/plot_nbody_energy_angular_momentum_resonance_lines.py [--omega 26.02]
"""
import argparse
import json

import agama
import h5py
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from scipy.optimize import brentq

from common import CMAP_SEQ, INK, INK_2, INK_MUTED, MOCK_DIR, RESULTS_DIR, set_style, savefig
from plot_nbody_energy_angular_momentum_bar_signature import binned, NMIN

STARS = MOCK_DIR / "nbody_stars_mwframe.hdf5"
POT_AXI = MOCK_DIR / "nbody_potential" / "Nbody_axi.ini"
TRUTH = RESULTS_DIR / "nbody_ground_truth.json"
RES = [("CR", 0, 2, "-", 2.0), ("ILR", -1, 2, (0, (6, 3)), 1.6), ("OLR", 1, 2, (0, (6, 2, 1.5, 2)), 1.6),
       ("inner 4:1", -1, 4, (0, (1.5, 2)), 1.6), ("outer 4:1", 1, 4, (0, (10, 3)), 1.2)]
CMAP_V = mpl.colormaps["coolwarm"].copy()
CMAP_V.set_bad((0, 0, 0, 0))
XG, WG = np.polynomial.legendre.leggauss(64)
PSI, WPSI = 0.5 * np.pi * (XG + 1), 0.5 * np.pi * WG


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--omega", type=float, default=None, help="pattern speed (km/s/kpc); default: the snapshot's measured value")
    a = ap.parse_args()
    tr = json.loads(TRUTH.read_text())
    om = a.omega if a.omega is not None else tr["Omega_p_kms_kpc"]
    pot = agama.Potential(str(POT_AXI))
    Rg = np.geomspace(0.005, 80, 6000)
    P0 = pot.potential(np.column_stack([Rg, 0 * Rg, 0 * Rg]))
    F0 = pot.force(np.column_stack([Rg, 0 * Rg, 0 * Rg]))[:, 0]           # F_R = -dPhi/dR
    vc2 = -Rg * F0
    Om = np.sqrt(vc2) / Rg
    dOm2 = np.gradient(Om ** 2, Rg)
    kap = np.sqrt(np.maximum(Rg * dOm2 + 4 * Om ** 2, 0))
    phi0 = lambda r: np.interp(r, Rg, P0)

    # epicyclic resonance radii (check against the ground truth)
    print(f"Omega_b = {om:.2f} km/s/kpc; epicyclic radii from Phi_0 (Omega - l kappa / m = Omega_b):")
    for name, l, m, _, _ in RES:
        f = Om + l * kap / m - om
        roots = [Rg[i] - f[i] * (Rg[i + 1] - Rg[i]) / (f[i + 1] - f[i]) for i in range(len(Rg) - 1) if f[i] * f[i + 1] < 0 and Rg[i] > 0.05]
        print(f"  {name}: R = {', '.join(f'{r:.2f}' for r in roots) if roots else 'none'} kpc")
    print(f"  ground truth (results/nbody_ground_truth.json, Omega_b {tr['Omega_p_kms_kpc']:.2f}): ILR {tr['R_ILR_kpc']}, CR {tr['R_CR_kpc']:.2f}, OLR {tr['R_OLR_kpc']}")

    # frequencies on an (L_z, E) grid
    Lc = Rg * np.sqrt(vc2)
    Ec = 0.5 * vc2 + P0
    Lgrid = np.linspace(10, 4500, 230)
    Egrid = np.linspace(np.interp(Lgrid[0], Lc, Ec), -0.75e5, 260)
    OR = np.full((len(Lgrid), len(Egrid)), np.nan)
    OP = np.full_like(OR, np.nan)
    for i, L in enumerate(Lgrid):
        Rc = np.interp(L, Lc, Rg)
        Eci = np.interp(L, Lc, Ec)
        peff = lambda r: phi0(r) + L * L / (2 * r * r)
        for j, E in enumerate(Egrid):
            if E <= Eci + 50:
                continue
            try:
                rp = brentq(lambda r: peff(r) - E, 1e-3, Rc)
                ra = brentq(lambda r: peff(r) - E, Rc, 79.0)
            except ValueError:
                continue
            Rb, Dl = 0.5 * (ra + rp), 0.5 * (ra - rp)
            Rpsi = Rb - Dl * np.cos(PSI)
            kin = 2 * (E - peff(Rpsi))
            if np.any(kin <= 0):
                kin = np.maximum(kin, 1e-12)
            jac = Dl * np.sin(PSI) / np.sqrt(kin)
            I1 = np.sum(WPSI * jac)
            I2 = np.sum(WPSI * jac * L / Rpsi ** 2)
            OR[i, j], OP[i, j] = np.pi / I1, I2 / I1
    print(f"frequency grid: {int(np.isfinite(OR).sum()):,} of {OR.size:,} (L_z, E) points with a bound orbit")
    j0 = np.nanargmin(np.abs(Lgrid - 1923))
    print(f"  check near-circular limit at L_z {Lgrid[j0]:.0f}: lowest-E point Omega_R {OR[j0][np.isfinite(OR[j0])][0]:.2f}, "
          f"kappa {np.interp(np.interp(Lgrid[j0], Lc, Rg), Rg, kap):.2f}; Omega_phi {OP[j0][np.isfinite(OP[j0])][0]:.2f}, "
          f"Omega {np.interp(np.interp(Lgrid[j0], Lc, Rg), Rg, Om):.2f} km/s/kpc")

    # particles, energies in Phi_0
    with h5py.File(STARS, "r") as f:
        x, y, z, vx, vy, vz = (f[k][:].astype(float) for k in ("x", "y", "z", "vx", "vy", "vz"))
    R = np.hypot(x, y)
    Lz = -(x * vy - y * vx)
    vR = (x * vx + y * vy) / R
    E = 0.5 * (vx ** 2 + vy ** 2 + vz ** 2) + pot.potential(np.column_stack([x, y, z]))
    eL = np.linspace(-1000, 4500, 221)
    eE = np.linspace(np.percentile(E, 0.05), np.percentile(E, 99.8), 201)
    n, W, mv, se = binned(Lz, E, vR, np.ones(len(x)), eL, eE)

    set_style()
    fig, axs = plt.subplots(1, 2, figsize=(15.5, 6.9))
    im = axs[0].pcolormesh(eL, eE / 1e5, np.ma.masked_equal(n.T, 0), cmap=CMAP_SEQ, norm=LogNorm(vmin=1, vmax=n.max()), rasterized=True)
    fig.colorbar(im, ax=axs[0], fraction=0.046, pad=0.02, label="particles per bin")
    axs[0].set_title("(a) density, whole galaxy, with resonance lines", loc="left")
    axs[1].set_facecolor(INK_MUTED)
    im = axs[1].pcolormesh(eL, eE / 1e5, mv.T, cmap=CMAP_V, vmin=-40, vmax=40, rasterized=True)
    fig.colorbar(im, ax=axs[1], fraction=0.046, pad=0.02, label=r"mean $v_R$ (km/s)")
    axs[1].set_title(r"(b) mean $v_R$, whole galaxy, with resonance lines", loc="left")
    LL, EE = np.meshgrid(Lgrid, Egrid, indexing="ij")
    for ax in axs:
        ax.plot(Lc, Ec / 1e5, color=INK_2, lw=1.0)
        for name, l, m, ls, lw in RES:
            Fz = m * (OP - om) + l * OR
            cs = ax.contour(LL, EE / 1e5, Fz, levels=[0], colors=[INK], linewidths=lw, linestyles=[ls])
            segs = [s_ for s_ in cs.allsegs[0] if len(s_) > 5]
            if segs:
                top = max(segs, key=len)
                k = np.argmax(top[:, 1])
                ax.annotate(name, top[k], textcoords="offset points", xytext=(3, 3), fontsize=9, color=INK,
                            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.75))
        ax.set_xlim(eL[0], eL[-1])
        ax.set_ylim(eE[0] / 1e5, eE[-1] / 1e5)
        ax.set_xlabel(r"$L_z = R\,v_\phi$ (kpc km/s; positive along the rotation)")
        ax.set_ylabel(r"$E$ ($10^5$ km$^2$ s$^{-2}$; axisymmetrised potential)")
    fig.text(0.01, 0.003, f"N-body t = 7, 2,000,000 star particles. Resonance lines for Ω_b = {om:.2f} km/s/kpc: m(Ω_φ − Ω_b) + l Ω_R = 0 for planar orbits in the "
             "axisymmetrised potential (CR: l = 0, m = 2; ILR / OLR: l = ∓1, m = 2; 4:1: l = ∓1, m = 4).\nGrey: circular orbits, where each line starts at its "
             "epicyclic radius. E = v²/2 + Φ₀ (axisymmetrised AGAMA potential of the N-body).", fontsize=8, color=INK_2)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    savefig(fig, f"nbody_t7_energy_vs_angular_momentum_resonance_lines_omega{om:.2f}")


if __name__ == "__main__":
    main()
