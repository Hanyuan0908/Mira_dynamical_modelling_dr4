"""Example: bar resonance lines ("ridges") in the energy - angular momentum plane for the McMillan (2017) potential and a bar pattern
speed of 33 km/s/kpc (user, 2026-12-07). Standalone: needs only numpy, scipy, matplotlib and agama.

The recipe (as in Dillamore, Belokurov & Evans 2024, arXiv:2402.14907, eq. 3, but solved numerically in a realistic potential instead
of their analytic isochrone):

  1. Take the axisymmetric potential Phi(R, z) and work with planar orbits (z = 0, J_z = 0):
         Phi_eff(R) = Phi(R, 0) + L_z^2 / (2 R^2).
  2. For a given (E, L_z) the orbit oscillates between the pericentre R_p and apocentre R_a, the two roots of Phi_eff(R) = E.
  3. Radial period and azimuthal advance over one radial period:
         T_R       = 2 int_{R_p}^{R_a} dR / sqrt(2 (E - Phi_eff(R))),               Omega_R   = 2 pi / T_R,
         Delta_phi = 2 int_{R_p}^{R_a} (L_z / R^2) dR / sqrt(2 (E - Phi_eff(R))),   Omega_phi = Delta_phi / T_R.
     (Substituting R = Rbar - Delta cos(psi), psi in [0, pi], removes the 1/sqrt singularities at the turning points.)
  4. Resonance (l, m) with a bar of pattern speed Omega_b:
         m (Omega_phi - Omega_b) + l Omega_R = 0,  i.e.  Omega_phi + (l/m) Omega_R = Omega_b.
     ILR l/m = -1/2, inner 4:1 -1/4, CR 0, outer 4:1 +1/4, OLR +1/2, and the higher-order l/m = 1 (important for halo stars).
  5. Evaluate Omega_phi + (l/m) Omega_R - Omega_b on a grid of (L_z, E) and draw its zero contour: that curve is the resonance line.
     In the near-circular limit (Omega_R -> kappa, Omega_phi -> Omega) each line starts on the circular-orbit curve at the epicyclic
     resonance radius, where Omega + (l/m) kappa = Omega_b.
  Stars trapped at a resonance are NOT spread along these curves but librate across them along lines of constant Jacobi energy
  E_J = E - Omega_b L_z (straight lines of slope Omega_b in this plane; Dillamore et al. 2023, arXiv:2303.00008); one such line, through
  corotation, is drawn for reference.

Potential: agama's data/McMillan17.ini (McMillan 2017, MNRAS 465, 76). Units: kpc, km/s, E in (km/s)^2.
Figure: figures/mcmillan17_bar_resonance_lines_energy_vs_angular_momentum_omega33.png
Run: python scripts/example_bar_resonance_lines_energy_angular_momentum_mcmillan17.py [--omega 33]
"""
import argparse
import os

import agama
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import brentq

from common import ACCENT, BLUE_RAMP, INK, INK_2, set_style, savefig

agama.setUnits(length=1, velocity=1, mass=1)                       # kpc, km/s, Msun
POT_FILE = os.path.join(os.path.dirname(agama.__file__), "data", "McMillan17.ini")
RESONANCES = [("ILR", -1 / 2), ("inner 4:1", -1 / 4), ("CR", 0.0), ("outer 4:1", 1 / 4), ("OLR", 1 / 2), ("l/m = 1", 1.0)]
COLOURS = [BLUE_RAMP[6], BLUE_RAMP[4], INK, BLUE_RAMP[3], ACCENT, "#a5402a"]
X_GL, W_GL = np.polynomial.legendre.leggauss(128)
PSI, W_PSI = 0.5 * np.pi * (X_GL + 1), 0.5 * np.pi * W_GL


def midplane_profiles(pot):
    """Phi(R), v_c(R), Omega(R), kappa(R) in the midplane on a fine log grid."""
    R = np.geomspace(0.01, 200, 8000)
    xyz = np.column_stack([R, 0 * R, 0 * R])
    phi = pot.potential(xyz)
    vc2 = -R * pot.force(xyz)[:, 0]                                  # agama force = -grad Phi, so v_c^2 = -R F_R
    Om = np.sqrt(vc2) / R
    kappa = np.sqrt(R * np.gradient(Om ** 2, R) + 4 * Om ** 2)
    return R, phi, vc2, Om, kappa


def frequencies(E, L, R, phi):
    """Omega_R, Omega_phi of the planar orbit with energy E and angular momentum L (NaN if not bound)."""
    peff = lambda r: np.interp(r, R, phi) + L * L / (2 * r * r)
    Rg = R[np.argmin(phi + L * L / (2 * R * R))]                    # guiding radius (minimum of Phi_eff)
    if E <= peff(Rg):
        return np.nan, np.nan
    try:
        rp = brentq(lambda r: peff(r) - E, 1e-4, Rg)
        ra = brentq(lambda r: peff(r) - E, Rg, R[-1])
    except ValueError:
        return np.nan, np.nan
    Rbar, Delta = 0.5 * (ra + rp), 0.5 * (ra - rp)
    Rpsi = Rbar - Delta * np.cos(PSI)
    jac = Delta * np.sin(PSI) / np.sqrt(np.maximum(2 * (E - peff(Rpsi)), 1e-12))
    half_T = np.sum(W_PSI * jac)                                     # T_R / 2
    half_dphi = np.sum(W_PSI * jac * L / Rpsi ** 2)                 # Delta_phi / 2
    return np.pi / half_T, half_dphi / half_T


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--omega", type=float, default=33.0, help="bar pattern speed (km/s/kpc)")
    a = ap.parse_args()
    om_b = a.omega
    pot = agama.Potential(POT_FILE)
    R, phi, vc2, Om, kappa = midplane_profiles(pot)
    Lc, Ec = R * np.sqrt(vc2), 0.5 * vc2 + phi                       # circular orbits

    print(f"McMillan17: v_c(8.2 kpc) = {np.interp(8.2, R, np.sqrt(vc2)):.1f} km/s; Omega_b = {om_b:g} km/s/kpc")
    print("epicyclic resonance radii (Omega + (l/m) kappa = Omega_b):")
    for name, lm in RESONANCES:
        f = Om + lm * kappa - om_b
        roots = [R[i] for i in range(len(R) - 1) if f[i] * f[i + 1] < 0 and R[i] > 0.05]
        print(f"  {name:10s} l/m = {lm:+.2f}: R = {', '.join(f'{r:.2f}' for r in roots) if roots else 'none (no circular orbit is resonant)'} kpc")

    # frequency grid
    # two grids, prograde (L_z > 0) and retrograde (L_z < 0): Omega_phi jumps from +Omega_R/2 to -Omega_R/2 across L_z = 0 (a radial
    # orbit reverses its sense), so a single contour across L_z = 0 would draw spurious vertical lines there
    E_lo = np.interp(0.3, R, Ec)                                     # circular orbit at R = 0.3 kpc
    Egrid = np.linspace(E_lo, -1.05e5, 360)
    grids = []
    for Lgrid in [np.linspace(-2000, -10, 110), np.linspace(10, 4500, 250)]:
        LL, EE = np.meshgrid(Lgrid, Egrid, indexing="ij")
        OmR, OmP = np.full(LL.shape, np.nan), np.full(LL.shape, np.nan)
        for i, L in enumerate(Lgrid):
            for j, E in enumerate(Egrid):
                OmR[i, j], OmP[i, j] = frequencies(E, L, R, phi)
        grids.append((LL, EE, OmR, OmP))
        print(f"frequency grid, L_z {Lgrid[0]:+.0f} to {Lgrid[-1]:+.0f}: {int(np.isfinite(OmR).sum()):,} bound orbits of {OmR.size:,} points")
    Lgrid = np.array([-2000.0, 4500.0])

    set_style()
    fig, ax = plt.subplots(figsize=(9.2, 7.0))
    ok = (Lc < 4500) & (Ec < Egrid[-1])
    ax.fill_between(np.concatenate([[Lgrid[0]], Lc[ok], [Lgrid[-1]]]), Egrid[0] / 1e5,
                    np.concatenate([[Ec[ok][0]], Ec[ok], [np.interp(Lgrid[-1], Lc, Ec)]]) / 1e5,
                    color="#e4e3df", lw=0, label="no orbits (below circular)")
    ax.plot(Lc[ok], Ec[ok] / 1e5, color=INK_2, lw=1.2, label="circular orbits")
    ax.plot(-Lc[ok], Ec[ok] / 1e5, color=INK_2, lw=1.2)
    for (name, lm), col in zip(RESONANCES, COLOURS):
        msg = []
        for g, (LL, EE, OmR, OmP) in enumerate(grids):
            F = OmP + lm * OmR - om_b
            cs = ax.contour(LL, EE / 1e5, F, levels=[0], colors=[col], linewidths=2.0)
            segs = [s for s in cs.allsegs[0] if len(s) > 5]
            if not segs:
                continue
            seg = max(segs, key=len)
            seg = seg[np.argsort(seg[:, 0])]
            side = "retrograde" if g == 0 else "prograde"
            msg.append(f"{side}: E from {seg[:, 1].min() * 1e5:.0f} to {seg[:, 1].max() * 1e5:.0f}"
                       + (f", E(L_z = 1000) {np.interp(1000, seg[:, 0], seg[:, 1]) * 1e5:.0f}" if seg[0, 0] < 1000 < seg[-1, 0] else ""))
            if g == 1:                                               # label the prograde branch where it meets the circular orbits
                ax.annotate(name, seg[-1], textcoords="offset points", xytext=(6, -2), ha="left", va="top", fontsize=9, color=col,
                            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))
        print(f"  {name}: " + ("; ".join(msg) if msg else "no line in the plotted range"))
    # constant Jacobi energy through corotation (slope Omega_b): the direction trapped stars move in
    r_cr = [R[i] for i in range(len(R) - 1) if (Om[i] - om_b) * (Om[i + 1] - om_b) < 0][0]
    L_cr, E_cr = np.interp(r_cr, R, Lc), np.interp(r_cr, R, Ec)
    ll = np.array([Lgrid[0], Lgrid[-1]])
    ax.plot(ll, (E_cr + om_b * (ll - L_cr)) / 1e5, color=INK, lw=1.0, ls=(0, (5, 3)), label=r"$E_J = E - \Omega_b L_z$ = const through CR")
    ax.set_xlim(-2000, 4500)
    ax.set_ylim(Egrid[0] / 1e5, Egrid[-1] / 1e5)
    ax.set_xlabel(r"$L_z$ (kpc km/s; positive along the rotation)")
    ax.set_ylabel(r"$E$ ($10^5$ km$^2$ s$^{-2}$)")
    ax.set_title(f"Bar resonances in McMillan (2017), " + r"$\Omega_b$" + f" = {om_b:g} km/s/kpc (planar orbits)", loc="left")
    ax.legend(fontsize=8, loc="lower right")
    fig.text(0.01, 0.003, r"Lines: $\Omega_\phi + (l/m)\,\Omega_R = \Omega_b$, with $\Omega_R$, $\Omega_\phi$ of planar orbits in the McMillan17 potential. "
             "Each starts on the circular-orbit curve at its epicyclic radius.", fontsize=8, color=INK_2)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    savefig(fig, f"mcmillan17_bar_resonance_lines_energy_vs_angular_momentum_omega{om_b:g}")


if __name__ == "__main__":
    main()
