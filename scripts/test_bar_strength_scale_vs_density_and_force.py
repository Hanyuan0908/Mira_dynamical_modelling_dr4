"""Why is the fitted bar's peak A2/A0 lower than Hunter+24's although S_A (bar_frac) > 1? (user, 2026-12-11: "Why the maximum bar A2/A0 is
lower but S_A > 1? Is this not suspicious?")

Claim tested: in the trial family (potential_family.make_potential / steady_state_likelihood.bar_aligned_potential) the bar enters as
    Phi = Phi_axi + S_A [Phi_bary(x / S_L) - Phi_bary,axi(x / S_L)]
(AGAMA scale modifier [S_A S_L, S_L]: Phi -> (A / S) Phi(x / S)). By Poisson's equation the bar's DENSITY perturbation is then
    delta rho(x) = (S_A / S_L^2) delta rho_H24(x / S_L),
its m = 2 FORCE (gradient) scales as S_A / S_L, and its POTENTIAL as S_A; the m = 0 part is untouched, so A0(R) is Hunter+24's. Hence
    A2/A0_model(R) = (S_A / S_L^2) A2_H24(R / S_L) / A0_H24(R).
Printed:
  1. at the posterior median (S_L 1.173, S_A 1.066): the measured A2/A0(R) (midplane density, as plot_bar_strength_profile_recovery.a2_over_a0)
     against this prediction (max |difference|), and the peak values;
  2. the m = 2 amplitudes of the midplane potential, of the tangential force F_phi and of the density, model / Hunter+24, at the same
     scaled radius (R_model = S_L R_H24), against S_A, S_A / S_L and S_A / S_L^2;
  3. over the adopted chain: S_A / S_L (force factor) and S_A / S_L^2 (density factor), 16 / 50 / 84%; and the peak tangential-force ratio
     Q_T = max_phi |F_phi| / |<F_R>| (Combes & Sanders 1981) of the fitted potential vs Hunter+24.
Run: python scripts/test_bar_strength_scale_vs_density_and_force.py
"""
import numpy as np
import agama

import steady_state_likelihood as ssl
from common import RESULTS_DIR

agama.setUnits(mass=1, length=1, velocity=1)
CHAIN = RESULTS_DIR / "gaia_dr4_mira_lmcw0686_hunter24_bar4_vc_phib15to30" / "chain_sym_r0.3_z2_dz2_B_vc_scale_free_with_potential_bar_prior.npy"
R = np.arange(0.3, 8.0 + 1e-9, 0.1)
PHI = np.linspace(0, 2 * np.pi, 72, endpoint=False)
RR, PP = np.meshgrid(R, PHI, indexing="ij")
PTS = np.column_stack([(RR * np.cos(PP)).ravel(), (RR * np.sin(PP)).ravel(), np.zeros(RR.size)])


def m2(field):
    f = field.reshape(RR.shape)
    return f.mean(axis=1), 2 * np.abs((f * np.exp(-2j * PP)).mean(axis=1))


def profiles(f, S):
    p = ssl.bar_aligned_potential(f, S, "mw")
    a0, a2 = m2(p.density(PTS))
    _, phi2 = m2(p.potential(PTS))
    F = p.force(PTS)
    x, y = PTS[:, 0], PTS[:, 1]
    Rr = np.hypot(x, y)
    Fphi = (-y * F[:, 0] + x * F[:, 1]) / Rr
    FR = (x * F[:, 0] + y * F[:, 1]) / Rr
    FRm, _ = m2(FR)
    _, fphi2 = m2(Fphi)
    QT = np.abs(Fphi.reshape(RR.shape)).max(axis=1) / np.abs(FRm)
    return dict(a0=a0, a2=a2, phi2=phi2, fphi2=fphi2, QT=QT)


def main():
    ch = np.load(CHAIN).astype(float)
    SL, SA = np.median(ch[:, 2]), np.median(ch[:, 3])
    H, M = profiles(1.0, 1.0), profiles(SA, SL)
    meas = M["a2"] / M["a0"]
    pred = (SA / SL ** 2) * np.interp(R / SL, R, H["a2"]) / H["a0"]
    ok = (R / SL >= R[0])
    print(f"1. posterior median S_L {SL:.3f}, S_A {SA:.3f}: A0 model / A0 Hunter+24 max |ratio - 1| {np.max(np.abs(M['a0'] / H['a0'] - 1)):.1e}")
    print(f"   A2/A0 measured vs (S_A / S_L^2) A2_H24(R / S_L) / A0_H24(R): max |difference| {np.max(np.abs(meas - pred)[ok]):.4f} "
          f"(values up to {np.max(meas):.3f})")
    kH, kM = np.argmax(H["a2"] / H["a0"]), np.argmax(meas)
    print(f"   peak A2/A0: Hunter+24 {H['a2'][kH] / H['a0'][kH]:.3f} at R {R[kH]:.1f}; model {meas[kM]:.3f} at R {R[kM]:.1f} kpc")
    print("2. model / Hunter+24 m = 2 amplitudes at the scaled radius R_model = S_L R_H24 (R_H24 = 1.5, 2.0, 2.5, 3.0 kpc):")
    for name, key, expect in [("potential", "phi2", SA), ("tangential force", "fphi2", SA / SL), ("density", "a2", SA / SL ** 2)]:
        r = [np.interp(SL * rh, R, M[key]) / np.interp(rh, R, H[key]) for rh in (1.5, 2.0, 2.5, 3.0)]
        print(f"   {name:16s}: " + ", ".join(f"{v:.3f}" for v in r) + f"   (expected {expect:.3f})")
    fF, fD = ch[:, 3] / ch[:, 2], ch[:, 3] / ch[:, 2] ** 2
    print(f"3. over the chain: S_A / S_L (force factor) {np.percentile(fF, [16, 50, 84]).round(3)}; S_A / S_L^2 (density factor) "
          f"{np.percentile(fD, [16, 50, 84]).round(3)}; P(S_A / S_L^2 < 1) {np.mean(fD < 1):.3f}")
    kq = np.argmax(H["QT"][R < 6]); km = np.argmax(M["QT"][R < 6])
    print(f"   peak Q_T (R < 6 kpc): Hunter+24 {H['QT'][kq]:.3f} at R {R[kq]:.1f}; fitted median {M['QT'][km]:.3f} at R {R[km]:.1f} kpc")


if __name__ == "__main__":
    main()
