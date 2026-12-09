"""Separatrix (libration) bands of the bar resonances in the L_z - J_R plane for the ADOPTED model (Hunter+24, v_c x 1.026, Omega_b
32.91; steady bar), as Chiba, Friske & Schoenrich (2021) and Chiba & Schoenrich (2021) draw them (user, 2026-12-09: "On the left panel
of the plots you made, can you draw the separatrix band like Chiba et al. did in their plot?").

Pendulum approximation (Chiba et al. 2021 Sect. 2; Dillamore et al. 2024): near the resonance (l, m), with slow action J_s and fast action
J_f (J_phi = m J_s, J_R = l J_s + J_f), H ~ 1/2 G dJ_s^2 + 2 |Psi| cos(theta_s), where
    Psi_lm(J) = < Phi_bar(x(J, theta)) exp[-i (l theta_R + m theta_phi)] >_theta    (bar frame, the fitted non-axisymmetric potential),
    G = d(l Omega_R + m Omega_phi) / dJ_s   (derivative along (dJ_phi, dJ_R) = (m, l) dJ_s).
The separatrix half-width is dJ_s = 2 sqrt(2 |Psi| / |G|); trapped orbits librate along lines of constant J_f, so the band edges are the
resonance line shifted by +-(m, l) dJ_s in (J_phi, J_R). Steady bar (a decelerating bar shrinks and tilts the band; Chiba et al. 2021).
Orbits: AGAMA ActionMapper (Torus Machine) in the model's azimuthally averaged potential, planar (J_z = 1 kpc km/s), 64 x 64 angles.
Resonances: i4:1R (l, m) = (-1, 4), CR (0, 2), 4:1R (1, 4), OLR (1, 2), 4:3R (3, 4), 1:1R (2, 2).
Check: orbits started across the CR and 4:1R bands are integrated 4 Gyr in the steady barred potential; the slow angle librates
(trapped) or circulates (resonance_separatrices_gaia_dr4.trapped criterion).
Usage: python action_space_separatrix_bands_adopted_model.py [--check]
Output: results/action_space_separatrix_bands_adopted_model.npz / .txt
"""
import argparse

import numpy as np
import agama

import steady_state_likelihood as ssl
import solar_neighbourhood_resonances_test_particles as tp
from common import RESULTS_DIR

agama.setUnits(mass=1, length=1, velocity=1)
KEY = "hunter24_vcfit"
RES_LM = [("i4:1R", -1, 4), ("CR", 0, 2), ("4:1R", 1, 4), ("OLR", 1, 2), ("4:3R", 3, 4), ("1:1R", 2, 2)]
JZ = 1.0
TH = np.linspace(0, 2 * np.pi, 64, endpoint=False)


def setup():
    axi, bar, pot, H, b = tp.potentials(KEY, "constant")
    am = agama.ActionMapper(axi)
    vc0 = float(np.sqrt(-tp.R0 * axi.force([tp.R0, 0, 0])[0]))
    return axi, bar, am, b, tp.R0 * vc0


def freq(am, Jr, Jp):
    Jr, Jp = np.atleast_1d(Jr).astype(float), np.atleast_1d(Jp).astype(float)
    aa = np.column_stack([Jr, np.full(len(Jr), JZ), Jp, np.zeros(len(Jr)), np.zeros(len(Jr)), np.zeros(len(Jr))])
    return am(aa, frequencies=True)[1]                                  # (Omega_R, Omega_z, Omega_phi)


def psi(am, bar, Jr, Jp, l, m):
    TR, TP = np.meshgrid(TH, TH, indexing="ij")
    n = TR.size
    aa = np.column_stack([np.full(n, Jr), np.full(n, JZ), np.full(n, Jp), TR.ravel(), np.zeros(n), TP.ravel()])
    xv = am(aa, frequencies=True)[0]
    ph = bar.potential(xv[:, :3])
    return np.mean(ph * np.exp(-1j * (l * TR.ravel() + m * TP.ravel())))


def bands(am, bar, Om, L0):
    jr_grid = np.linspace(0.002, 0.12, 30) * L0
    jp_grid = np.linspace(0.15, 1.9, 351) * L0
    out = {}
    for nm, l, m in RES_LM:
        rows = []
        for Jr in jr_grid:
            fr = freq(am, np.full(len(jp_grid), Jr), jp_grid)
            f = l * fr[:, 0] + m * (fr[:, 2] - Om)
            s = np.flatnonzero(np.isfinite(f[:-1]) & np.isfinite(f[1:]) & (np.sign(f[:-1]) != np.sign(f[1:])))
            if not len(s):
                continue
            j = s[0]
            Jp = jp_grid[j] - f[j] * (jp_grid[j + 1] - jp_grid[j]) / (f[j + 1] - f[j])
            eps = 2.0
            fp = freq(am, [Jr + l * eps, Jr - l * eps], [Jp + m * eps, Jp - m * eps])
            g = ((l * fp[0, 0] + m * fp[0, 2]) - (l * fp[1, 0] + m * fp[1, 2])) / (2 * eps)
            P = abs(psi(am, bar, Jr, Jp, l, m))
            dJs = 2 * np.sqrt(2 * P / abs(g)) if g != 0 else np.nan
            rows.append((Jr, Jp, P, g, dJs))
        out[nm] = np.array(rows)
    return out


def check(am, axi, bar, b, Om, B):
    """Integrate orbits across the CR and 4:1R bands in the steady barred potential and test libration of the slow angle."""
    from resonance_separatrices_gaia_dr4 import trapped
    pot = agama.Potential(axi, bar)
    af = agama.ActionFinder(axi)
    T, NT = 4.0 / ssl.TIME_UNIT_GYR, 2001
    for nm, l, m in (("CR", 0, 2), ("4:1R", 1, 4), ("OLR", 1, 2)):
        rows = B[nm]
        k = int(np.argmin(np.abs(rows[:, 0] / (tp.R0 * 234.8) - 0.03)))
        Jr0, Jp0, P, g, dJs = rows[k]
        res = []
        for frac in (-1.6, -1.2, -0.8, -0.4, 0.0, 0.4, 0.8, 1.2, 1.6):
            Jp, Jr = Jp0 + m * frac * dJs, Jr0 + l * frac * dJs
            if Jr <= 0:
                res.append((frac, np.nan))
                continue
            ths = np.linspace(0, 2 * np.pi, 12, endpoint=False)          # 12 slow-angle phases (theta_phi), theta_R = 0
            aa = np.column_stack([np.full(12, Jr), np.full(12, JZ), np.full(12, Jp), np.zeros(12), np.zeros(12), ths])
            ic = am(aa, frequencies=True)[0]
            o = agama.orbit(potential=pot, ic=ic, time=T, trajsize=NT, Omega=Om, accuracy=1e-6, **ssl.ORBIT_KW)
            tr = np.stack(o[:, 1])
            # trapped() expects AGAMA angles with theta_phi measured in our clockwise convention; here the rotation is counter-clockwise,
            # so pass the sign-flipped azimuthal angle (trapped() flips it back)
            a = af(tr.reshape(-1, 6), actions=True, angles=True)[1].reshape(12, NT, 3)
            thR, thphi = a[..., 0], a[..., 2]
            ts = np.unwrap(l * thR + m * thphi, axis=1)
            d = ts - ts[:, :1]
            circ = (d.max(1) - d.min(1)) >= 2 * np.pi
            cross = (np.sign(d[:, 1:]) != np.sign(d[:, :-1])).sum(1)
            res.append((frac, float(np.mean((~circ) & (cross >= 2)))))
        print(f"check {nm} at J_R/L_z0 ~ {Jr0 / (tp.R0 * 234.8):.3f} (dJ_s {dJs:.1f} kpc km/s): fraction of 12 slow-angle phases trapped vs "
              f"offset in units of dJ_s: " + ", ".join(f"{f:+.1f}: {t:.2f}" for f, t in res), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    axi, bar, am, b, L0 = setup()
    Om = b["Omega"]
    B = bands(am, bar, Om, L0)
    np.savez(RESULTS_DIR / "action_space_separatrix_bands_adopted_model.npz", L0=L0, Omega=Om,
             **{f"{nm}": B[nm] for nm in B}, cols=np.array(["Jr", "Jphi_res", "abs_Psi", "G", "dJs"]))
    with open(RESULTS_DIR / "action_space_separatrix_bands_adopted_model.txt", "w") as fo:
        for nm, l, m in RES_LM:
            r = B[nm]
            if not len(r):
                continue
            for q in (0, len(r) // 2, len(r) - 1):
                line = (f"{nm} (l={l}, m={m}): J_R/L_z0 {r[q, 0] / L0:.3f}: L_z,res/L_z0 {r[q, 1] / L0:.3f}, |Psi| {r[q, 2]:.1f} (km/s)^2, "
                        f"G {r[q, 3]:.4f}, half-width in L_z {m * r[q, 4] / L0:.3f} L_z0, in J_R {l * r[q, 4] / L0:+.3f} L_z0")
                print(line)
                fo.write(line + "\n")
    if a.check:
        check(am, axi, bar, b, Om, B)


if __name__ == "__main__":
    main()
