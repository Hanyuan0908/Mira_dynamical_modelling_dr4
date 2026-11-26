"""Do the 25 Test 2 trial families scale the bar correctly after the axisymmetric files were rebuilt? (2026-11-26)

The cluster-built "axisymmetric" baryon files carried the bar, so bar_frac rescaled AND rotated the trial bar
(PROGRESS 2026-11-26: bar_frac 0.5 gave 0.891 of the bar force turned +13.5 deg; 1.5 gave 1.272, -9.3 deg). On the
Linux workstation (2026-11-26) the 18 defective families on the portable drive (N-body t = 2, 3, 4, 5.5, 7 and the 13
Auriga) were backed up to mock/<galaxy>_potential_defective_2026-11/ and their axisymmetrised files re-expanded with
potential_family.py (mmax = 0, existing component files kept); the 7 intermediate N-body snapshots were already
correct (laptop rebuilds of 2026-11-21).

For every family the trial potential is built EXACTLY as the pipeline builds it (steady_state_likelihood.
bar_aligned_potential, S = 1) at bar_frac = 1e-4, 0.5, 1, 1.5, 2, and the m = 2 coefficient of the midplane radial
force on the R = 4 kpc ring is compared with bar_frac = 1: |m2| ratio (correct: 0, 0.5, 1, 1.5, 2) and phase shift
(correct: 0). Same measurement as check_auriga_family_axisymmetry.py.
Also: the rebuilt t = 7 family against nbody_clusteraxifix (same component files, axi files rebuilt on the laptop
on 2026-11-25): max relative difference of potential and force at 2,000 random points, R < 8 kpc, |z| < 3 kpc, for
the axisymmetric file and for the trial potential at bar_frac 0.5 and 1.5.

Usage: python check_trial_families_after_axi_rebuild.py -> results/trial_family_check_after_axi_rebuild.csv
"""
import time

import numpy as np
import pandas as pd
import agama

from common import RESULTS_DIR
import potential_family as pf
import steady_state_likelihood as ssl
from galaxies import galaxy

agama.setUnits(mass=1, length=1, velocity=1)
NBODY = ["nbody", "nbody_t2", "nbody_t2.375", "nbody_t2.625", "nbody_t3", "nbody_t3.375", "nbody_t3.625", "nbody_t4",
         "nbody_t4.5", "nbody_t5", "nbody_t5.5", "nbody_t6.25"]
AURIGA = [f"au{h}" for h in (5, 9, 10, 12, 14, 17, 18, 20, 22, 24, 26, 27, 28)]
REBUILT = {"nbody", "nbody_t2", "nbody_t3", "nbody_t4", "nbody_t5.5", *AURIGA}
BAR_FRACS = (1e-4, 0.5, 1.5, 2.0)
PH = np.linspace(0, 2 * np.pi, 72, endpoint=False)


def m2(pot, R=4.0):
    """Complex m = 2 coefficient of the midplane radial force on a ring."""
    X = np.column_stack([R * np.cos(PH), R * np.sin(PH), np.zeros_like(PH)])
    F = pot.force(X)
    FR = F[:, 0] * np.cos(PH) + F[:, 1] * np.sin(PH)
    return 2 * np.mean(FR * np.exp(-2j * PH))


def max_rel_diff(p1, p2, X):
    dphi = np.max(np.abs(p1.potential(X) - p2.potential(X)) / np.abs(p2.potential(X)))
    f1, f2 = p1.force(X), p2.force(X)
    dF = np.max(np.linalg.norm(f1 - f2, axis=1) / np.linalg.norm(f2, axis=1))
    return dphi, dF


def main():
    rows = []
    for g in NBODY + AURIGA:
        t0 = time.time()
        c1 = m2(ssl.bar_aligned_potential(1.0, 1.0, g))
        r = dict(galaxy=g, axi_files="rebuilt 2026-11-26 (this machine)" if g in REBUILT else "laptop-built 2026-11-21",
                 check_family=pf.check_family(g), pot_dir=str(galaxy(g)["pot_dir"].name))
        for f in BAR_FRACS:
            c = m2(ssl.bar_aligned_potential(f, 1.0, g))
            k = "0" if f == 1e-4 else f"{f:g}"
            r[f"bar_force_rel_barfrac{k}"] = abs(c) / abs(c1)
            r[f"bar_turned_deg_barfrac{k}"] = np.degrees(0.5 * np.angle(c / c1)) if abs(c) > 1e-6 * abs(c1) else np.nan
        rows.append(r)
        print(f"{g:14s} check {r['check_family']:.1e} | bar force at bar_frac 0/0.5/1.5/2 = "
              + " ".join(f"{r[f'bar_force_rel_barfrac{k}']:.4f}" for k in ("0", "0.5", "1.5", "2")) + " | turned "
              + " ".join(f"{r[f'bar_turned_deg_barfrac{k}']:+.4f}" for k in ("0.5", "1.5", "2"))
              + f" deg  ({time.time() - t0:.0f} s)", flush=True)
    df = pd.DataFrame(rows)
    out = RESULTS_DIR / "trial_family_check_after_axi_rebuild.csv"
    df.to_csv(out, index=False)

    rng = np.random.default_rng(1)
    n = 2000
    R, ph, z = 8 * np.sqrt(rng.random(n)), 2 * np.pi * rng.random(n), rng.uniform(-3, 3, n)
    X = np.column_stack([R * np.cos(ph), R * np.sin(ph), z])
    a = agama.Potential(str(pf.files("nbody")["axi"]))
    b = agama.Potential(str(pf.files("nbody_clusteraxifix")["axi"]))
    print(f"\nrebuilt t = 7 vs nbody_clusteraxifix, axisymmetric potential: max rel. diff phi {max_rel_diff(a, b, X)[0]:.1e}, "
          f"force {max_rel_diff(a, b, X)[1]:.1e}")
    for f in (0.5, 1.5):
        d = max_rel_diff(ssl.bar_aligned_potential(f, 1.0, "nbody"), ssl.bar_aligned_potential(f, 1.0, "nbody_clusteraxifix"), X)
        print(f"rebuilt t = 7 vs nbody_clusteraxifix, trial potential at bar_frac {f}: max rel. diff phi {d[0]:.1e}, force {d[1]:.1e}")
    print(f"wrote {out.relative_to(RESULTS_DIR.parent)}")


if __name__ == "__main__":
    main()
