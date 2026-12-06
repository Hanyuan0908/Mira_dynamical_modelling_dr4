"""Catch-up check (2026-12-06): geometry of the x1 orbits removed as the second apocentre peak, and the corotation / OLR radii
of the trial potentials, at the good-fit design points of gaia_dr4_mira_lmcw0686_hunter24_frame8 (log P <= 2.6 Miras).
Per point: R_CR (Omega_c = Omega_b) and R_OLR (Omega_c + kappa/2 = Omega_b) from the azimuthally averaged radial force at
z = 0; median (10-90%) x_max and y_max of the removed and kept x1 orbits (x1_main_body default rule); and, for the orbits
passing the ratio criterion WITHOUT the r_apo < 7 kpc cut, p99.5 of R_apo and the share with r_apo > 7.
Usage: python x1_removed_ring_geometry_and_resonances.py -> results/<run>/x1_removed_ring_geometry_and_resonances.txt (via tee)
"""
import numpy as np
import pandas as pd
import agama

import steady_state_likelihood as ssl
import dr4_h24_bar_and_frame_search as fr
from x1_main_body import main_body_cut

POINTS = (192, 221, 293, 423, 112, 506, 287, 504, 744)


def resonances(f, S, Om):
    pot = ssl.bar_aligned_potential(f, S, fr.GALAXY)
    R = np.arange(1.0, 30.0, 0.02)
    ph = np.linspace(0, 2 * np.pi, 36, endpoint=False)
    vc2 = np.array([-(pot.force(np.column_stack([r * np.cos(ph), r * np.sin(ph), 0 * ph])) *
                      np.column_stack([np.cos(ph), np.sin(ph), 0 * ph])).sum(1).mean() * r for r in R])
    Om_c = np.sqrt(vc2) / R
    kap = np.sqrt(R * np.gradient(Om_c ** 2, R) + 4 * Om_c ** 2)
    return R[np.argmin(np.abs(Om_c - Om))], R[np.argmin(np.abs(Om_c + kap / 2 - Om))]


def main():
    agama.setUnits(mass=1, length=1, velocity=1)
    keep = np.load(fr.MASK)
    design = pd.read_csv(fr.OUT / "design.csv").set_index("idx")
    print("idx | Omega_b, S, bar_frac | R_CR, R_OLR [kpc] | removed n | removed x_max, y_max median (10-90%) | kept x_max, y_max median | "
          "x1 without the 7 kpc cut: p99.5 R_apo, share r_apo > 7")
    for idx in POINTS:
        p = design.loc[idx]
        d = np.load(fr.RUNS / f"freq_{idx:04d}.npz")
        c, T = list(d["cols"]), d["table"][keep].astype(float)
        g = lambda k: T[:, c.index(k)]
        ratio = np.abs(g("Omega_R_withv") / g("Omega_x_withv") - 2) <= 0.2
        x1 = ratio & (g("r_apo") < 7)
        Ra = g("R_apo")
        rc, _ = main_body_cut(Ra[x1])
        gone, kept = x1 & (Ra >= rc), x1 & (Ra < rc)
        cr, olr = resonances(float(np.exp(p.lnf)), float(np.exp(p.lnS)), float(p.Omega_abs))
        q = lambda v: f"{np.median(v):.2f} ({np.percentile(v, 10):.2f}-{np.percentile(v, 90):.2f})" if len(v) else "-"
        print(f"{idx:4d} | {p.Omega_abs:.1f}, {np.exp(p.lnS):.2f}, {np.exp(p.lnf):.2f} | {cr:.2f}, {olr:.2f} | {gone.sum():3d} | "
              f"{q(g('x_max')[gone])}, {q(g('y_max')[gone])} | {np.median(g('x_max')[kept]):.2f}, {np.median(g('y_max')[kept]):.2f} | "
              f"{np.percentile(Ra[ratio], 99.5):.2f}, {np.mean(g('r_apo')[ratio] > 7):.3f}", flush=True)


if __name__ == "__main__":
    main()
