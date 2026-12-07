"""Does the test-particle bar (McMillan17 + Dehnen bar, Omega_b 33) reproduce the <v_r> pattern of the metal-poor Gaia DR4 stars near the Sun
in E - L_z? (user, 2026-12-07; follows test_particle_bar_resonances_mcmillan17.py and plot_gaia_dr4_solar_neighbourhood_energy_angular_momentum
_resonances.py)

Boxes (chosen BY EYE from those two figures, energies in the McMillan17 potential, 10^3 km^2/s^2):
  A "blue":  0 < L_z < 600,    -180 < E < -160
  B "red":   900 < L_z < 1600, -168 < E < -152
Mean v_r (spherical) and its standard error in each box, and B - A, for: test-particle halo tracers with the bar, the same without the bar
(control), and Gaia DR4 stars with [M/H] < -1 within 1.5 kpc, |z| < 1 kpc. The test-particle samples are stacked snapshots, so their errors
(sd / sqrt N) are underestimated by the snapshot correlation; the control gives the empirical noise. Also printed: the disc tracers' <v_r>
rms per E-L_z bin with and without the bar (the plot stage printed only the all-tracer control).
Run: python scripts/compare_halo_vr_patches_test_particles_vs_gaia_dr4.py
"""
import os

import agama
import numpy as np

from test_particle_bar_resonances_mcmillan17 import STACKED, POT_FILE

agama.setUnits(length=1, velocity=1, mass=1)
LOCAL = os.path.expanduser("~/mira_dr4_runs/gaia_dr4_rv_plx5/local_hunter24.npz")
BOXES = {"A blue (0<Lz<600, -180<E<-160)": (0, 600, -180e3, -160e3), "B red (900<Lz<1600, -168<E<-152)": (900, 1600, -168e3, -152e3)}


def box_stats(E, L, vr, lab):
    out = {}
    for name, (l0, l1, e0, e1) in BOXES.items():
        m = (L > l0) & (L < l1) & (E > e0) & (E < e1)
        out[name] = (vr[m].mean(), vr[m].std() / np.sqrt(m.sum()), int(m.sum()))
    (ma, sa, na), (mb, sb, nb) = out.values()
    print(f"  {lab}: " + "; ".join(f"{k}: <v_r> {v[0]:+.1f} +- {v[1]:.1f} [N {v[2]:,}]" for k, v in out.items())
          + f"; B - A = {mb - ma:+.1f} +- {np.hypot(sa, sb):.1f} km/s")


def rms_map(E, L, vr, dl=25, de=0.5e3, nmin=10):
    eL, eE = np.arange(-2900, 3300 + dl, dl), np.arange(-220e3, -120e3 + de, de)
    n = np.histogram2d(L, E, bins=[eL, eE])[0]
    s = np.histogram2d(L, E, bins=[eL, eE], weights=vr)[0]
    with np.errstate(invalid="ignore", divide="ignore"):
        mv = np.where(n >= nmin, s / n, np.nan)
    f = np.isfinite(mv)
    return np.sqrt(np.sum(n[f] * mv[f] ** 2) / n[f].sum()), 100 * np.mean(np.abs(mv[f]) > 5)


def main():
    st = np.load(STACKED)
    print("halo <v_r> in the two boxes (v_r spherical, km/s):")
    for case in ["bar", "control"]:
        a = st[case].astype(float)
        h = a[:, 3] == 1
        box_stats(a[h, 0], a[h, 1], a[h, 2], f"test particles, halo, {case}")
    f = np.load(LOCAL, allow_pickle=True)
    cols = list(f["cols"])
    d = f["disc"]
    mp = d[:, cols.index("mh")] < -1
    d = d[mp]
    xyz, v = d[:, :3].astype(float), d[:, 3:6].astype(float)
    E = 0.5 * np.sum(v ** 2, 1) + agama.Potential(POT_FILE).potential(xyz)
    vr = np.sum(xyz * v, 1) / np.linalg.norm(xyz, axis=1)
    box_stats(E, d[:, cols.index("Lz")].astype(float), vr, f"Gaia DR4, [M/H] < -1, d < 1.5 kpc ({len(d):,} stars)")
    print("disc tracers, <v_r> per 25 kpc km/s x 0.5e3 bin (>= 10 samples): sample-weighted rms, % of bins with |<v_r>| > 5 km/s:")
    for case in ["bar", "control"]:
        a = st[case].astype(float)
        dd = a[:, 3] == 0
        r, p = rms_map(a[dd, 0], a[dd, 1], a[dd, 2])
        print(f"  {case}: {r:.1f} km/s, {p:.1f}%")


if __name__ == "__main__":
    main()
