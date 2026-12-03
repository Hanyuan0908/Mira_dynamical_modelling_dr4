"""Before the full DR4 Mira library run: are the Galaxy's rotation and the bar's rotation (and the bar angle) the right
way round? (user, 2026-12-03: "be careful not to confuse the galactic and bar rotation direction in the integration").

Data: mock/gaia_dr4_mira_observed_R8.hdf5 (make_dr4_mira_data.py). Trial potential: the Sormani+22 family (`sormani22`,
exported with the bar along +x). Pipeline convention (test2b_qmc_distance_error_run.py):
  - the stars are turned by +phi_b (counterclockwise, ssl.rotate_z) so that the bar, whose near end is at l > 0 (bar
    axis at -phi_b in this frame), lies along x;
  - they are integrated in a frame rotating at Omega = -|Omega_b| (clockwise, the sense of the disc, L_z < 0).
At one point (|Omega_b| 35, phi_b 27 deg, S 1, bar_frac 1) four configurations are integrated (1 Gyr, 50 Myr kept) and
scored exactly as the pipeline (data Fourier fit at 27 deg with the 300-bootstrap covariance; library sfratio with K = 10
distance draws, rotated to the data frame; scheme B; default grid):
  A  pipeline convention                     ic = rotate(+27), Omega = -35
  B  bar rotating the wrong way              ic = rotate(+27), Omega = +35
  C  bar at the mirrored angle (-27 deg)     ic = rotate(-27), Omega = -35   (phi_b = -27 throughout)
  D  no bar (reference)                      bar_frac = 1e-4, otherwise A
Also from the data alone: the disc's sense of rotation, and the near side of the bar (median distance of inner-Galaxy
stars at l > 0 vs l < 0). Expectation if the conventions are right: chi2(A) far below B and C.
Usage: python check_dr4_mira_rotation_directions.py  ->  results/dr4_mira_rotation_direction_check_<mock stem>.csv
(the first run, on the Sanders 2023 MW-relation sample, wrote results/dr4_mira_rotation_direction_check.csv)
"""
import time

import numpy as np
import pandas as pd
import h5py

from common import MOCK_DIR, RESULTS_DIR, BAR_ANGLE_DEG
import steady_state_likelihood as ssl
import test1_nbody_qmc_focused_fourier_stars as fs
import test1_nbody_qmc as old
from rescore_empirical_selection import data_lbdR, library_fit_empirical

B = "fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024"
MOCK = MOCK_DIR / "gaia_dr4_mira_lmcw0686_observed_R8.hdf5"   # LMC Wesenheit-0.686 distances (2026-12-03, night)
OM, S, F = 35.0, 1.0, 1.0
CONFIGS = [("A: pipeline convention", +27.0, -OM, F), ("B: bar rotating the wrong way", +27.0, +OM, F),
           ("C: bar at the mirrored angle", -27.0, -OM, F), ("D: no bar (reference)", +27.0, -OM, 1e-4)]


def vr_m2(coef, edges, nl):
    """Median <v_R> m=2 amplitude and phase over first-layer blocks with 1 < R < 4 kpc."""
    rc = 0.5 * (edges[:-1] + edges[1:])
    c = [coef[i, 0, 1] + 1j * coef[i, 0, 2] for i in range(len(coef))
         if i % nl == 0 and 1 < rc[i // nl] < 4 and np.all(np.isfinite(coef[i, 0, 1:3]))]
    c = np.array(c)
    return float(np.median(np.abs(c))), float(np.degrees(np.angle(np.mean(c / np.abs(c)))) / 2)


def main():
    with h5py.File(MOCK, "r") as f:
        w = np.column_stack([f[k][:] for k in ("x", "y", "z", "vx", "vy", "vz")])
        l, b, d = f["l"][:], f["b"][:], f["d"][:]
        sigma_dm = float(f.attrs["sigma_DM"])
    R = np.hypot(w[:, 0], w[:, 1]); Lz = w[:, 0] * w[:, 4] - w[:, 1] * w[:, 3]
    disc = (R > 4) & (R < 8) & (np.abs(w[:, 2]) < 1)
    print(f"{MOCK.name}: {len(w):,} stars, sigma_DM {sigma_dm:.4f}")
    print(f"disc (4 < R < 8, |z| < 1): L_z < 0 for {100 * np.mean(Lz[disc] < 0):.1f}% -> clockwise, the pipeline's sense")
    lw = np.where(l > 180, l - 360, l)
    inner = (np.abs(lw) > 4) & (np.abs(lw) < 10) & (np.abs(b) > 2) & (np.abs(b) < 6) & (R < 3)
    dpos, dneg = np.median(d[inner & (lw > 0)]), np.median(d[inner & (lw < 0)])
    print(f"inner Galaxy (R < 3, 4 < |l| < 10, 2 < |b| < 6): median distance {dpos:.2f} kpc at l > 0 ({(inner & (lw > 0)).sum()}) "
          f"vs {dneg:.2f} kpc at l < 0 ({(inner & (lw < 0)).sum()}) -> near end at l {'> 0 (as assumed)' if dpos < dneg else '< 0 (NOT as assumed!)'}")
    dat = data_lbdR(MOCK)
    boot = np.random.default_rng(fs.SEED).multinomial(len(w), np.full(len(w), 1 / len(w)), size=fs.N_BOOT).astype(float)
    ssl.ACCURACY = old.ACCURACY
    fs.set_grid()
    cd0, cov0, _, ok = fs.data_fit(w, BAR_ANGLE_DEG, boot)
    cd = cd0.reshape(fs.NB, 6, fs.NK)
    a_d, ph_d = vr_m2(cd, fs.RING_EDGES, fs.NL)
    print(f"data <v_R> m=2 at 1-4 kpc (bar frame at 27 deg): amplitude {a_d:.1f} km/s, phase {ph_d:+.1f} deg")
    rows = []
    for lab, phi, om, f in CONFIGS:
        t0 = time.time()
        pot = ssl.bar_aligned_potential(f, S, "sormani22")
        _, traj = ssl.integrate(pot, ssl.rotate_z(w, np.radians(phi)), om)
        traj = np.ascontiguousarray(traj[:, ::2])
        t1 = time.time()
        cl, _ = library_fit_empirical(traj, phi, sigma_dm, dat, ok)
        cl = (cl.reshape(fs.NB, -1) @ fs.rotation(BAR_ANGLE_DEG - phi).T).reshape(fs.NB, 6, fs.NK)
        valid = ok & np.all(np.isfinite(cd), axis=(1, 2)) & np.all(np.isfinite(cl), axis=(1, 2))
        x2, nd = fs.scheme_chi2(cd, cl, cov0, valid, fs.SCHEMES[B])
        a, ph = vr_m2(cl, fs.RING_EDGES, fs.NL)
        rows.append(dict(config=lab, phi_b=phi, Omega=om, bar_frac=f, chi2=x2, ndata=nd, vR_m2_amp=a, vR_m2_phase=ph,
                         t_integrate_s=t1 - t0, t_score_s=time.time() - t1))
        print(f"  {lab:32s} chi2 {x2:8.1f} (N {nd}, chi2/N {x2 / nd:.2f}) | library <v_R> m=2 {a:5.1f} km/s at {ph:+6.1f} deg "
              f"| integrate {t1 - t0:.0f} s, score {time.time() - t1:.0f} s", flush=True)
    df = pd.DataFrame(rows)
    df["dchi2_vs_A"] = df.chi2 - df.chi2.iloc[0]
    df.to_csv(RESULTS_DIR / f"dr4_mira_rotation_direction_check_{MOCK.stem}.csv", index=False)
    print(df[["config", "chi2", "dchi2_vs_A", "vR_m2_amp", "vR_m2_phase"]].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
