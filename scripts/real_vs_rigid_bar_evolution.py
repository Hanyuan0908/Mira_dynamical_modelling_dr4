"""Is an N-body snapshot a steady state of its own RIGIDLY rotating potential? Real against rigid evolution. (2026-11-30)

bar_strength_bias_experiments.py showed for au17 that the pipeline recovers bar_frac = 1 when the data are a steady state
of the trial potential, but prefers bar_frac ~ 0.8 on the galaxy's real stars, even without distance errors or
selection; the m = 2,4 structure of the velocity dispersions at 3-6 kpc drives it. Here the two evolutions are put
side by side for an N-body snapshot at time T, where the simulation's own future is on the drive:
  real   the simulation's snapshots T, T + 0.125, ..., T + 1.0 (model units, 0.122 Gyr apart), each centred,
         spun to L_z < 0 and turned so that its bar lies at -27 deg (prepare_nbody_mwframe.py's recipe), and
         Fourier-fitted exactly like the data (fs.data_fit at 27 deg) using every disc + bulge particle;
  rigid  N_RIGID particles of the T snapshot (R < 10, |z| < 4 kpc) integrated for 1 Gyr in the trial potential at
         bar_frac = S = 1 rotating rigidly at the truth Omega_b (what the library assumes), each 125-Myr snapshot
         turned back to the MW frame and fitted the same way.
Recorded per time and ring (|z| < 1): the m = 2 amplitude sqrt(cos2^2 + sin2^2) of <v_R>, sigma_R^2 and sigma_phi^2,
and the m = 0 of sigma_R^2. The rigid run's t = 0 is its own subsample, so its sampling noise is the same at every
time; compare each curve with its own t = 0.

Usage: python real_vs_rigid_bar_evolution.py --times 2 7
Output: results/real_vs_rigid_bar_evolution_t<T>.npz; figures/bar_strength_bias/real_vs_rigid_kinematic_quadrupoles.png
"""
import argparse
import time

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import auriga as au
import nbody
import steady_state_likelihood as ssl
import test1_nbody_qmc_focused_fourier_stars as fs
import test1_nbody_qmc as old
from common import RESULTS_DIR, BAR_ANGLE_DEG, MOCK_DIR, set_style, savefig, INK, INK_2, BLUE_RAMP, ACCENT
from galaxies import nbody_name
from prepare_au18_mwframe import shrinking_sphere, measure_bar, R_DISC

N_RIGID = 60000
FIELDS = {"vR_m2": (0, None), "sigR2_m2": (3, None), "sigphi2_m2": (4, None), "sigR2_m0": (3, 0)}
ZONES = {"R0to3": (0.0, 3.0), "R3to6": (3.0, 6.0)}


def to_mw_frame(t_model):
    d = nbody.read_nemo(nbody.snapshot(t_model), tags=("Mass", "Position", "Velocity"))
    comp = nbody.components(d["Mass"])
    st = comp < 2
    pos, vel = d["Position"][st].astype(np.float64), d["Velocity"][st].astype(np.float64)
    m = d["Mass"][st].astype(np.float64)
    c = shrinking_sphere(pos, m, radii=(20, 10, 5, 3, 2, 1, 0.5))
    pos -= c
    s = np.linalg.norm(pos, axis=1) < R_DISC
    vel -= np.average(vel[s], axis=0, weights=m[s])
    L = np.sum(m[s, None] * np.cross(pos[s], vel[s]), axis=0)
    R1 = au.rotation_to(L, np.array([0.0, 0.0, -1.0]))
    x1 = pos @ R1.T
    bar = measure_bar(x1[:, 0], x1[:, 1], x1[:, 2], m)
    Rt = au.rotation_z(np.radians(-BAR_ANGLE_DEG) - bar["phase_bar"]) @ R1
    return np.column_stack([pos @ Rt.T, vel @ Rt.T]), bar["A2_max"]


def summary(w):
    """Per-zone mean over rings of the fitted coefficient amplitudes, |z| < 1 layer."""
    w = w[(np.hypot(w[:, 0], w[:, 1]) < 8) & (np.abs(w[:, 2]) < 3)]
    cd = fs.data_fit(w, BAR_ANGLE_DEG, np.ones((2, len(w))))[0]          # (NB, 6, 5); covariance not needed
    rmid = 0.5 * (fs.RING_EDGES[:-1] + fs.RING_EDGES[1:])
    out = {}
    for name, (f, term) in FIELDS.items():
        amp = np.array([cd[r * fs.NL, f, 0] if term == 0 else np.hypot(cd[r * fs.NL, f, 1], cd[r * fs.NL, f, 2])
                        for r in range(fs.NR)])
        for z, (lo, hi) in ZONES.items():
            k = (rmid >= lo) & (rmid < hi)
            out[f"{name}_{z}"] = float(np.nanmean(amp[k]))
    out["profile_sigR2_m2"] = np.array([np.hypot(cd[r * fs.NL, 3, 1], cd[r * fs.NL, 3, 2]) for r in range(fs.NR)])
    return out


def run(T):
    g = nbody_name(T)
    om = float(pd.read_csv(MOCK_DIR / "Nbody" / "bar_strength_and_pattern_speed.csv")
               .drop_duplicates("snap_time").set_index("snap_time").pattern_speed_fd.loc[T])
    rows = []
    w0 = None
    for k in range(9):
        t = T + 0.125 * k
        t0 = time.time()
        w, a2 = to_mw_frame(t)
        if k == 0:
            w0 = w
        s = summary(w)
        rows.append(dict(kind="real", dt_gyr=0.125 * k * nbody.TIME_UNIT_GYR, A2_max=a2, **s))
        print(f"  real  t = {t:6.3f}: sigma_R^2 m2 (3-6 kpc) {s['sigR2_m2_R3to6']:7.1f}  sigma_phi^2 m2 {s['sigphi2_m2_R3to6']:7.1f}  "
              f"<v_R> m2 (0-3) {s['vR_m2_R0to3']:5.1f}  A2_max {a2:.3f}  ({time.time() - t0:.0f} s)", flush=True)
    R, z = np.hypot(w0[:, 0], w0[:, 1]), w0[:, 2]
    pick = np.random.default_rng(5).choice(np.flatnonzero((R < 10) & (np.abs(z) < 4)), N_RIGID, replace=False)
    ic = ssl.rotate_z(w0[pick], np.radians(BAR_ANGLE_DEG))
    t0 = time.time()
    ssl.ACCURACY = old.ACCURACY
    times, traj = ssl.integrate(ssl.bar_aligned_potential(1.0, 1.0, g), ic, -abs(om))
    print(f"  rigid integration of {N_RIGID:,} particles at Omega {om:.2f}: {time.time() - t0:.0f} s", flush=True)
    for k in range(0, traj.shape[1], 5):
        s = summary(ssl.rotate_z(traj[:, k].astype(np.float64), -np.radians(BAR_ANGLE_DEG)))
        rows.append(dict(kind="rigid", dt_gyr=float(times[k]), A2_max=np.nan, **s))
        print(f"  rigid t+{times[k]:.3f} Gyr: sigma_R^2 m2 (3-6 kpc) {s['sigR2_m2_R3to6']:7.1f}  sigma_phi^2 m2 "
              f"{s['sigphi2_m2_R3to6']:7.1f}  <v_R> m2 (0-3) {s['vR_m2_R0to3']:5.1f}", flush=True)
    prof = np.array([r.pop("profile_sigR2_m2") for r in rows])
    t = pd.DataFrame(rows)
    np.savez(RESULTS_DIR / f"real_vs_rigid_bar_evolution_t{T:g}.npz", table=t.to_records(index=False),
             profile_sigR2_m2=prof, ring_edges=fs.RING_EDGES, omega=om)
    t.to_csv(RESULTS_DIR / f"real_vs_rigid_bar_evolution_t{T:g}.csv", index=False)
    return t


def plot(Ts):
    set_style()
    cols = [("sigR2_m2_R3to6", r"$\sigma_R^2$ m=2, 3–6 kpc"), ("sigphi2_m2_R3to6", r"$\sigma_\phi^2$ m=2, 3–6 kpc"),
            ("vR_m2_R0to3", r"$\langle v_R\rangle$ m=2, 0–3 kpc"), ("sigR2_m0_R3to6", r"$\sigma_R^2$ m=0, 3–6 kpc")]
    fig, AX = plt.subplots(len(Ts), len(cols), figsize=(3.6 * len(cols), 3.0 * len(Ts)), squeeze=False)
    for i, T in enumerate(Ts):
        t = pd.read_csv(RESULTS_DIR / f"real_vs_rigid_bar_evolution_t{T:g}.csv")
        for j, (c, lab) in enumerate(cols):
            ax = AX[i][j]
            for kind, col, mk, name in (("real", INK, "o", "simulation's own evolution"),
                                        ("rigid", BLUE_RAMP[5], "s", "same stars, rigidly rotating potential")):
                s = t[t.kind == kind]
                ax.plot(s.dt_gyr, s[c] / s[c].iloc[0], marker=mk, color=col, lw=1.6, ms=4, label=name)
            ax.axhline(1, color=INK_2, lw=0.6, ls=":")
            ax.axvspan(0.25, 1.0, color="#f0efec", lw=0, zorder=0)
            ax.set_title(f"t = {T:g}: {lab}", fontsize=9.5, color=INK)
            ax.set_xlabel("time after the snapshot [Gyr]")
            if j == 0:
                ax.set_ylabel("relative to the snapshot")
            if i == 0 and j == 0:
                ax.legend(frameon=False, fontsize=7.5)
    fig.suptitle("Kinematic m = 2 structure after the snapshot: real N-body evolution vs the same stars in the rigidly "
                 "rotating potential (grey: the window the library averages)", fontsize=11, color=INK)
    fig.tight_layout()
    savefig(fig, "bar_strength_bias/real_vs_rigid_kinematic_quadrupoles")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--times", type=float, nargs="+", default=[2.0, 7.0])
    ap.add_argument("--plot-only", action="store_true")
    args = ap.parse_args()
    if not args.plot_only:
        for T in args.times:
            print(f"t = {T:g}", flush=True)
            run(T)
    plot(args.times)


if __name__ == "__main__":
    main()
