"""Why do the Auriga kinematics prefer a weak bar? Controlled-variable scans in bar_frac. (user, 2026-11-30)

In the G < 16 re-run with the rebuilt trial families (verified by orbit replay, check_g16_rerun_used_fixed_families.py),
six of seven Auriga posteriors put bar_frac at 0.58-0.71 (truth 1), and the recovered A2/A0 peak 20-36% low; the
N-body snapshots sit at 0.76-1.25. Here the posterior is set aside: the stars are integrated at FIXED
(|Omega_b| = truth, phi_b = 27 deg, S = 1) for a set of bar_frac values, and each library is scored against the data
exactly as the pipeline does (scheme B, 1 Gyr, accuracy 1e-5, 50 Myr cadence, t >= 0.25 Gyr). Where chi2(bar_frac) has
its minimum, and which kinematic moments pull it there, is recorded for "arms" that change ONE thing at a time:

  observed      the run's own data: G < 16 mock, 12.5% distance error, selection; sfratio scoring (K = 10)
  noerror       the same 36k stars at their TRUE positions and velocities (no distance error), same selection;
                sfratio scoring with sigma_DM = 0 and the data's true (l, b, d, R)
  perfect       no distance error and no selection: 36,000 star particles drawn uniformly from the galaxy with
                R < 8 kpc, |z| < 3 kpc (as Test 1); scored without selection (library_fit, the "asis" variant)
  steady        the 'perfect' stars first integrated for --mix-gyr in the TRUE potential (bar_frac = S = 1, truth
                Omega, bar at 27 deg), and their final phase space taken as the data: a steady state of the trial
                family by construction, with the galaxy's own potential and star distribution. Scored as 'perfect'.

Reading: if 'steady' has its minimum at bar_frac = 1 while 'perfect' does not, the pipeline is unbiased and the
galaxy's real kinematics are not a steady state of its own (rigidly rotating) potential; if 'perfect' already sits at
1 and only 'observed' does not, the observational effects do it ('noerror' then separates distance error from selection).
Per point: chi2 and N_data (scheme B, joint covariance), and chi2 per moment (<v_R> m2,4; <v_phi> m0,2,4; sigma_R^2 m2,4;
sigma_phi^2 m2,4; each with its own covariance block, an apportioning approximation) for R < 3 and 3-6 kpc.

Usage: python bar_strength_bias_experiments.py --galaxy au17 --arms observed perfect steady [--fracs 0.4 0.6 0.8 1 1.25]
       [--pot-suffix _softened_test]   (another trial family: mock/<galaxy>_potential<suffix>)
Output: results/bar_strength_bias/<galaxy>_<arm>.npz (libraries, data, covariance) and
        results/bar_strength_bias/<galaxy>_<arm>.csv (chi2 per bar_frac, total and per moment)
"""
import argparse
import json
import time

import numpy as np
import pandas as pd
import h5py
import agama

from common import MOCK_DIR, RESULTS_DIR, BAR_ANGLE_DEG
import galaxies
import steady_state_likelihood as ssl
import test1_nbody_qmc_focused_fourier_stars as fs
import test1_nbody_qmc as old
from rescore_empirical_selection import library_fit_empirical

B = "fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024"
OUT = RESULTS_DIR / "bar_strength_bias"
FIELDS = {0: "vR_m24", 1: "vphi_m024", 3: "sigR2_m24", 4: "sigphi2_m24"}
N_PERFECT = 36000


def short(g):
    return "t7" if g == "nbody" else g.replace("nbody_", "")


def truth_omega(g):
    """The truth the posteriors were judged against (summarise_test2_g16_rerun.py: fd for N-body, omega_truth Auriga)."""
    s = pd.read_csv(RESULTS_DIR / "test2_g16_axifix_summary.csv")
    return float(s[(s.galaxy == short(g)) & (s.grid == "default")].truth.iloc[0])


def per_field(cd, cl, cov, valid):
    n_ring, spec = fs.SCHEMES[B]
    out = {}
    for f, terms in spec.items():
        idx = [f * fs.NK + k for k in terms]
        hart = (fs.N_BOOT - len(idx) - 2) / (fs.N_BOOT - 1)
        for lab, rings in (("R0to3", range(0, 10)), ("R3to6", range(10, n_ring))):
            tot = 0.0
            for r in rings:
                for z in range(fs.NL):
                    i = r * fs.NL + z
                    if valid[i]:
                        d = (cd[i] - cl[i]).reshape(-1)[idx]
                        tot += hart * float(d @ np.linalg.solve(cov[i][np.ix_(idx, idx)], d))
            out[f"chi2_{FIELDS[f]}_{lab}"] = tot
    return out


def data_for_arm(g, arm, mix_gyr, om_true, tag=""):
    """Phase space of the data stars in the MW frame (bar at 27 deg), and the (l, b, d, R) table for sfratio."""
    if arm in ("observed", "noerror"):
        mock = MOCK_DIR / f"{g}_mock_selection_g16_sigmaDM0.271_N36k.hdf5"
        with h5py.File(mock, "r") as f:
            suf = "" if arm == "observed" else "_true"
            w = np.column_stack([f[k + suf][:].astype(np.float64) for k in ("x", "y", "z", "vx", "vy", "vz")])
            d = f["d"][:] if arm == "observed" else f["d_true"][:]
            dat = (f["l"][:], f["b"][:], d, np.hypot(w[:, 0], w[:, 1]))
            sig = float(f.attrs["sigma_DM"]) if arm == "observed" else 0.0
        return w, dat, sig
    with h5py.File(galaxies.galaxy(g)["stars"], "r") as f:
        x, y, z = f["x"][:], f["y"][:], f["z"][:]
        inside = np.flatnonzero((np.hypot(x, y) < ssl.R_SEL) & (np.abs(z) < 3.0))
        idx = np.sort(np.random.default_rng(2033).choice(inside, N_PERFECT, replace=False))
        w = np.column_stack([f[k][:][idx].astype(np.float64) for k in ("x", "y", "z", "vx", "vy", "vz")])
    if arm == "steady":
        cache = OUT / f"{g}_steady_data_mix{mix_gyr:g}Gyr{tag}.npy"
        if cache.exists():
            w = np.load(cache)
        else:
            t0 = time.time()
            pot = ssl.bar_aligned_potential(1.0, 1.0, g)
            ic = ssl.rotate_z(w, np.radians(BAR_ANGLE_DEG))           # MW frame -> bar frame
            orbs = agama.orbit(potential=pot, ic=ic, time=mix_gyr / ssl.TIME_UNIT_GYR, trajsize=2,
                               Omega=-abs(om_true), accuracy=old.ACCURACY, **ssl.ORBIT_KW)
            fin = np.stack([o[-1] for o in orbs[:, 1]]).astype(np.float64)
            w = ssl.rotate_z(fin, -np.radians(BAR_ANGLE_DEG))         # back to the MW frame
            w = w[(np.hypot(w[:, 0], w[:, 1]) < ssl.R_SEL) & (np.abs(w[:, 2]) < 3.0)]
            np.save(cache, w)
            print(f"  steady-state data: {mix_gyr:g} Gyr in the true potential, {len(w):,} stars kept "
                  f"({time.time() - t0:.0f} s)", flush=True)
    return w, None, 0.0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--galaxy", required=True)
    ap.add_argument("--arms", nargs="+", default=["observed", "perfect", "steady", "noerror"])
    ap.add_argument("--fracs", type=float, nargs="+", default=[0.4, 0.6, 0.8, 1.0, 1.25])
    ap.add_argument("--mix-gyr", type=float, default=2.0)
    ap.add_argument("--pot-suffix", default="", help="use mock/<galaxy>_potential<suffix> as the trial family "
                    "(e.g. _softened_test); outputs get the suffix too")
    args = ap.parse_args()
    agama.setUnits(mass=1, length=1, velocity=1)
    OUT.mkdir(exist_ok=True)
    ssl.ACCURACY = old.ACCURACY
    g, om = args.galaxy, truth_omega(args.galaxy)
    tag = args.pot_suffix
    if tag:
        galaxies.galaxy(g)
        galaxies.GALAXIES[g]["pot_dir"] = MOCK_DIR / f"{galaxies.GALAXIES[g]['pot_dir'].name}{tag}"
        ssl._CACHE.pop(g, None)
        print(f"trial family from {galaxies.GALAXIES[g]['pot_dir']}", flush=True)
    print(f"{g}: truth |Omega_b| {om:.2f}, phi_b {BAR_ANGLE_DEG}, S 1; bar_frac {args.fracs}", flush=True)
    for arm in args.arms:
        csv = OUT / f"{g}_{arm}{tag}.csv"
        done = pd.read_csv(csv) if csv.exists() else pd.DataFrame()
        w, dat, sig = data_for_arm(g, arm, args.mix_gyr, om, tag)
        boot = np.random.default_rng(fs.SEED).multinomial(len(w), np.full(len(w), 1 / len(w)),
                                                          size=fs.N_BOOT).astype(float)
        cd, cov, _, ok = fs.data_fit(w, BAR_ANGLE_DEG, boot)
        ic = ssl.rotate_z(w, np.radians(BAR_ANGLE_DEG))
        rows, libs = list(done.to_dict("records")), {}
        npz = OUT / f"{g}_{arm}{tag}.npz"
        if npz.exists():
            z = np.load(npz)
            libs = {float(k): v for k, v in zip(z["fracs"], z["coef_lib"])}
        for fr in args.fracs:
            if len(done) and np.any(np.isclose(done.bar_frac, fr)):
                continue
            t0 = time.time()
            _, traj = ssl.integrate(ssl.bar_aligned_potential(fr, 1.0, g), ic, -abs(om))
            traj = np.ascontiguousarray(traj[:, ::2])                  # 50 Myr, as the searches
            t1 = time.time()
            if dat is None:
                cl = fs.library_fit(traj, ssl.times_for_traj(traj), ok)
            else:
                cl, _ = library_fit_empirical(traj, float(BAR_ANGLE_DEG), sig, dat, ok)
            valid = ok & np.all(np.isfinite(cd), axis=(1, 2)) & np.all(np.isfinite(cl), axis=(1, 2))
            x2, nd = fs.scheme_chi2(cd, cl, cov, valid, fs.SCHEMES[B])
            r = dict(galaxy=g, arm=arm, bar_frac=fr, Omega_abs=om, phi_b=BAR_ANGLE_DEG, S=1.0, chi2=x2, ndata=nd,
                     n_stars=len(w), sigma_DM=sig, **per_field(cd, cl, cov, valid))
            rows.append(r)
            libs[fr] = cl
            print(f"  {arm:8s} bar_frac {fr:4.2f}: chi2 {x2:8.1f}  N {nd}  chi2/N {x2 / nd:.3f}  "
                  f"(integrate {t1 - t0:.0f} s, score {time.time() - t1:.0f} s)", flush=True)
            pd.DataFrame(rows).sort_values("bar_frac").to_csv(csv, index=False)
            fr_sorted = sorted(libs)
            np.savez(npz, fracs=np.array(fr_sorted), coef_lib=np.array([libs[k] for k in fr_sorted]), coef_data=cd,
                     cov_data=cov, ok=ok)
        t = pd.read_csv(csv).sort_values("bar_frac")
        k = int(t.chi2.idxmin())
        print(f"  {arm}: chi2 - min: " + " ".join(f"{a:.2f}:{c - t.chi2.min():.1f}" for a, c in zip(t.bar_frac, t.chi2))
              + f"   minimum at bar_frac {t.bar_frac[k]:.2f}", flush=True)


if __name__ == "__main__":
    main()
