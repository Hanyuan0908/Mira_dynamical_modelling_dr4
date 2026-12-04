"""Four-fold symmetrised library for the likelihood and the emulator (user, 2026-12-04: "apply the symmetry to the library
when evaluating the logL and emulator, e.g. the four-fold symmetry in the Schwarzschild modelling paper of Zhang et al.
2026. No need for extra integration, or save new data").

Why: in the best-fit DR4 library (plot_library_density_best_fit_dr4.py) the stars near corotation (R 6-7 kpc) drift only
~34 deg relative to the bar over the library snapshots, so the time-stacked library keeps the observed sample's footprint
(an excess on the Sun's side) instead of a steady state with the bar's symmetry.

What: the trial potentials are bisymmetric in the bar frame (the Sormani+22 family is triaxial about x), and the equations
of motion in the rotating frame are invariant under
   R_pi : (x, y, z, vx, vy, vz) -> (-x, -y, z, -vx, -vy,  vz)    rotation by 180 deg
   M_y  : (x, y, z, vx, vy, vz) -> ( x, -y, z, -vx,  vy, -vz)    mirror in y with time reversal
   M_x  : (x, y, z, vx, vy, vz) -> (-x,  y, z,  vx, -vy, -vz)    mirror in x with time reversal (= R_pi M_y)
(checked against the rotating-frame equations; the same map holds for rotating-frame and for inertial velocity
components; L_z keeps its sign; a time-reversed image traverses the mirrored path backwards, so as a set of stacked
snapshots it is just the mirrored samples). Every saved sample gets its three images and the four images of a star form
ONE symmetrised orbit (4 x 15 samples): its selection normalisation tau is the mean S over all four, as for symmetrised
orbits in a Schwarzschild model. Everything else is the pipeline unchanged: each sample observed from the Sun with K = 10
distance-error draws, sfratio selection against the data's (l, b, d, R), data fitted at 27 deg with the 300-bootstrap
covariance and rotated to the trial phi_b (as rescore_empirical_selection.py), scheme B. The data are NOT symmetrised.
The grid-independent part (observation, selection weights) is done once per design point, then the library is fitted
on every requested grid.

Modes:
  (default)        score the design points of --run (workers: --stride/--offset); one small npz per point,
                   RUNS_DIR/<run>/sym4[_<tag>]_<idx>.npz (chi2 and N_data per grid only)
  --merge          write chi2_<B>_sfratio<grid>_sym4[_<tag>] (+ ndata_) into results/<run>[_<tag>]_sym4/evals.csv, a
                   results directory of its own (design columns from the run's evals.csv, run_meta.json and
                   design_box.json copied), so the plain results and posteriors are never overwritten
  --jitter CASE    T1: the 41 jitter trajectories of chi2_jitter_per_grid.py --case CASE scored the same way
                   -> results/chi2_jitter_per_grid_<CASE>_sym4[_<tag>].csv
  --check IDX      one design point: symmetrised vs plain chi2 per grid, time and peak memory
Usage: python rescore_symmetrized.py --run gaia_dr4_mira_lmcw0686_sormani22 --grids 0.3,2,2,geo20 0.3,2,2,none \
          [--keep results/dr4_mira_masks/..._logp_le_2p6.npy --keep-tag logp_le_2p6] [--stride N --offset k | --merge |
          --jitter dr4_mira_lmcw_s22 | --check 553]
"""
import argparse
import json
import os
import re
import resource
import time
from pathlib import Path

import numpy as np
import pandas as pd
import h5py

from common import ROOT, MOCK_DIR, RUNS_DIR, RESULTS_DIR, BAR_ANGLE_DEG
import steady_state_likelihood as ssl
import test1_nbody_qmc_focused_fourier_stars as fs
import test1_nbody_qmc as old
import selection
from test2b_qmc_distance_error_run import load_design, claim
from test1_nbody_qmc_focused_fourier_stars import rotation
from rescore_empirical_selection import data_lbdR, NSIDE
from chi2_jitter_small_perturbations import RANDOM_WIDTH
from scan_omega_at_fixed_bar import CASES

B = "fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024"
IMAGES = np.array([[1, 1, 1, 1, 1, 1], [-1, -1, 1, -1, -1, 1], [1, -1, 1, -1, 1, -1], [-1, 1, 1, 1, -1, -1]], np.float32)


def symmetrise(traj):
    """(n, n_snap, 6) -> (n, 4 n_snap, 6): the identity, R_pi, M_y and M_x images, one symmetrised orbit per star."""
    return np.concatenate([traj * s for s in IMAGES], axis=1)


def library_fit(traj, phi_deg, sigma_dm, dat, grids, sym=True, n_draw=10, seed=11, dbin=1.0):
    """Library coefficients on every grid {tag: (set_grid args, ok)}; sfratio, K draws, as library_fit_empirical."""
    times = ssl.times_for_traj(traj)
    R0 = np.hypot(traj[:, 1:, 0], traj[:, 1:, 1])                       # R is invariant under the images
    tau0 = np.clip(np.mean(R0 < ssl.R_SEL, axis=1), 1.0 / (traj.shape[1] - 1), 1.0)
    tr, tm = (symmetrise(traj), np.tile(times, len(IMAGES))) if sym else (traj, times)
    K, n = max(1, n_draw), traj.shape[0]
    obs_bar, lbdR, nk = selection.observed_library(tr, tm, phi_deg, sigma_dm, seed=seed, n_draw=K)
    del tr
    w0 = np.tile(np.repeat(1.0 / tau0, nk), K) / K
    tab = selection.ratio_tables(dat, lbdR, w0, nside=NSIDE, d_bin=dbin)
    Se = selection.evaluate_ratio(tab, *lbdR)
    del lbdR, w0
    tau = np.clip(Se.reshape(K, n, nk).mean(axis=(0, 2)), selection.TAU_FLOOR, None)
    wt = Se * np.tile(np.repeat(1.0 / tau, nk), K) / K
    del Se
    out = {}
    for tag, (gargs, ok) in grids.items():
        fs.set_grid(*gargs)
        b, X, v, m = fs.prepare(obs_bar)
        out[tag] = fs.fit(b, X, v, wt[m], ok, leverage=False)
        del b, X, v, m
    fs.set_grid()
    return out


def score(cl, D, phi_deg):
    """chi2, N_data of scheme B with the data rotated to the trial frame (as rescore_empirical_selection.py); scheme_chi2
    reads the grid from the module state, so the grid is set here and reset afterwards."""
    fs.set_grid(*D["gargs"])
    T = rotation(phi_deg - BAR_ANGLE_DEG)
    cd = (D["cd0f"] @ T.T).reshape(D["nb"], 6, -1)
    cov = np.einsum("ij,bjk,lk->bil", T, D["cov0"], T)
    valid = D["ok"] & np.all(np.isfinite(cd), axis=(1, 2)) & np.all(np.isfinite(cl), axis=(1, 2))
    out = fs.scheme_chi2(cd, cl, cov, valid, fs.SCHEMES[B])
    fs.set_grid()
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True)
    ap.add_argument("--grids", nargs="+", required=True, help="ring_width,z_max,layer_width,scheme|none")
    ap.add_argument("--keep", default=None)
    ap.add_argument("--keep-tag", default=None)
    ap.add_argument("--stride", type=int, default=1)
    ap.add_argument("--offset", type=int, default=0)
    ap.add_argument("--n-draw", type=int, default=10)
    ap.add_argument("--merge", action="store_true")
    ap.add_argument("--jitter", default=None, metavar="CASE")
    ap.add_argument("--check", type=int, default=None, metavar="IDX")
    ap.add_argument("--best-idx", type=int, default=None, help="--jitter: the point chi2_jitter_per_grid.py perturbed, if it "
                    "was given --best-idx (default: the best of the run's logLs_<B>_sfratio column, as that script)")
    args = ap.parse_args()
    if bool(args.keep) != bool(args.keep_tag):
        raise SystemExit("--keep and --keep-tag go together")
    sfx = "_sym4" + (f"_{args.keep_tag}" if args.keep else "")
    res_dir = RESULTS_DIR / (args.run + (f"_{args.keep_tag}" if args.keep else "") + "_sym4")
    out_dir = RUNS_DIR / args.run
    meta = json.load(open(RESULTS_DIR / args.run / "run_meta.json"))
    design, _ = load_design(meta["galaxy"], meta.get("design_csv") and ROOT / meta["design_csv"])
    gspecs = {}
    for g in args.grids:
        rw, zm, lw, sch = g.split(",")
        ga = (float(rw), float(zm), float(lw), None if sch == "none" else sch)
        gspecs[fs.set_grid(*ga) or "default"] = ga
    fs.set_grid()
    pat = re.compile(rf"sym4{re.escape(sfx[5:])}_(\d+)")

    if args.merge:
        rows = []
        for f in sorted(out_dir.glob(f"sym4{sfx[5:]}_*.npz")):
            mm = pat.fullmatch(f.stem)
            if not mm:
                continue
            s = np.load(f)
            rows.append(dict(idx=int(mm.group(1)), **{k: float(s[k]) for k in s.files if k.startswith(("chi2_", "ndata_"))}))
        df = pd.DataFrame(rows).sort_values("idx")
        res_dir.mkdir(parents=True, exist_ok=True)
        if not (res_dir / "evals.csv").exists():
            base = pd.read_csv(RESULTS_DIR / args.run / "evals.csv")
            base[["idx", "kind", "batch", "Omega_abs", "phi_b_deg", "S", "bar_frac"]].to_csv(res_dir / "evals.csv", index=False)
            for f in ("run_meta.json", "design_box.json"):
                if (RESULTS_DIR / args.run / f).exists():
                    (res_dir / f).write_text((RESULTS_DIR / args.run / f).read_text())
        ev = pd.read_csv(res_dir / "evals.csv")
        ev = ev.drop(columns=[c for c in df.columns if c != "idx" and c in ev.columns]).merge(df, on="idx", how="left")
        ev.to_csv(res_dir / "evals.csv", index=False)
        print(f"merged {len(df)} points ({[c for c in df.columns if c.startswith('chi2_')]}) -> {res_dir / 'evals.csv'}")
        return

    mock = MOCK_DIR / meta["mock"]
    dat = data_lbdR(mock)
    sigma_dm = float(meta["sigma_DM"])
    with h5py.File(mock, "r") as f:
        stars = np.column_stack([f[k][:].astype(np.float64) for k in ("x", "y", "z", "vx", "vy", "vz")])
    keep = None
    if args.keep:
        keep = np.load(ROOT / args.keep)
        dat = tuple(np.asarray(a)[keep] for a in dat)
        stars = stars[keep]
    boot = np.random.default_rng(fs.SEED).multinomial(len(stars), np.full(len(stars), 1 / len(stars)),
                                                      size=fs.N_BOOT).astype(float)
    data, grids = {}, {}
    for tag, ga in gspecs.items():
        fs.set_grid(*ga)
        cd0, cov0, _, ok = fs.data_fit(stars, BAR_ANGLE_DEG, boot)
        data[tag] = dict(cd0f=cd0.reshape(fs.NB, -1), cov0=cov0, ok=ok, nb=fs.NB, gargs=ga)
        grids[tag] = (ga, ok)
    fs.set_grid()
    print(f"{args.run}{sfx}: {len(stars):,} stars, sigma_DM {sigma_dm:.4f}, grids {list(gspecs)}", flush=True)

    def load(path):
        t = np.load(path)
        return np.ascontiguousarray(t[keep]) if keep is not None else t

    if args.check is not None:
        p = design.set_index("idx").loc[args.check]
        traj = load(out_dir / f"traj_{args.check:03d}.npy")
        for sym in (False, True):
            t0 = time.time()
            cls = library_fit(traj, float(p.phi_b_deg), sigma_dm, dat, grids, sym=sym, n_draw=args.n_draw)
            line = ", ".join(f"{tag} chi2 {score(cl, data[tag], float(p.phi_b_deg))[0]:.1f}" for tag, cl in cls.items())
            print(f"idx {args.check} {'SYMMETRISED' if sym else 'plain      '}: {line}  ({time.time() - t0:.0f} s, peak RSS "
                  f"{resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**30:.2f} GB)", flush=True)
        return

    if args.jitter:
        c = CASES[args.jitter]
        if args.best_idx is not None:
            best = design.set_index("idx").loc[args.best_idx]
        else:
            ev = pd.read_csv(RESULTS_DIR / c["run"] / "evals.csv").set_index("idx")
            best = design.set_index("idx").loc[int(ev[f"logLs_{B}_sfratio"].idxmax())]  # as chi2_jitter_per_grid.py
        tdir = Path(os.environ.get("MIRA_DR4_RUNS", Path.home() / "mira_dr4_runs")) / f"jitter_traj_{args.jitter}"
        rng = np.random.default_rng(2123)
        rows = []
        for r in range(41):
            q = best.copy()
            if r:
                for k, wdt in RANDOM_WIDTH.items():
                    q[k] = q[k] + wdt * rng.standard_normal()
            cls = library_fit(load(tdir / f"traj_{r:03d}.npy"), float(q.phi_b_deg), sigma_dm, dat, grids, n_draw=args.n_draw)
            for tag, cl in cls.items():
                x2, nd = score(cl, data[tag], float(q.phi_b_deg))
                rows.append(dict(grid=tag, run=r, chi2=x2, ndata=nd))
        df = pd.DataFrame(rows)
        out = RESULTS_DIR / f"chi2_jitter_per_grid_{args.jitter}{sfx}.csv"
        df.to_csv(out, index=False)
        for tag, t in df.groupby("grid"):
            x0, x = t.chi2.iloc[0], t.chi2.values[1:]
            print(f"T1 {tag:16s}: point idx {int(best.name)} chi2 {x0:.1f} (N {int(t.ndata.iloc[0])}), T1 {np.std(x - x0, ddof=1):.2f}")
        print(f"-> {out}")
        return

    todo = [int(i) for i in design.idx if int(i) % args.stride == args.offset % args.stride]
    t0, done = time.time(), 0
    for i in todo:
        out = out_dir / f"sym4{sfx[5:]}_{i:03d}.npz"
        if out.exists() or not (out_dir / f"traj_{i:03d}.npy").exists():
            continue
        if not claim(str(out.with_suffix(".lock"))):
            continue
        p = design.set_index("idx").loc[i]
        cls = library_fit(load(out_dir / f"traj_{i:03d}.npy"), float(p.phi_b_deg), sigma_dm, dat, grids, n_draw=args.n_draw)
        res = {}
        for tag, cl in cls.items():
            g = "" if tag == "default" else tag
            res[f"chi2_{B}_sfratio{g}{sfx}"], res[f"ndata_{B}_sfratio{g}{sfx}"] = score(cl, data[tag], float(p.phi_b_deg))
        np.savez(out, **res)
        done += 1
        if done % 10 == 0 or done == 1:
            print(f"  [{done}/{len(todo)}] idx {i:3d} ({(time.time() - t0) / 60:.1f} min; peak RSS "
                  f"{resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**30:.2f} GB)", flush=True)
    print(f"done: {done} points in {(time.time() - t0) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
