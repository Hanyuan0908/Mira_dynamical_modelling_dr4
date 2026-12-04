"""The chi2 jitter of each Fourier grid: T1 = sigma_1, the adopted temperature (user, 2026-11-25), and sigma_2.

(Before 2026-11-25 sigma_2 was used as T; both are still printed and stored, so results/chi2_jitter_per_grid_<case>.csv
gives either. sigma_1 is computed from those rows as std(chi2 - chi2 of run 0).)

A coarser grid has fewer data terms, so both the chi2 jitter and the old sqrt(2N) shrink; comparing grids at the
sqrt(2N) tempering would favour coarse grids for no reason. This measures each grid's own jitter, the user's
definition of T (2026-11-22): N_RAND runs at the best evaluated point of the run, all four parameters perturbed by
the same tiny Gaussians as chi2_jitter_small_perturbations.py (seed 2123), plus the point itself. Trajectories are
integrated once (1 Gyr, 50 Myr, as the pipeline) and kept, then scored on every grid exactly as the pipeline: the data
fitted at 27 deg on that grid, the library (sfratio, K = 10) rotated to 27 deg, scheme B (17 terms per block, rings
inside 6 kpc, the run's data covariance).
  sigma_1  std of chi2 - chi2(the point itself);   sigma_2  std of the chi2 difference between two perturbed runs.

Usage: python chi2_jitter_per_grid.py --case osarg_s22 [--n 40] [--only-tags _r0.3_z2]
       [--keep MASK.npy --keep-tag TAG]   a star sub-sample (as rescore_empirical_selection.py --keep): the same rows are
       dropped from the data and from every jitter trajectory (no new integration; the point is still the full run's
       best evaluated point) -> results/chi2_jitter_per_grid_<case>_<TAG>.csv
Output: results/chi2_jitter_per_grid_<case>.csv (one row per run and grid) and a printed summary
"""
import argparse
import json
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
import h5py

from common import ROOT, MOCK_DIR, RESULTS_DIR, BAR_ANGLE_DEG
import steady_state_likelihood as ssl
import test1_nbody_qmc_focused_fourier_stars as fs
import test1_nbody_qmc as old
from test2b_qmc_distance_error_run import load_design
from rescore_empirical_selection import data_lbdR, library_fit_empirical
from scan_omega_at_fixed_bar import CASES
from chi2_jitter_small_perturbations import RANDOM_WIDTH

B = "fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024"
GRIDS = [(0.3, 3.0, 1.0, None), (0.5, 2.0, 1.0, None), (0.5, 2.0, 2.0, None), (1.0, 2.0, 2.0, None), (0.5, 3.0, 3.0, None),
         (0.3, 2.0, 2.0, None), (0.3, 2.0, 2.0, "geo20"), (0.3, 2.0, 2.0, "geo32"), (0.3, 2.0, 2.0, "ilr01"),
         (0.3, 2.0, 1.0, "geo20"), (0.3, 2.0, 1.0, None)]       # last: 0.3 kpc, 2 layers |z| < 2 (user, 2026-12-01)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--case", default="osarg_s22", choices=list(CASES))
    ap.add_argument("--n", type=int, default=40)
    ap.add_argument("--only-schemes", action="store_true", help="score only the named radial schemes (the others are "
                    "already in the csv); rows are appended")
    ap.add_argument("--only-tags", nargs="+", default=None, metavar="TAG",
                    help="score only these grids (e.g. _r0.3_z2); rows are appended to the existing csv")
    ap.add_argument("--keep", default=None, metavar="NPY", help="boolean star mask over the mock (path from the repo root)")
    ap.add_argument("--keep-tag", default=None)
    ap.add_argument("--best-idx", type=int, default=None,
                    help="design point to perturb (default: the best of the run's logLs_<B>_sfratio column)")
    args = ap.parse_args()
    if bool(args.keep) != bool(args.keep_tag):
        raise SystemExit("--keep and --keep-tag go together")
    c = CASES[args.case]
    meta = json.load(open(RESULTS_DIR / c["run"] / "run_meta.json"))
    design, _ = load_design(meta["galaxy"], meta.get("design_csv") and ROOT / meta["design_csv"])
    ev = pd.read_csv(RESULTS_DIR / c["run"] / "evals.csv").set_index("idx")
    best = design.set_index("idx").loc[args.best_idx if args.best_idx is not None else int(ev[f"logLs_{B}_sfratio"].idxmax())]
    print(f"jitter point: idx {int(best.name)}", flush=True)
    sigma_dm = float(meta["sigma_DM"])
    mock = MOCK_DIR / c["mock"]
    dat = data_lbdR(mock)
    with h5py.File(mock, "r") as f:
        w = np.column_stack([f[k][:].astype(np.float64) for k in ("x", "y", "z", "vx", "vy", "vz")])
    keep = None
    if args.keep:
        keep = np.load(ROOT / args.keep)
        if len(keep) != len(w):
            raise SystemExit(f"--keep has {len(keep)} entries for {len(w)} mock stars")
        print(f"keeping {int(keep.sum()):,} of {len(keep):,} stars ({args.keep})", flush=True)
    tdir = Path(os.environ.get("MIRA_DR4_RUNS", Path.home() / "mira_dr4_runs")) / f"jitter_traj_{args.case}"
    tdir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(2123)
    runs = []
    ssl.ACCURACY = old.ACCURACY
    for r in range(args.n + 1):
        q = best.copy()
        if r:
            for k, wdt in RANDOM_WIDTH.items():
                q[k] = q[k] + wdt * rng.standard_normal()
        path = tdir / f"traj_{r:03d}.npy"
        if not path.exists():
            t0 = time.time()
            pot = ssl.bar_aligned_potential(float(q.bar_frac), float(q.S), c["galaxy"])
            _, traj = ssl.integrate(pot, ssl.rotate_z(w, np.radians(float(q.phi_b_deg))), -abs(float(q.Omega_abs)))
            np.save(path, np.ascontiguousarray(traj[:, ::2]))
            print(f"integrated run {r} ({time.time() - t0:.0f} s)", flush=True)
        runs.append((r, float(q.phi_b_deg), path))
    if keep is not None:                       # after the integrations, which use every star
        w = w[keep]
        dat = tuple(np.asarray(a)[keep] for a in dat)
    boot = np.random.default_rng(fs.SEED).multinomial(len(w), np.full(len(w), 1 / len(w)), size=fs.N_BOOT).astype(float)
    out = RESULTS_DIR / (f"chi2_jitter_per_grid_{args.case}" + (f"_{args.keep_tag}" if keep is not None else "") + ".csv")
    append = (args.only_schemes or args.only_tags) and out.exists()
    rows = pd.read_csv(out).to_dict("records") if append else []
    for g in (x for x in GRIDS if (x[3] is not None or not args.only_schemes)):
        tag = fs.set_grid(*g) or "default"
        if args.only_tags and tag not in args.only_tags:
            continue
        cd0, cov0, _, ok = fs.data_fit(w, BAR_ANGLE_DEG, boot)
        cd0 = cd0.reshape(fs.NB, 6, fs.NK)
        t0 = time.time()
        for r, phi, path in runs:
            traj = np.load(path) if keep is None else np.ascontiguousarray(np.load(path)[keep])
            cl, _ = library_fit_empirical(traj, phi, sigma_dm, dat, ok)
            cl = (cl.reshape(fs.NB, -1) @ fs.rotation(BAR_ANGLE_DEG - phi).T).reshape(fs.NB, 6, fs.NK)
            valid = ok & np.all(np.isfinite(cd0), axis=(1, 2)) & np.all(np.isfinite(cl), axis=(1, 2))
            x2, nd = fs.scheme_chi2(cd0, cl, cov0, valid, fs.SCHEMES[B])
            rows.append(dict(grid=tag, ring_width=g[0], z_max=g[1], layer_width=g[2], run=r, chi2=x2, ndata=nd))
        t = pd.DataFrame([x for x in rows if x["grid"] == tag])
        x0, x = t.chi2.iloc[0], t.chi2.values[1:]
        pairs = (x[:, None] - x[None, :])[np.triu_indices(len(x), 1)]
        nd = int(t.ndata.mode().iloc[0])
        print(f"grid {tag:14s}: N_data {nd:4d}, chi2 of the point {x0:7.1f} (chi2/N {x0 / nd:.3f}); sigma_1 "
              f"{np.std(x - x0, ddof=1):5.1f}, sigma_2 {np.std(pairs, ddof=1):5.1f}, sqrt(2N) {np.sqrt(2 * nd):5.1f}  "
              f"({time.time() - t0:.0f} s)", flush=True)
    fs.set_grid()
    pd.DataFrame(rows).drop_duplicates(subset=["grid", "run"], keep="last").to_csv(out, index=False)


if __name__ == "__main__":
    main()
