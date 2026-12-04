"""Leave-one-out accuracy of the emulator the T1 posteriors actually use (user, 2026-12-04: the corner-plot labels said
sqrt(2N); check whether the pipeline was confused).

The posteriors (compare_grid_strategies.py) fit the GP on y = -(chi2 - min chi2) / (2 T1). The "LOO rms" quoted so far
(grid_strategies.csv, loo_rms_tempered) came from test1_gp_emulator.py, which fits the SAME design on the sqrt(2N)-
tempered column logLs = -chi2 / (2 sqrt(2N)), i.e. a target 2.5x (geo20) to 1.5x (default) flatter than the T1 one.
This refits the T1 emulator leaving out each of the 32 highest-y design points in turn (as --loo-top 32 in the
pipeline), and reports the rms of (prediction - y) in units of the T1 log-likelihood, next to the sqrt(2N) value.

Usage: python emulator_loo_at_T1.py --run <run> --case <case> [--grids default _geo20_z2_dz2] [--suffix _tag] [--top 32]
Output: results/<run>/emulator_loo_at_T1.csv and a printed table
"""
import argparse
import time

import numpy as np
import pandas as pd

from common import RESULTS_DIR
import test1_gp_emulator as ge

B = "fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True)
    ap.add_argument("--case", required=True)
    ap.add_argument("--grids", nargs="+", default=["default", "_geo20_z2_dz2"])
    ap.add_argument("--suffix", default="")
    ap.add_argument("--top", type=int, default=32)
    args = ap.parse_args()
    ge.use_run(args.run)
    tr = pd.read_csv(RESULTS_DIR / args.run / "evals.csv")
    tr = tr[tr.kind == "qmc"].reset_index(drop=True)
    u = ge.to_unit(tr)
    jit = pd.read_csv(RESULTS_DIR / f"chi2_jitter_per_grid_{args.case}.csv")
    gs_path = RESULTS_DIR / args.run / "grid_strategies.csv"
    gs = pd.read_csv(gs_path).set_index("tag") if gs_path.exists() else None
    rows = []
    for g in args.grids:
        tag = "" if g == "default" else g
        chi2 = tr[f"chi2_{B}_sfratio{tag}{args.suffix}"].values
        nd = int(tr[f"ndata_{B}_sfratio{tag}{args.suffix}"].mode().iloc[0])
        j = jit[jit.grid == g]
        T1 = float(np.std(j.chi2.values[1:] - j.chi2.values[0], ddof=1))
        y = -(chi2 - chi2.min()) / (2 * T1)
        sel = np.argsort(-y)[:args.top]
        t0 = time.time()
        pred = np.array([ge.Emulator(np.delete(u, i, 0), np.delete(y, i)).predict(u[i:i + 1])[0] for i in sel])
        res = pred - y[sel]
        r = dict(grid=g, N_data=nd, T1=T1, sqrt_2N=np.sqrt(2 * nd), n_left_out=len(sel),
                 loo_rms_T1=float(np.sqrt(np.mean(res ** 2))), loo_median_abs_T1=float(np.median(np.abs(res))),
                 loo_max_abs_T1=float(np.max(np.abs(res))), loo_mean_T1=float(np.mean(res)),
                 y_range_of_left_out=float(y[sel].max() - y[sel].min()),
                 loo_rms_sqrt2N_pipeline=float(gs.loc[g, "loo_rms_tempered"]) if gs is not None and g in gs.index else np.nan)
        rows.append(r)
        print(f"{g:16s} N {nd:4d}  T1 {T1:5.2f}  sqrt(2N) {r['sqrt_2N']:5.1f} | T1 emulator LOO (top {len(sel)}): rms "
              f"{r['loo_rms_T1']:.2f}, median |res| {r['loo_median_abs_T1']:.2f}, max {r['loo_max_abs_T1']:.2f}, mean "
              f"{r['loo_mean_T1']:+.2f} (the left-out y span {r['y_range_of_left_out']:.1f}) | sqrt(2N) pipeline LOO "
              f"{r['loo_rms_sqrt2N_pipeline']:.2f}  ({time.time() - t0:.0f} s)", flush=True)
    pd.DataFrame(rows).to_csv(RESULTS_DIR / args.run / f"emulator_loo_at_T1{args.suffix}.csv", index=False)


if __name__ == "__main__":
    main()
