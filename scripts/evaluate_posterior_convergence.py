"""Does a run's design need more points? Edge and convergence checks of the posteriors at T1 (user, 2026-12-03: "keep
yourself busy overnight if the emulator is not performing well and asking for other grid points").

For each grid (default: the default grid and geo20 |z| < 2), from the files compare_grid_strategies.py wrote:
  1. EDGES: the fraction of the T1 chain within 2% (of the box width, in the emulator's unit coordinates: Omega, phi,
     ln S, ln f) of each box edge, and whether the 16th / 84th percentile lies within that margin.
  2. CONVERGENCE: the posterior refitted (same emulator and sampler, compare_grid_strategies.posterior) on random 75%
     subsets of the design points, against the full posterior: the shift of each parameter's median in units of the
     full 16-84% half-width, and the ratio of the 16-84% widths.
  3. EMULATOR: the leave-one-out rms of the sqrt(2N)-TEMPERED log-likelihood from test1_gp_emulator.py
     (grid_strategies.csv, loo_rms_tempered; NOT the T1-tempered emulator the posterior uses) and the number of design points
     inside the full posterior's 16-84% box (all four parameters at once).
Decision rules (fixed before looking at the DR4 result, PROGRESS 2026-12-03):
  EDGE (calibrated on OSARG, whose old box truncated bar_frac at 1.5 -- the wide box put 25% above it): the 16th or
  84th percentile within 0.12 of an edge (unit coordinates) AND >= 5% of the chain within 0.05 of it. On OSARG this
  flags bar_frac (old box: p84 0.90, 8%; wide box: 0.93, 10-12%) and phi_b at 20 deg (0.05-0.10, 8-15%), and not
  Omega_b or S (p84 <= 0.83, <= 3%).
  - EDGE on S or bar_frac                                            -> extend the box (the wide-box design);
  - EDGE on Omega_b: the same at 15 or 45                            -> add a slab beyond that edge;
  - EDGE on phi_b: reported only (the bar-angle range is the user's decision);
  - NOT CONVERGED: in any subset, |median shift| > 0.3 half-widths or width ratio outside 0.8-1.25 for Omega_b, S or
    bar_frac                                                        -> add points inside the posterior.
Usage: python evaluate_posterior_convergence.py --run <run> --case <case> [--n-sub 3]
       -> results/<run>/posterior_convergence.csv and a printed verdict
"""
import argparse

import numpy as np
import pandas as pd

from common import RESULTS_DIR
import test1_gp_emulator as ge
from compare_grid_strategies import posterior

B = "fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024"
PAR = ["Omega_abs", "phi_b_deg", "S", "bar_frac"]
EDGE_MARGIN, EDGE_FRAC = 0.05, 0.05     # chain fraction within 0.05 of an edge
EDGE_PCT = 0.12                        # ... and the 16th / 84th percentile within 0.12 of it
SHIFT_MAX, WIDTH_LO, WIDTH_HI = 0.3, 0.8, 1.25


def summary(chain):
    q = np.percentile(chain, [16, 50, 84], axis=0)
    return q[1], 0.5 * (q[2] - q[0])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True)
    ap.add_argument("--case", required=True)
    ap.add_argument("--grids", nargs="+", default=["default", "_geo20_z2_dz2"])
    ap.add_argument("--n-sub", type=int, default=3)
    ap.add_argument("--frac", type=float, default=0.75)
    ap.add_argument("--suffix", default="", help="column suffix of a star sub-sample (as compare_grid_strategies.py)")
    args = ap.parse_args()
    ge.use_run(args.run)
    ev = pd.read_csv(RESULTS_DIR / args.run / "evals.csv")
    tr = ev[ev.kind == "qmc"].reset_index(drop=True)
    u = ge.to_unit(tr)
    jit = pd.read_csv(RESULTS_DIR / f"chi2_jitter_per_grid_{args.case}.csv")
    gs = pd.read_csv(RESULTS_DIR / args.run / "grid_strategies.csv").set_index("tag")
    chains = np.load(RESULTS_DIR / args.run / "grid_strategies_chains.npz")
    rows, verdicts = [], []
    for g in args.grids:
        tag = "" if g == "default" else g
        col = f"chi2_{B}_sfratio{tag}{args.suffix}"
        if col not in tr or g not in chains.files:
            print(f"{g}: no column or chain, skipped"); continue
        j = jit[jit.grid == g]
        t1 = float(np.std(j.chi2.values[1:] - j.chi2.values[0], ddof=1))
        chi2 = tr[col].values
        ok = np.isfinite(chi2)
        y = -(chi2 - np.nanmin(chi2)) / (2 * t1)
        full = chains[g].astype(float)
        uf = ge.to_unit(pd.DataFrame(full, columns=PAR))
        med_f, hw_f = summary(full)
        r = dict(grid=g, T1=t1, n_points=int(ok.sum()), loo_rms_tempered=float(gs.loc["default" if g == "default" else g, "loo_rms_tempered"]))
        # 1. edges
        for k, p in enumerate(PAR):
            lo, hi = np.mean(uf[:, k] < EDGE_MARGIN), np.mean(uf[:, k] > 1 - EDGE_MARGIN)
            r[f"{p}_frac_at_low_edge"], r[f"{p}_frac_at_high_edge"] = lo, hi
            r[f"{p}_median"], r[f"{p}_halfwidth"] = med_f[k], hw_f[k]
            p16k, p84k = np.percentile(uf[:, k], 16), np.percentile(uf[:, k], 84)
            r[f"{p}_p16_unit"], r[f"{p}_p84_unit"] = p16k, p84k
            for side, fr, near in (("low", lo, p16k <= EDGE_PCT), ("high", hi, p84k >= 1 - EDGE_PCT)):
                if near and fr >= EDGE_FRAC:
                    verdicts.append((g, "EDGE" if p != "phi_b_deg" else "EDGE (report only)", p, side, round(float(fr), 3)))
        # 3. design points inside the 16-84% box
        q16, q84 = np.percentile(uf, 16, axis=0), np.percentile(uf, 84, axis=0)
        r["points_in_68pc_box"] = int(np.all((u[ok] >= q16) & (u[ok] <= q84), axis=1).sum())
        # 2. subsets
        rng = np.random.default_rng(7)
        idx = np.flatnonzero(ok)
        for s in range(args.n_sub):
            sub = rng.choice(idx, int(args.frac * len(idx)), replace=False)
            ch = posterior(u[sub], y[sub])
            med_s, hw_s = summary(ch)
            for k, p in enumerate(PAR):
                sh, wr = (med_s[k] - med_f[k]) / hw_f[k], hw_s[k] / hw_f[k]
                r[f"sub{s}_{p}_shift"], r[f"sub{s}_{p}_width_ratio"] = sh, wr
                if p != "phi_b_deg" and (abs(sh) > SHIFT_MAX or not WIDTH_LO <= wr <= WIDTH_HI):
                    verdicts.append((g, "NOT CONVERGED", p, f"subset {s}", (round(sh, 2), round(wr, 2))))
            print(f"  {g}: subset {s}: " + ", ".join(f"{p} shift {r[f'sub{s}_{p}_shift']:+.2f} width x{r[f'sub{s}_{p}_width_ratio']:.2f}" for p in PAR), flush=True)
        rows.append(r)
        print(f"{g}: T1 {t1:.2f}, {r['n_points']} points, LOO rms of the sqrt(2N)-tempered pipeline emulator (not T1) {r['loo_rms_tempered']:.2f}, {r['points_in_68pc_box']} points in the 68% box | "
              + " | ".join(f"{p} {med_f[k]:.3g}±{hw_f[k]:.2g} edges {r[f'{p}_frac_at_low_edge']:.2f}/{r[f'{p}_frac_at_high_edge']:.2f}" for k, p in enumerate(PAR)), flush=True)
    pd.DataFrame(rows).to_csv(RESULTS_DIR / args.run / "posterior_convergence.csv", index=False)
    print("\nVERDICT:" if verdicts else "\nVERDICT: no edge or convergence trigger fired")
    for v in verdicts:
        print("  ", v)


if __name__ == "__main__":
    main()
