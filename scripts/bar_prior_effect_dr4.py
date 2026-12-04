"""DR4 Miras: the pattern speed if the bar's strength and length are set to the published Sormani+22 bar (user,
2026-12-04: "if we put a prior of bar strength and length = 1, what's the recovered pattern speed").

Run gaia_dr4_mira_lmcw0686_sormani22 (832 points), each grid at its own T1 (chi2_jitter_per_grid_dr4_mira_lmcw_s22.csv).
Emulator and sampler as the pipeline (compare_grid_strategies.posterior), then:
  - importance-weighted with  none | bar_frac ~ N(1, 0.1) | S ~ N(1, 0.1) | both N(1, 0.1) | both N(1, 0.05)
    (ESS = effective sample size / chain length is printed: small values mean the weighted result is noisy);
  - FIXED S = bar_frac = 1: the emulator conditioned on S = f = 1 and sampled directly in (|Omega_b|, phi_b) with the same
    emcee settings (no importance weights).
Usage: python bar_prior_effect_dr4.py [--grids default _geo20_z2_dz2 ...]
Output: results/bar_prior_effect_dr4_mira.csv and a printed table
"""
import argparse

import numpy as np
import pandas as pd
import emcee
from scipy.optimize import minimize

from common import RESULTS_DIR
import test1_gp_emulator as ge
from compare_grid_strategies import posterior
from posterior_degeneracies import wq

B = "fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024"
RUN, CASE = "gaia_dr4_mira_lmcw0686_sormani22", "dr4_mira_lmcw_s22"


def fixed_bar(u, y):
    """Posterior of (|Omega_b|, phi_b) with S = bar_frac = 1 fixed: emulator conditioned, emcee in 2D."""
    emu = ge.Emulator(u, y)
    one = ge.to_unit(pd.DataFrame([[30.0, 25.0, 1.0, 1.0]], columns=["Omega_abs", "phi_b_deg", "S", "bar_frac"]))[0]
    full = lambda q: np.array([q[0], q[1], one[2], one[3]])
    best = None
    for x0 in np.random.default_rng(0).random((24, 2)):
        r = minimize(lambda q: -emu.predict(full(q))[0], x0, bounds=[(0, 1)] * 2, method="L-BFGS-B")
        if best is None or r.fun < best.fun:
            best = r
    s = emcee.EnsembleSampler(32, 2, lambda q: -np.inf if np.any(q < 0) | np.any(q > 1) else emu.predict(full(q))[0])
    s.random_state = np.random.RandomState(2).get_state()
    s.run_mcmc(np.clip(best.x + 1e-3 * np.random.default_rng(1).standard_normal((32, 2)), 0, 1), 3000, progress=False)
    ch = s.get_chain(discard=1000, thin=5, flat=True)
    return ge.from_unit(np.column_stack([ch, np.tile(one[2:], (len(ch), 1))]))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--grids", nargs="+", default=["default", "_geo20_z2_dz2"])
    args = ap.parse_args()
    ge.use_run(RUN)
    ev = pd.read_csv(RESULTS_DIR / RUN / "evals.csv")
    tr = ev[ev.kind == "qmc"].reset_index(drop=True)
    u = ge.to_unit(tr)
    jit = pd.read_csv(RESULTS_DIR / f"chi2_jitter_per_grid_{CASE}.csv")
    g = lambda x, c, s: np.exp(-0.5 * ((x - c) / s) ** 2)
    rows = []
    for grid in args.grids:
        tag = "" if grid == "default" else grid
        col = f"chi2_{B}_sfratio{tag}"
        if col not in tr:
            print(f"{grid}: not re-scored yet, skipped"); continue
        j = jit[jit.grid == grid]
        T1 = float(np.std(j.chi2.values[1:] - j.chi2.iloc[0], ddof=1))
        y = -(tr[col].values - tr[col].min()) / (2 * T1)
        P = posterior(u, y)
        priors = {"none": np.ones(len(P)), "bar_frac 1 +- 0.1": g(P[:, 3], 1, 0.1), "S 1 +- 0.1": g(P[:, 2], 1, 0.1),
                  "both 1 +- 0.1": g(P[:, 3], 1, 0.1) * g(P[:, 2], 1, 0.1),
                  "both 1 +- 0.05": g(P[:, 3], 1, 0.05) * g(P[:, 2], 1, 0.05)}
        print(f"== {grid}, T1 = {T1:.2f}", flush=True)
        for pr, w in list(priors.items()) + [("FIXED S = bar_frac = 1", None)]:
            if w is None:
                Q, w = fixed_bar(u, y), None
                Q, w = Q, np.ones(len(Q))
            else:
                Q = P
            q = [wq(Q[:, 0], w, x) for x in (0.16, 0.5, 0.84)]
            ph = [wq(Q[:, 1], w, x) for x in (0.16, 0.5, 0.84)]
            ess = w.sum() ** 2 / np.sum(w ** 2) / len(w)
            slow = np.sum(w[Q[:, 0] < 32]) / w.sum()
            r = dict(grid=grid, T1=T1, prior=pr, ess=ess, Om_p16=q[0], Om_p50=q[1], Om_p84=q[2],
                     Om_width_pct=100 * (q[2] - q[0]) / q[1], phi_p16=ph[0], phi_p50=ph[1], phi_p84=ph[2], frac_Omega_below_32=slow)
            for k, i in (("S", 2), ("f", 3)):
                qq = [wq(Q[:, i], w, x) for x in (0.16, 0.5, 0.84)]
                r[f"{k}_p16"], r[f"{k}_p50"], r[f"{k}_p84"] = qq
            rows.append(r)
            print(f"   {pr:24s} |Omega_b| {q[1]:.2f} ({q[0]:.2f}-{q[2]:.2f}) width {r['Om_width_pct']:5.1f}% | Omega<32: {slow:.2f} | "
                  f"phi_b {ph[1]:.1f} | S {r['S_p50']:.2f} | bar_frac {r['f_p50']:.2f} | ESS {ess:.3f}", flush=True)
    pd.DataFrame(rows).to_csv(RESULTS_DIR / "bar_prior_effect_dr4_mira.csv", index=False)


if __name__ == "__main__":
    main()
