"""Posterior spread of the bar's dynamical length R_x1 for the ADOPTED final model (v_c-rescaled Hunter+24, Decision (user) 2026-12-09).

Asked by the user (2026-12-12): "we should have an errorbar on both of our measurement" (Omega_b and the bar length in the literature
comparison figure). Until now R_x1 = 4.37 kpc came from ONE design point (idx 973, nearest the posterior median).

Method (stated as a choice, not the only one):
  1. N_DRAW = 4000 random samples of the adopted chain (seed 12); each mapped to its nearest design point of the run, distance in units
     of each parameter's 16-84% half-width (as pick_point in bar_x1_dynamical_length_adopted_hunter24_vc_model.py).
  2. The K most visited design points (default 12) stand in for the posterior; weight = number of draws mapped to them. The fraction of
     the 4000 draws they cover is printed.
  3. R_x1 at each point with exactly the adopted pipeline (x1_table / x1_length of the script above: 10 Gyr re-integration, Valluri drift,
     Petersen shape filter, second-peak cut, R_x1 = p99 of the x1 R_apo).
  4. Weighted 16/50/84% of R_x1 over the K points (kept for reference; coarse, see below).
  5. ADOPTED: R_x1 linear in a parameter subset (chosen by leave-one-out rms among S_L; S_L+Omega; S_L+S_A; S_L+S_A+Omega; S_L+S_A+S_Vc;
     S_L+S_A+Omega+S_Vc), whole chain propagated, Gaussian scatter = leave-one-out rms added.
Out: results/<run>/x1_dynamical_length_posterior_spread.json; ~/mira_dr4_runs/<run>/x1_filter_NNNN.npz (per point, cached)
Run: caffeinate -i -s python bar_x1_dynamical_length_posterior_spread_hunter24_vc_model.py [--k 12] [--threads 12]
"""
import argparse
import json

import numpy as np
import pandas as pd

import dr4_h24_bar4_vc_search as vc
from bar_x1_dynamical_length_adopted_hunter24_vc_model import CHAIN, x1_length, x1_table

N_DRAW, SEED = 4000, 12
OUT_JSON = vc.OUT / "x1_dynamical_length_posterior_spread.json"


def wquant(x, w, qs):
    o = np.argsort(x)
    x, w = np.asarray(x)[o], np.asarray(w, float)[o]
    cw = (np.cumsum(w) - 0.5 * w) / w.sum()
    return np.interp(qs, cw, x)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", type=int, default=12)
    ap.add_argument("--threads", type=int, default=12)
    a = ap.parse_args()
    ch = np.load(CHAIN).astype(float)                                   # Omega, phi_b, S, bar_frac, vc_scale
    q = np.percentile(ch, [16, 50, 84], axis=0)
    half = 0.5 * (q[2] - q[0])
    d = pd.read_csv(vc.OUT / "design.csv")
    X = np.column_stack([d.Omega_abs, d.phi_b_deg, np.exp(d.lnS), np.exp(d.lnf), d.vc_scale])
    draws = ch[np.random.default_rng(SEED).choice(len(ch), N_DRAW, replace=False)]
    dist = np.sqrt((((draws[:, None, :] - X[None, :, :]) / half) ** 2).sum(-1))
    near = dist.argmin(1)
    print(f"{N_DRAW} draws -> {len(np.unique(near))} distinct nearest design points; median draw-to-point distance "
          f"{np.median(dist.min(1)):.2f} half-widths")
    rows, counts = np.unique(near, return_counts=True)
    top = rows[np.argsort(-counts)][:a.k]
    w = np.sort(counts)[::-1][:a.k]
    print(f"top {a.k} points cover {w.sum() / N_DRAW:.1%} of the draws")
    res = []
    for k, (r, wk) in enumerate(zip(top, w)):
        p = d.iloc[int(r)]
        idx = int(p.idx)
        print(f"[{k + 1}/{a.k}] idx {idx}: Omega {p.Omega_abs:.2f}, phi {p.phi_b_deg:.1f}, S_L {np.exp(p.lnS):.3f}, S_A {np.exp(p.lnf):.3f}, "
              f"S_Vc {p.vc_scale:.4f}; weight {wk}", flush=True)
        f = x1_table(idx, p, a.threads)
        T, c, cand, reg, x1, cut, nrem, keep_x1, L = x1_length(f)
        res.append(dict(idx=idx, weight=int(wk), Omega_abs=float(p.Omega_abs), phi_b_deg=float(p.phi_b_deg), S_L=float(np.exp(p.lnS)),
                        S_A=float(np.exp(p.lnf)), S_Vc=float(p.vc_scale), n_orbits=int(len(T)), n_x1=int(x1.sum()),
                        n_x1_main=int(keep_x1.sum()), second_peak_cut_kpc=(None if not np.isfinite(cut) else float(cut)),
                        R_x1_p99=float(L["p99"])))
        print(f"    x1 {x1.sum()}, main body {keep_x1.sum()}, R_x1 = {L['p99']:.2f} kpc", flush=True)
        json.dump(dict(partial=True, points=res), open(OUT_JSON, "w"), indent=1)
    R = np.array([r["R_x1_p99"] for r in res])
    W = np.array([r["weight"] for r in res], float)
    S = np.array([r["S_L"] for r in res])
    qR = wquant(R, W, [0.16, 0.5, 0.84])
    b, a0 = np.polyfit(S, R, 1, w=np.sqrt(W))
    Rlin = a0 + b * ch[:, 2]
    qlin = np.percentile(Rlin, [16, 50, 84])
    # ADOPTED (2026-12-12): the nearest-point weights are coarse (median draw 2.3 half-widths from its point; e.g. idx 933 has S_L 0.77
    # while the posterior is 1.17 +- 0.13). R_x1 is instead modelled as LINEAR in a subset of the parameters across the K points (unweighted
    # least squares); the subset with the smallest leave-one-out rms wins; the whole chain is pushed through it and Gaussian scatter with
    # the leave-one-out rms (the fit's predictive error) is added.
    X = {"S_L": S, "S_A": np.array([r["S_A"] for r in res]), "Omega": np.array([r["Omega_abs"] for r in res]),
         "S_Vc": np.array([r["S_Vc"] for r in res])}
    C = {"Omega": ch[:, 0], "S_L": ch[:, 2], "S_A": ch[:, 3], "S_Vc": ch[:, 4]}
    models = []
    for m in [("S_L",), ("S_L", "Omega"), ("S_L", "S_A"), ("S_L", "S_A", "Omega"), ("S_L", "S_A", "S_Vc"), ("S_L", "S_A", "Omega", "S_Vc")]:
        A = np.column_stack([np.ones_like(R)] + [X[k] for k in m])
        coef, *_ = np.linalg.lstsq(A, R, rcond=None)
        loo = [R[i] - A[i] @ np.linalg.lstsq(A[np.arange(len(R)) != i], R[np.arange(len(R)) != i], rcond=None)[0] for i in range(len(R))]
        models.append(dict(params=list(m), coef=[float(x) for x in coef], rms=float(np.sqrt(np.mean((R - A @ coef) ** 2))),
                           loo_rms=float(np.sqrt(np.mean(np.square(loo))))))
        print(f"  model {'+'.join(m):24s} coef {np.round(coef, 3)}  rms {models[-1]['rms']:.3f}  LOO rms {models[-1]['loo_rms']:.3f}")
    best = min(models, key=lambda d: d["loo_rms"])
    R2 = best["coef"][0] + sum(c * C[k] for c, k in zip(best["coef"][1:], best["params"]))
    q2 = np.percentile(R2, [16, 50, 84])
    q2n = np.percentile(R2 + np.random.default_rng(SEED).normal(0, best["loo_rms"], len(R2)), [16, 50, 84])
    summary = dict(partial=False, chain=CHAIN.name, n_draw=N_DRAW, seed=SEED, k=a.k, coverage=float(W.sum() / N_DRAW),
                   R_x1_weighted_q16_50_84=[float(x) for x in qR], linear_in_S_L=dict(a=float(a0), b=float(b),
                   R_x1_q16_50_84=[float(x) for x in qlin], rms_residual=float(np.sqrt(np.average((R - a0 - b * S) ** 2, weights=W)))),
                   linear_models=models, adopted_model=best, R_x1_adopted_no_scatter_q16_50_84=[float(x) for x in q2],
                   R_x1_adopted_q16_50_84=[float(x) for x in q2n],
                   adopted=f"linear fit in {'+'.join(best['params'])} (smallest leave-one-out rms) over the K points, whole chain "
                           f"propagated, Gaussian scatter = leave-one-out rms added", points=res)
    json.dump(summary, open(OUT_JSON, "w"), indent=1)
    print(f"R_x1 weighted over {a.k} points: {qR[1]:.2f} (16-84%: {qR[0]:.2f} - {qR[2]:.2f}) kpc")
    print(f"check, R_x1 = {a0:.2f} + {b:.2f} S_L through the chain: {qlin[1]:.2f} ({qlin[0]:.2f} - {qlin[2]:.2f}); "
          f"rms residual {summary['linear_in_S_L']['rms_residual']:.2f} kpc")
    print(f"ADOPTED, R_x1 linear in {'+'.join(best['params'])}, coef {np.round(best['coef'], 3)} (LOO rms {best['loo_rms']:.2f} kpc) "
          f"through the chain: {q2[1]:.2f} ({q2[0]:.2f} - {q2[2]:.2f}); with the LOO scatter {q2n[1]:.2f} ({q2n[0]:.2f} - {q2n[2]:.2f}) "
          f"-> {OUT_JSON}")


if __name__ == "__main__":
    main()
