"""Posterior spread of the bar's dynamical length R_x1 for the final fit WITHOUT the rotation-curve rescaling (S_Vc fixed at 1).

Asked by the user (2026-12-14): "Can you make another version of the corner plots and pattern speed/bar length comparison plot with our final
version of the posterior without Vc rescaling?"
Chain: results/gaia_dr4_mira_lmcw0686_hunter24_bar4_vc_phib15to30/chain_sym_r0.3_z2_dz2_B_vc_scale_fixed_at_1_with_potential_bar_prior.npy
(the same library, symmetrised chi2, 0.3 kpc rings, +-30% potential-bar prior as the adopted chain; only S_Vc = 1).
Method: exactly the ADOPTED step of bar_x1_dynamical_length_posterior_spread_hunter24_vc_model.py, with no new orbit runs: the linear model
R_x1 = c0 + c1 S_L + c2 S_A fitted there on 12 design points (S_Vc 0.994-1.055, so S_Vc = 1 lies inside them; the fit including S_Vc had a
larger leave-one-out rms, 0.341 vs 0.324) is applied to every sample of the S_Vc = 1 chain, and Gaussian scatter with the leave-one-out rms
is added (same seed). Check: the S_L + S_A + S_Vc model through the same chain.
Run: python bar_x1_dynamical_length_posterior_spread_vc_fixed_at_1.py [--chain <chain.npy> --out <json>]
     -> results/<run>/x1_dynamical_length_posterior_spread_vc_fixed_at_1.json (default; any chain with --chain, e.g. the final catalogue)
"""
import argparse
import json
from pathlib import Path

import numpy as np

import dr4_h24_bar4_vc_search as vc
from bar_x1_dynamical_length_adopted_hunter24_vc_model import CHAIN_VC1
from bar_x1_dynamical_length_posterior_spread_hunter24_vc_model import OUT_JSON as SPREAD_JSON, SEED

OUT_JSON = vc.OUT / "x1_dynamical_length_posterior_spread_vc_fixed_at_1.json"


def main():
    ap = argparse.ArgumentParser()
    # any chain (user, 2026-12-18: "We have updated the pattern speed and bar length using a new catalogue"): e.g. the final-catalogue run
    ap.add_argument("--chain", default=str(CHAIN_VC1), help="chain .npy (columns Omega, phi_b, S_L, S_A, S_Vc)")
    ap.add_argument("--out", default=str(OUT_JSON), help="output JSON")
    a = ap.parse_args()
    chain, out_json = Path(a.chain), Path(a.out)
    s = json.load(open(SPREAD_JSON))
    ch = np.load(chain).astype(float)
    C = {"Omega": ch[:, 0], "S_L": ch[:, 2], "S_A": ch[:, 3], "S_Vc": ch[:, 4]}
    best = s["adopted_model"]
    R = best["coef"][0] + sum(c * C[k] for c, k in zip(best["coef"][1:], best["params"]))
    q = np.percentile(R, [16, 50, 84])
    qn = np.percentile(R + np.random.default_rng(SEED).normal(0, best["loo_rms"], len(R)), [16, 50, 84])
    chk = [m for m in s["linear_models"] if m["params"] == ["S_L", "S_A", "S_Vc"]][0]
    Rc = chk["coef"][0] + sum(c * C[k] for c, k in zip(chk["coef"][1:], chk["params"]))
    qc = np.percentile(Rc + np.random.default_rng(SEED).normal(0, chk["loo_rms"], len(Rc)), [16, 50, 84])
    out = dict(partial=False, chain=str(chain), k=s["k"], adopted_model=best, R_x1_adopted_no_scatter_q16_50_84=[float(x) for x in q],
               R_x1_adopted_q16_50_84=[float(x) for x in qn], check_S_L_S_A_S_Vc_model_q16_50_84=[float(x) for x in qc],
               adopted_chain_R_x1_q16_50_84=s["R_x1_adopted_q16_50_84"],
               adopted=f"linear fit in {'+'.join(best['params'])} from {SPREAD_JSON.name} (K = {s['k']} design points), the chain "
                       f"{chain.parent.name}/{chain.name} propagated, Gaussian scatter = leave-one-out rms ({best['loo_rms']:.3f} kpc) added")
    json.dump(out, open(out_json, "w"), indent=1)
    print(f"{chain.name}: R_x1 = {qn[1]:.2f} ({qn[0]:.2f} - {qn[2]:.2f}) kpc with the LOO scatter; without {q[1]:.2f} ({q[0]:.2f} - {q[2]:.2f}); "
          f"check with S_Vc in the model {qc[1]:.2f} ({qc[0]:.2f} - {qc[2]:.2f}); adopted chain "
          f"{s['R_x1_adopted_q16_50_84'][1]:.2f} ({s['R_x1_adopted_q16_50_84'][0]:.2f} - {s['R_x1_adopted_q16_50_84'][2]:.2f}) -> {out_json}")


if __name__ == "__main__":
    main()
