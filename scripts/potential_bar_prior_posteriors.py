"""A prior on the POTENTIAL's bar strength relative to the observed Miras' bar (user, 2026-12-07: "what if we put a prior that the bar
strength of the potential must be within +-30% of the observed Mira? What would Sormani+22 and Hunter+24 give me?").

Prior: 0.7 <= A2_potential(bar_frac, S) / A2_tracers(phi_b) <= 1.3, with
  A2_potential = bar-aligned A2/A0 (1-4 kpc rings, |z| < 3) of the trial potential's baryon surface density, measured about the
                 potential's own bar axis (stacked_orbit_bar_by_mode.model_a2 with files_bar_angle_deg), tabulated on a 14 x 12 grid in
                 (bar_frac, S) over the run's box and interpolated;
  A2_tracers   = the same statistic of the observed tracers in the trial bar frame (a_data of the design points, smoothed and
                 interpolated in phi_b).
At the truth of the 25 G < 16 mocks this ratio is 1.10, range 0.79-1.27 (potential_vs_tracer_bar_strength_at_truth_suite.py), so
+-30% keeps every truth. Deterministic (no emulator). Likelihood: kinematic chi2 on the regular grid (0.3 kpc rings, one |z| < 2
layer) at its own T1, as stationarity_ratio_prior_posteriors.py (same data, emulator, sampler).
Cases: t7_g16, au18_g16 (bias check), dr4_s22, dr4_h24 (solar frame fixed, symmetrised chi2).
Variants: chi2 only | + potential-bar prior | + potential-bar prior AND the stationarity-ratio prior 0.7-1 (numbers only).
Usage: python potential_bar_prior_posteriors.py [--cases ...] [--lo 0.7 --hi 1.3]
Output: results/potential_bar_prior_posteriors.{csv,txt}, results/potential_bar_prior_chain_<case>_<variant>.npy,
        figures/potential_bar_prior_0p7_to_1p3_corner_regular_grid_<case>.png (chi2 only | + potential-bar prior)
"""
import argparse

import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator

import test1_gp_emulator as ge
import stacked_orbit_bar_by_mode as so
import stationarity_ratio_prior_posteriors as srp
from stationarity_reward_test import SEL
from common import RESULTS_DIR

KEYS = ["Omega_abs", "phi_b_deg", "S", "bar_frac"]
GALAXY = {"t7_g16": "nbody", "au18_g16": "au18", "dr4_s22": "sormani22", "dr4_h24": "mw"}


def potential_table(galaxy):
    box = ge.from_unit(np.array([[0, 0, 0, 0], [1, 1, 1, 1]]))
    F = np.linspace(box[0, 3], box[1, 3], 14)
    S = np.linspace(box[0, 2], box[1, 2], 12)
    T = np.array([[float(np.mean(so.model_a2(so.baryons(galaxy, f, s), so.files_bar_angle_deg(galaxy))[SEL])) for s in S] for f in F])
    return RegularGridInterpolator((F, S), T, bounds_error=False, fill_value=None)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cases", nargs="+", default=["t7_g16", "au18_g16", "dr4_s22", "dr4_h24"])
    ap.add_argument("--lo", type=float, default=0.7)
    ap.add_argument("--hi", type=float, default=1.3)
    a = ap.parse_args()
    srp.LO_R, srp.HI_R = 0.7, 1.0                                    # the stationarity-ratio prior of the third variant
    tag = f"{a.lo:g}_to_{a.hi:g}".replace(".", "p")
    rows = []
    for case in a.cases:
        D = srp.load(case)
        ge.use_run(D["run"])
        u = ge.to_unit(D["tr"])
        T1 = float(np.std(D["jit"].chi2.values[1:] - D["jit"].chi2.values[0], ddof=1))
        y = -(D["chi2"] - D["chi2"].min()) / (2 * T1)
        pot = potential_table(GALAXY[case])
        tr = D["tr"]
        o = np.argsort(tr.phi_b_deg.values)
        a_sm = pd.Series(tr.a_data.values[o]).rolling(25, center=True, min_periods=1).median().values
        a_trc = lambda phi: np.interp(phi, tr.phi_b_deg.values[o], a_sm)

        def pratio(q):
            p = ge.from_unit(np.atleast_2d(q))
            return pot(np.column_stack([p[:, 3], p[:, 2]])) / a_trc(p[:, 1])

        ok = lambda q: a.lo <= float(pratio(q)[0]) <= a.hi
        r_design = pratio(u)
        print(f"\n=== {case}: {len(u)} design points, T1 {T1:.2f}; potential/tracer bar over the design {np.percentile(r_design, 5):.2f}-"
              f"{np.percentile(r_design, 95):.2f} (5-95%); inside [{a.lo:g}, {a.hi:g}]: {np.mean((r_design >= a.lo) & (r_design <= a.hi)):.2f}", flush=True)
        if D["truth"]:
            t = D["truth"]
            tq = ge.to_unit(pd.DataFrame([dict(Omega_abs=t[0], phi_b_deg=t[1], S=t[2], bar_frac=t[3])]))
            print(f"   at the truth: potential/tracer bar {float(pratio(tq[0])[0]):.2f}", flush=True)
        lnr_emu = ge.Emulator(u, np.log(D["ratio"]))
        chains = []
        for vtag, lab, kw in (("chi2_only", "kinematic χ² only", dict()),
                              ("potbar_prior", f"χ² + prior {a.lo:g} ≤ A2_potential / A2_Miras ≤ {a.hi:g}", dict(extra_ok=ok)),
                              ("potbar_and_ratio_prior", f"+ stationarity ratio 0.7–1 as well", dict(extra_ok=ok, lnr_emu=lnr_emu))):
            ch = srp.sample(u, y, **kw)
            np.save(RESULTS_DIR / f"potential_bar_prior_chain_{case}_{vtag}_{tag}.npy", ch)
            if vtag != "potbar_and_ratio_prior":
                chains.append((lab, ch))
            q = np.percentile(ch, [16, 50, 84], axis=0)
            pr = pratio(ge.to_unit(pd.DataFrame(ch[::10], columns=KEYS)))
            row = dict(case=case, variant=vtag, T1=T1, weak_share=float(np.mean(ch[:, 3] < 0.7)), slow_share=float(np.mean(ch[:, 0] < 30)),
                       potbar_ratio_p50=float(np.median(pr)), potbar_outside=float(np.mean((pr < a.lo) | (pr > a.hi))))
            for i, k in enumerate(KEYS):
                row[f"{k}_p16"], row[f"{k}_p50"], row[f"{k}_p84"] = q[:, i]
                if D["truth"]:
                    row[f"{k}_in68"] = bool(q[0, i] <= D["truth"][i] <= q[2, i])
            rows.append(row)
            ins = lambda i: ("" if not D["truth"] else (" in" if row[f"{KEYS[i]}_in68"] else " OUT"))
            print(f"  {lab:52s}: Omega {q[1, 0]:.2f} ({q[0, 0]:.2f}-{q[2, 0]:.2f}){ins(0)} | phi {q[1, 1]:.1f}{ins(1)} | S {q[1, 2]:.2f} "
                  f"({q[0, 2]:.2f}-{q[2, 2]:.2f}){ins(2)} | bar_frac {q[1, 3]:.2f} ({q[0, 3]:.2f}-{q[2, 3]:.2f}){ins(3)} | weak {row['weak_share']:.2f}, "
                  f"Omega<30 {row['slow_share']:.2f} | potential/tracer bar {row['potbar_ratio_p50']:.2f}, outside {row['potbar_outside']:.2f}", flush=True)
        srp.corner_pair(case, D, chains, T1, name=f"potential_bar_prior_{tag}_corner_regular_grid_{case}")
    pd.DataFrame(rows).to_csv(RESULTS_DIR / f"potential_bar_prior_posteriors_{tag}.csv", index=False)


if __name__ == "__main__":
    main()
