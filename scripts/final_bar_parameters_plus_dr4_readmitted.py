"""The Milky Way bar of the final fit (library + DR4-readmitted stars) in physical quantities, for the paper's Sect. 4 (user, 2026-12-17: "summarise
our results in the Milky Way, including the bar angle and pattern speed we recovered, the bar length in two definitions, length which A2/A0 fall
below 0.2 following most of the simulation definition, and dynamical length, and ... the bar strength in terms of |A2/A0|_max").

Chains (Hunter+24 bar4 + v_c library with the 2,827 readmitted stars, symmetrised chi2, 0.3 kpc rings, one |z| < 2 layer, scheme B at T1, +-30%
potential-bar prior; columns |Omega_b|, phi_b, S_L, S_A[, S_Vc]):
  results/gaia_dr4_mira_lmcw0686_hunter24_bar4_vc_phib15to30_plus_dr4_readmitted/chain_sym_r0.3_z2_dz2_B_vc_scale_{fixed_at_1,free}_with_potential_bar_prior.npy
Per posterior draw (N_DRAW, seed 17):
  A2/A0(R) of the model's MIDPLANE density (plot_bar_strength_profile_recovery.a2_over_a0, as panel (a) of the corner figure; total density,
    0.2 kpc grid 0.3-7.9 kpc): |A2/A0|_max, the radius of the maximum, and R_0.2, where A2/A0 first falls below 0.2 outside the maximum
    (linear interpolation);
  the same from the BARYON SURFACE density (potential_bar_strength_a2max_posterior.a2_profile, |z| < 3 kpc, 0.1 kpc grid), for comparison;
  R_CR: v_c(R)/R = Omega_b in the axisymmetric Hunter+24 potential times S_Vc (potential_family.load_axi("mw"));
  R_x1: the adopted linear model of the x1 dynamical length, 0.870 + 1.584 S_L + 1.370 S_A plus Gaussian scatter 0.324 kpc (its leave-one-out
    rms; bar_x1_dynamical_length_posterior_spread_hunter24_vc_model.py, fitted on x1 orbits of the library WITHOUT the readmitted stars);
  the corotation ratios R_CR / R_0.2 and R_CR / R_x1.
Also the published Hunter+24 bar (S_L = S_A = 1). Quantiles 16 / 50 / 84%.
--sample final_catalogue (added 2026-12-18; user: "Change the values accordingly to our last result"): the same for the chains of the
final catalogue's modelling sample (38,303; dr4_h24_bar4_vc_final_catalogue_sample.py), plus: the slow-mode share and its S_A without the
prior (S_Vc = 1), the best symmetrised chi2 and its number of data terms, T1 from the symmetrised jitter runs, and -Delta ln L of the best
design point per 3 km/s/kpc bin of Omega_b (as the Khoperskov+26 comparison of 2026-12-17).
Usage: python final_bar_parameters_plus_dr4_readmitted.py [--n 300] [--sample plus_dr4_readmitted | final_catalogue]
Output: results/final_bar_parameters_<sample>.{csv,txt}
"""
import argparse
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from common import RESULTS_DIR

RUNS = {"plus_dr4_readmitted": RESULTS_DIR / "gaia_dr4_mira_lmcw0686_hunter24_bar4_vc_phib15to30_plus_dr4_readmitted",
        "final_catalogue": RESULTS_DIR / "gaia_dr4_mira_lmcw0686_hunter24_bar4_vc_phib15to30_final_catalogue"}
CHAIN_NAMES = {"S_Vc = 1": "chain_sym_r0.3_z2_dz2_B_vc_scale_fixed_at_1_with_potential_bar_prior.npy",
               "S_Vc free": "chain_sym_r0.3_z2_dz2_B_vc_scale_free_with_potential_bar_prior.npy"}
X1_A, X1_L, X1_S, X1_SCAT = 0.870, 1.584, 1.370, 0.324


def crossing(R, a, level=0.2):
    k = int(np.nanargmax(a))
    for i in range(k, len(a) - 1):
        if a[i] >= level > a[i + 1]:
            return R[i] + (a[i] - level) / (a[i] - a[i + 1]) * (R[i + 1] - R[i])
    return np.nan


def profiles(SA_list):
    from plot_bar_strength_profile_recovery import a2_over_a0, R_GRID
    import potential_bar_strength_a2max_posterior as P
    import stacked_orbit_bar_by_mode as so
    out = []
    for S, f in SA_list:
        a = a2_over_a0("mw", f, S)
        b = P.a2_profile(so.baryons("mw", f, S))
        out.append((np.nanmax(a), R_GRID[np.nanargmax(a)], crossing(R_GRID, a), b.max(), P.RG[np.argmax(b)], crossing(P.RG, b)))
    return out


def r_cr(omega, svc, R, vc):
    """Corotation radius: S_Vc v_c(R) / R = Omega_b (v_c / R decreases monotonically on the grid)."""
    f = svc * vc / R
    return np.interp(-omega, -f, R)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=300)
    ap.add_argument("--sample", choices=list(RUNS), default="plus_dr4_readmitted")
    a = ap.parse_args()
    RUN = RUNS[a.sample]
    CHAINS = {k: RUN / v for k, v in CHAIN_NAMES.items()}
    OUT = RESULTS_DIR / f"final_bar_parameters_{a.sample}"
    from potential_family import load_axi
    pot = load_axi("mw")
    R = np.linspace(1.0, 15.0, 2801)
    vc = np.sqrt(R * -pot.force(np.column_stack([R, 0 * R, 0 * R]))[:, 0])
    rng = np.random.default_rng(17)
    rows, L = [], []
    with ProcessPoolExecutor(6) as ex:
        h24 = profiles([(1.0, 1.0)])[0]
        L.append(f"published Hunter+24 bar: midplane |A2/A0|_max {h24[0]:.3f} at R {h24[1]:.1f}, R_0.2 {h24[2]:.2f} kpc; surface density "
                 f"{h24[3]:.3f} at R {h24[4]:.1f}, R_0.2 {h24[5]:.2f} kpc; v_c(8.122) {np.interp(8.122, R, vc):.1f} km/s")
        for lab, f in CHAINS.items():
            ch = np.load(f)
            idx = rng.choice(len(ch), a.n, replace=False)
            d = ch[idx]
            svc = d[:, 4] if d.shape[1] > 4 else np.ones(len(d))
            jobs = [[(d[i, 2], d[i, 3]) for i in range(k, len(d), 6)] for k in range(6)]
            res = list(ex.map(profiles, jobs))
            prof = np.empty((len(d), 6))
            for k in range(6):
                prof[k::6] = np.array(res[k])
            rcr = np.array([r_cr(d[i, 0], svc[i], R, vc) for i in range(len(d))])
            rx1 = X1_A + X1_L * d[:, 2] + X1_S * d[:, 3] + rng.normal(0, X1_SCAT, len(d))
            q = dict(Omega_b=ch[:, 0], phi_b=ch[:, 1], S_L=ch[:, 2], S_A=ch[:, 3], S_Vc=ch[:, 4] if ch.shape[1] > 4 else np.ones(len(ch)),
                     vc_R0=(ch[:, 4] if ch.shape[1] > 4 else np.ones(len(ch))) * np.interp(8.122, R, vc),
                     A2max_mid=prof[:, 0], R_A2max_mid=prof[:, 1], R_0p2_mid=prof[:, 2],
                     A2max_surf=prof[:, 3], R_A2max_surf=prof[:, 4], R_0p2_surf=prof[:, 5],
                     R_CR=rcr, R_x1=rx1, CR_over_R0p2=rcr / prof[:, 2], CR_over_Rx1=rcr / rx1)
            L.append(f"\n{lab} ({len(ch):,} samples; derived quantities from {a.n} draws):")
            for k, v in q.items():
                v = np.asarray(v, float)
                v = v[np.isfinite(v)]
                p16, p50, p84 = np.percentile(v, [16, 50, 84])
                rows.append(dict(model=lab, quantity=k, p16=p16, p50=p50, p84=p84, n=len(v)))
                L.append(f"  {k:14s} {p50:8.3f}  (16-84%: {p16:.3f} - {p84:.3f})  [+{p84 - p50:.3f} / -{p50 - p16:.3f}]  n {len(v)}")
            L.append(f"  share R_CR/R_0.2 > 1.4 (slow): {np.mean(rcr / prof[:, 2] > 1.4):.2f}; R_CR/R_x1 > 1.4: {np.mean(rcr / rx1 > 1.4):.2f}")
    # extras: slow mode without the prior, best chi2, T1, -Delta ln L per Omega_b bin
    ch = np.load(RUN / "chain_sym_r0.3_z2_dz2_B_vc_scale_fixed_at_1.npy")
    slow = ch[:, 0] < 30
    L.append(f"\nno prior, S_Vc = 1 ({len(ch):,}): share Omega_b < 30: {slow.mean():.2f}; median S_A there {np.median(ch[slow, 3]):.2f}; "
             f"median S_A overall {np.median(ch[:, 3]):.2f}; median Omega_b {np.median(ch[:, 0]):.2f}")
    ev = pd.read_csv(RUN / "evals_sym.csv")
    b = ev["chi2_B_r0.3_z2_dz2"].idxmin()
    L.append(f"best symmetrised chi2 (B, 0.3 kpc rings): idx {int(ev.idx[b])}, chi2 {ev.loc[b, 'chi2_B_r0.3_z2_dz2']:.2f}, ndata "
             f"{int(ev.loc[b, 'ndata_B_r0.3_z2_dz2'])}; Omega {ev.Omega_abs[b]:.2f}, bar_frac {np.exp(ev.lnf[b]):.3f}, S {np.exp(ev.lnS[b]):.3f}")
    jit = pd.read_csv(RUN / "chi2_jitter_sym.csv")
    jj = jit[(jit.grid.astype(str) == "_r0.3_z2_dz2") & (jit.scheme == "B")].sort_values("run")
    T1 = float(np.std(jj.chi2.values[1:] - jj.chi2.values[0], ddof=1))     # the pipeline's definition (dr4_h24_bar4_vc_search.py)
    L.append(f"T1 (pipeline definition: std of chi2 - chi2(run 0) over the {len(jj) - 1} perturbed runs, scheme B, 0.3 kpc rings): {T1:.2f}")
    allowed = np.exp(ev.lnf) >= 0                                       # every design point
    for lo in range(15, 45, 3):
        m = (ev.Omega_abs >= lo) & (ev.Omega_abs < lo + 3)
        L.append(f"  Omega_b {lo}-{lo + 3}: best chi2 {ev.loc[m, 'chi2_B_r0.3_z2_dz2'].min():.2f}; -Delta ln L "
                 f"{(ev.loc[m, 'chi2_B_r0.3_z2_dz2'].min() - ev.loc[b, 'chi2_B_r0.3_z2_dz2']) / (2 * T1):.1f} ({int(m.sum())} points)")
    pd.DataFrame(rows).to_csv(OUT.with_suffix(".csv"), index=False)
    txt = "\n".join(L)
    OUT.with_suffix(".txt").write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
