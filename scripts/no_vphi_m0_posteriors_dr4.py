"""Exploration (user, 2026-12-07): the posterior WITHOUT <v_phi> m=0 in the metric, for Hunter+24 and Sormani+22; and the chi2 of the
<v_phi> m=0 term itself -- which family fits the Miras' mean rotation better? ("do we want the v_phi m=0 mode to play such an important
role in the posterior, as it must depend a lot on the v_c of the galaxy and we are not even modelling this?").

DR4 Miras (log P <= 2.6), solar frame fixed, regular grid (0.3 kpc rings, one |z| < 2 layer), PLAIN library (its per-point coefficients
coef_lib are saved; the symmetrised library's are not), sfratio K = 10.
Metrics: B = scheme B (20 rings x [<v_R> m2,4 | <v_phi> m0,2,4 | sigma_R^2 m2,4 | sigma_phi^2 m2,4], 340 data);
         B_no_vphi_m0 = the same without <v_phi> m0 (320 data).
Per design point (832 per family): chi2 of both from coef_lib and the data fit (B is checked against the saved chi2), and the stand-alone
chi2 of <v_phi> m0 (20 rings, its own 1 x 1 variance per ring -> N = 20).
T1 per metric: the 41 jitter libraries (~/mira_dr4_runs/jitter_traj_dr4_mira_lmcw_<fam>, around idx 175 / 553, perturbations of
chi2_jitter_per_grid.py) re-fitted on this grid (library_fit_empirical) and scored; B must reproduce the saved jitter chi2.
Posteriors: pipeline emulator + emcee (stationarity_ratio_prior_posteriors.sample), chi2 only; corners B | B without <v_phi> m0.
Usage: python no_vphi_m0_posteriors_dr4.py -> results/no_vphi_m0_posteriors_dr4.{csv,txt}, figures/dr4_posterior_without_vphi_m0_<family>.png
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
import h5py

import steady_state_likelihood as ssl
import test1_nbody_qmc_focused_fourier_stars as fs
import test1_gp_emulator as ge
import stationarity_ratio_prior_posteriors as srp
from rescore_empirical_selection import data_lbdR, library_fit_empirical
from rescore_symmetrized import rotation
from chi2_jitter_small_perturbations import RANDOM_WIDTH
from common import ROOT, MOCK_DIR, RESULTS_DIR, BAR_ANGLE_DEG

FAMS = {"dr4_h24": ("hunter24", "h24", 175, "Hunter+24"), "dr4_s22": ("sormani22", "s22", 553, "Sormani+22")}
B = "fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024"
TAG = "_r0.3_z2_dz2_logp_le_2p6"
MOCK = MOCK_DIR / "gaia_dr4_mira_lmcw0686_observed_R8.hdf5"
MASK = ROOT / "results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8__logp_le_2p6.npy"
RUNS = Path(os.environ.get("MIRA_DR4_RUNS", Path.home() / "mira_dr4_runs"))
KEYS = ["Omega_abs", "phi_b_deg", "S", "bar_frac"]


def metrics(cd, cl, cov, valid):
    """chi2 of B, of B without <v_phi> m0 (joint covariance, Hartlap), and the stand-alone <v_phi> m0 chi2 (per-ring variance)."""
    n_ring, spec = fs.SCHEMES[B]
    sp_b = [f * fs.NK + k for f, t in spec.items() for k in t]
    sp_n = [i for i in sp_b if i != 1 * fs.NK + 0]
    i_m0 = 1 * fs.NK + 0
    out = np.zeros(3)
    for r in range(n_ring):
        i = r * fs.NL
        if not valid[i]:
            continue
        d = (cd[i] - cl[i]).reshape(-1)
        for j, idx in enumerate((sp_b, sp_n)):
            h = (fs.N_BOOT - len(idx) - 2) / (fs.N_BOOT - 1)
            out[j] += h * float(d[idx] @ np.linalg.solve(cov[i][np.ix_(idx, idx)], d[idx]))
        out[2] += d[i_m0] ** 2 / cov[i][i_m0, i_m0]
    return out


def main():
    import matplotlib.pyplot as plt
    with h5py.File(MOCK, "r") as f:
        stars = np.column_stack([f[c][:] for c in ("x", "y", "z", "vx", "vy", "vz")]).astype(float)
        sigma_dm = float(f.attrs["sigma_DM"])
    keep = np.load(MASK)
    w = stars[keep]
    dat = tuple(np.asarray(a)[keep] for a in data_lbdR(MOCK))
    boot = np.random.default_rng(fs.SEED).multinomial(len(w), np.full(len(w), 1 / len(w)), size=fs.N_BOOT).astype(float)
    fs.set_grid(0.3, 2.0, 2.0, None)
    cd0, cov0, _, ok = fs.data_fit(w, BAR_ANGLE_DEG, boot)
    cd0f = cd0.reshape(fs.NB, -1)
    rows = []
    for case, (fam, short, jidx, lab) in FAMS.items():
        ev = pd.read_csv(RESULTS_DIR / f"gaia_dr4_mira_lmcw0686_{fam}_logp_le_2p6" / "evals.csv")
        ev = ev[ev.kind == "qmc"].reset_index(drop=True)
        col = f"chi2_{B}_sfratio{TAG}"
        M = np.zeros((len(ev), 3))
        for n, p in ev.iterrows():
            z = np.load(RUNS / f"gaia_dr4_mira_lmcw0686_{fam}" / f"sfratio{TAG}_{int(p.idx):03d}.npz")
            T = rotation(float(p.phi_b_deg) - BAR_ANGLE_DEG)
            cd = (cd0f @ T.T).reshape(fs.NB, 6, -1)
            cov = np.einsum("ij,bjk,lk->bil", T, cov0, T)
            cl = z["coef_lib"]
            valid = ok & np.all(np.isfinite(cd), axis=(1, 2)) & np.all(np.isfinite(cl), axis=(1, 2))
            M[n] = metrics(cd, cl, cov, valid)
        dmax = np.max(np.abs(M[:, 0] - ev[col].values))
        print(f"\n=== {lab}: scheme-B chi2 recomputed for {len(ev)} points, max |difference to the saved| {dmax:.2e}", flush=True)
        ev["chi2_B"], ev["chi2_no_m0"], ev["chi2_vphi_m0_alone"] = M[:, 0], M[:, 1], M[:, 2]
        # T1 per metric from the jitter libraries
        design = ev.set_index("idx")
        best = design.loc[jidx, KEYS].copy()
        rng = np.random.default_rng(2123)
        J = []
        ssl.ACCURACY = 1e-5
        for r in range(41):
            q = best.copy()
            if r:
                for k, wdt in RANDOM_WIDTH.items():
                    q[k] = q[k] + wdt * rng.standard_normal()
            tr = np.ascontiguousarray(np.load(RUNS / f"jitter_traj_dr4_mira_lmcw_{short}" / f"traj_{r:03d}.npy")[keep])
            cl, _ = library_fit_empirical(tr, float(q.phi_b_deg), sigma_dm, dat, ok)
            cl = (cl.reshape(fs.NB, -1) @ fs.rotation(BAR_ANGLE_DEG - float(q.phi_b_deg)).T).reshape(fs.NB, 6, fs.NK)
            valid = ok & np.all(np.isfinite(cd0), axis=(1, 2)) & np.all(np.isfinite(cl), axis=(1, 2))
            J.append(metrics(cd0, cl, cov0, valid))
        J = np.array(J)
        jsaved = pd.read_csv(RESULTS_DIR / f"chi2_jitter_per_grid_dr4_mira_lmcw_{short}_logp_le_2p6.csv")
        jsaved = jsaved[jsaved.grid == "_r0.3_z2_dz2"].chi2.values
        T1 = np.std(J[1:] - J[0], axis=0, ddof=1)
        print(f"   jitter: scheme-B chi2 vs saved, max |diff| {np.max(np.abs(J[:, 0] - jsaved)):.2e}; T1: B {T1[0]:.2f} (saved "
              f"{np.std(jsaved[1:] - jsaved[0], ddof=1):.2f}), without <v_phi> m0 {T1[1]:.2f}", flush=True)
        # the <v_phi> m0 fit itself
        wpost = np.exp(-(ev.chi2_B - ev.chi2_B.min()) / (2 * T1[0]))
        ib = int(ev.chi2_B.idxmin())
        slow, fast = ev[ev.Omega_abs < 29].chi2_B.idxmin(), ev[ev.Omega_abs > 31].chi2_B.idxmin()
        print(f"   stand-alone <v_phi> m0 chi2 (20 rings): best point (idx {int(ev.idx[ib])}, Omega {ev.Omega_abs[ib]:.1f}) {ev.chi2_vphi_m0_alone[ib]:.1f}; "
              f"best slow (Omega {ev.Omega_abs[slow]:.1f}) {ev.chi2_vphi_m0_alone[slow]:.1f}; best fast (Omega {ev.Omega_abs[fast]:.1f}) "
              f"{ev.chi2_vphi_m0_alone[fast]:.1f}; posterior-weighted mean (scheme B, T1) {np.average(ev.chi2_vphi_m0_alone, weights=wpost):.1f}; "
              f"minimum over the design {ev.chi2_vphi_m0_alone.min():.1f}", flush=True)
        ev.to_csv(RESULTS_DIR / f"no_vphi_m0_chi2_dr4_{short}.csv", index=False)
        # posteriors
        ge.use_run(f"gaia_dr4_mira_lmcw0686_{fam}_logp_le_2p6")
        u = ge.to_unit(ev)
        chains = []
        for j, (vtag, vlab) in enumerate((("B", "scheme B (with <v_φ> m0), plain library"), ("no_vphi_m0", "WITHOUT <v_φ> m0, plain library"))):
            x = ev.chi2_B.values if j == 0 else ev.chi2_no_m0.values
            ch = srp.sample(u, -(x - x.min()) / (2 * T1[j]))
            np.save(RESULTS_DIR / f"no_vphi_m0_chain_dr4_{short}_{vtag}.npy", ch)
            chains.append((f"{vlab}, T1 {T1[j]:.1f}", ch))
            q = np.percentile(ch, [16, 50, 84], axis=0)
            row = dict(family=lab, metric=vtag, T1=T1[j], slow_share=float(np.mean(ch[:, 0] < 30)), weak_share=float(np.mean(ch[:, 3] < 0.7)))
            for i, k in enumerate(KEYS):
                row[f"{k}_p16"], row[f"{k}_p50"], row[f"{k}_p84"] = q[:, i]
            rows.append(row)
            print(f"   {vlab:42s}: Omega {q[1, 0]:.2f} ({q[0, 0]:.2f}-{q[2, 0]:.2f}) | phi {q[1, 1]:.1f} | S {q[1, 2]:.2f} ({q[0, 2]:.2f}-{q[2, 2]:.2f}) | "
                  f"bar_frac {q[1, 3]:.2f} ({q[0, 3]:.2f}-{q[2, 3]:.2f}) | Omega < 30 {row['slow_share']:.2f}, bar_frac < 0.7 {row['weak_share']:.2f}", flush=True)
        D = dict(label=f"DR4 Miras (log P ≤ 2.6), {lab}, solar frame fixed, plain library", truth=None)
        srp.corner_pair(case, D, chains, T1[0], name=f"dr4_posterior_without_vphi_m0_{fam}")
    pd.DataFrame(rows).to_csv(RESULTS_DIR / "no_vphi_m0_posteriors_dr4.csv", index=False)


if __name__ == "__main__":
    main()
