"""Is the one-pass selection fit of the stationarity reward self-consistent? (user, 2026-12-05: "rho_obs = S rho_true; what
is rho_true for you?")

In stationarity_reward_test.py / stationarity_reward_dr4.py the separable selection S = S_sky S_dist S_R is fitted (IPF) so
that S x rho_lib reproduces the data's sky, distance and R margins, with rho_lib = the observed library with ONE STAR PER
ORBIT (base weight 1 / tau0, tau0 = fraction of the orbit's snapshots at R < 8 kpc); the final sample weights are S / tau_i
with tau_i = <S> along orbit i. Because the orbits start at SELECTED stars, the consistent intrinsic density is
rho_true = sum_i rho_i / tau_i (each orbit weighted by its inverse observability), which depends on S itself. This
iterates to the fixed point -- fit S against the library with orbit weights 1/tau_i, recompute tau_i, refit -- and prints
the bar ratio A_lib / A_data (1-4 kpc) after each step, at points near the truth and in the weak-bar mode of the Hunter+24
mock, and at the DR4 (log P <= 2.6) best and slow points of both families.
Usage: python stationarity_weights_selfconsistency_check.py   -> results/stationarity_weights_selfconsistency_check.csv
"""
import json
import os

import numpy as np
import pandas as pd

import steady_state_likelihood as ssl
import selection
import stacked_orbit_bar_by_mode as so
from rescore_empirical_selection import data_lbdR
from stationarity_reward_test import a2_weighted, SEL
from common import ROOT, MOCK_DIR, RESULTS_DIR


def ratios(tr, phi, sigma_dm, dat, n_iter=8):
    t = ssl.times_for_traj(tr)
    K = 2
    i0 = np.abs(tr[:, 0, 2]) < so.ZMAX
    a_data = np.nanmean(a2_weighted(tr[i0, 0, 0], tr[i0, 0, 1], np.ones(i0.sum()))[SEL])
    ob, lbdR, nk = selection.observed_library(np.ascontiguousarray(tr), t, phi, sigma_dm, seed=11, n_draw=K)
    m = np.abs(ob[:, 2]) < so.ZMAX
    R0 = np.hypot(tr[:, 1:, 0], tr[:, 1:, 1])
    tau0 = np.clip(np.mean(R0 < ssl.R_SEL, axis=1), 1.0 / (tr.shape[1] - 1), 1.0)
    orb_w, out = 1.0 / tau0, []
    for _ in range(n_iter):
        tab = selection.empirical_tables(dat, lbdR, np.tile(np.repeat(orb_w, nk), K) / K, nside=32)
        Se = selection.evaluate_raw(tab, *lbdR)
        tau = np.clip(Se.reshape(K, len(tr), nk).mean(axis=(0, 2)), selection.TAU_FLOOR, None)
        tau = tau / np.median(tau)
        w = Se * np.tile(np.repeat(1.0 / tau, nk), K)
        out.append(np.nanmean(a2_weighted(ob[m, 0], ob[m, 1], w[m])[SEL]) / a_data)
        orb_w = 1.0 / tau
    return out, tau


def main():
    keep_dr4 = np.load(ROOT / "results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8__logp_le_2p6.npy")
    runs = os.environ.get("MIRA_DR4_RUNS", os.path.expanduser("~/mira_dr4_runs"))
    cases = [("H24 mock", "mw_hunter24_mock_from_osarg_ics", None, "results/mw_hunter24_mock_from_osarg_ics/design_copy_of_osarg.csv"),
             ("DR4 S22", "gaia_dr4_mira_lmcw0686_sormani22", keep_dr4, "results/gaia_dr4_mira_lmcw0686_sormani22/design.csv"),
             ("DR4 H24", "gaia_dr4_mira_lmcw0686_hunter24", keep_dr4, "results/gaia_dr4_mira_lmcw0686_sormani22/design.csv")]
    rows = []
    for lab, run, keep, dcsv in cases:
        meta = json.load(open(RESULTS_DIR / run / "run_meta.json"))
        dat = data_lbdR(MOCK_DIR / meta["mock"])
        if keep is not None:
            dat = tuple(np.asarray(a)[keep] for a in dat)
        d = pd.read_csv(ROOT / dcsv).set_index("idx")
        if lab == "H24 mock":
            near = d[(d.bar_frac.between(0.85, 1.15)) & (d.S.between(0.85, 1.15)) & (d.Omega_abs.between(30, 35))].index[:3].tolist()
            weak = d[(d.bar_frac < 0.6) & (d.Omega_abs.between(22, 30))].index[:3].tolist()
            pts = [(i, "near truth") for i in near] + [(i, "weak") for i in weak]
        elif lab == "DR4 S22":
            pts = [(553, "best"), (209, "fast best geo20"), (762, "slow/weak")]
        else:
            pts = [(175, "best plain"), (531, "fast"), (68, "slow best sym"), (821, "slow/weak")]
        for i, plab in pts:
            tr = np.asarray(np.load(f"{runs}/{run}/traj_{i:03d}.npy", mmap_mode="r"), dtype=float)
            if keep is not None:
                tr = tr[keep]
            p = d.loc[i]
            r, tau = ratios(tr, float(p.phi_b_deg), float(meta["sigma_DM"]), dat)
            rows.append(dict(case=lab, idx=i, point=plab, Omega=p.Omega_abs, bar_frac=p.bar_frac, ratio_one_pass=r[0],
                             ratio_self_consistent=r[-1], w_p05=np.percentile(1 / tau, 5), w_p95=np.percentile(1 / tau, 95)))
            print(f"{lab:8s} idx {i:3d} {plab:15s} Om {p.Omega_abs:5.1f} f {p.bar_frac:.2f}: one-pass {r[0]:.3f} -> "
                  + " ".join(f"{x:.3f}" for x in r[1:]) + f"; 1/tau 5-95%: {np.percentile(1 / tau, 5):.2f}-{np.percentile(1 / tau, 95):.2f}", flush=True)
    pd.DataFrame(rows).to_csv(RESULTS_DIR / "stationarity_weights_selfconsistency_check.csv", index=False)


if __name__ == "__main__":
    main()
