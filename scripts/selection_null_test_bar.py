"""Can the selection weights FAKE a bar? Null test of the stationarity reward (user, 2026-12-05: "if we allow S to be
arbitrary it could fit the observed density anyway ... not a valid constraint any more?").

Take a library and destroy its bar: every stacked sample (t 0.30-1.0 Gyr) is rotated about z by an independent uniform
random angle, so the library is exactly axisymmetric (its bar-aligned A2 = 0 up to noise). Observe it as the pipeline does
(K = 2 distance draws), then weight it with each selection model fitted to the BARRED data, and measure the bar-aligned
A2/A0 (1-4 kpc, |z| < 3) of the weighted library relative to the data's:
  none         unweighted                                     -> ~0 (no bar)
  sfratio      S = rho_data / rho_lib per (HEALPix nside 32 x 1 kpc distance) cell, the chi2 pipeline's weights
  separable    S = S_sky S_dist S_R by IPF to the data's margins, nside 32 / 16 / 8 (self-consistent orbit weights)
The fraction of the data's bar a model reproduces from a bar-less library is what that selection model can fake; the
stationarity reward only constrains the bar through the remaining part. The same is done for the real library (bar kept).
Points: DR4 log P <= 2.6, Sormani+22 idx 553 (best) and Hunter+24 idx 175 (best); the Hunter+24 steady-state mock idx 47.
Usage: python selection_null_test_bar.py  -> results/selection_null_test_bar.csv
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


def rotate_random(tr, rng):
    """Rotate every (orbit, snapshot) sample about z by its own uniform random angle (positions and velocities)."""
    a = rng.uniform(0, 2 * np.pi, size=tr.shape[:2])
    c, s = np.cos(a), np.sin(a)
    out = tr.copy()
    out[..., 0], out[..., 1] = c * tr[..., 0] - s * tr[..., 1], s * tr[..., 0] + c * tr[..., 1]
    out[..., 3], out[..., 4] = c * tr[..., 3] - s * tr[..., 4], s * tr[..., 3] + c * tr[..., 4]
    out[:, 0] = tr[:, 0]                                    # t = 0 (the observed stars) untouched; not in the library
    return out


def weights(model, tr, ob, lbdR, nk, dat, K):
    n = len(tr)
    R0 = np.hypot(tr[:, 1:, 0], tr[:, 1:, 1])
    tau0 = np.clip(np.mean(R0 < ssl.R_SEL, axis=1), 1.0 / (tr.shape[1] - 1), 1.0)
    if model == "none":
        return np.ones(len(ob))
    if model == "sfratio":
        tab = selection.ratio_tables(dat, lbdR, np.tile(np.repeat(1.0 / tau0, nk), K) / K, nside=32, d_bin=1.0)
        Se = selection.evaluate_ratio(tab, *lbdR)
        tau = np.clip(Se.reshape(K, n, nk).mean(axis=(0, 2)), selection.TAU_FLOOR, None)
        return Se * np.tile(np.repeat(1.0 / tau, nk), K)
    nside = int(model.split("_")[1])
    orb_w = 1.0 / tau0
    for _ in range(6):                                      # self-consistent orbit weights 1 / tau_i
        tab = selection.empirical_tables(dat, lbdR, np.tile(np.repeat(orb_w, nk), K) / K, nside=nside)
        Se = selection.evaluate_raw(tab, *lbdR)
        tau = np.clip(Se.reshape(K, n, nk).mean(axis=(0, 2)), selection.TAU_FLOOR, None)
        tau = tau / np.median(tau)
        orb_w = 1.0 / tau
    return Se * np.tile(np.repeat(1.0 / tau, nk), K)


def main():
    keep = np.load(ROOT / "results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8__logp_le_2p6.npy")
    runs = os.environ.get("MIRA_DR4_RUNS", os.path.expanduser("~/mira_dr4_runs"))
    cases = [("DR4 Sormani+22 idx 553", "gaia_dr4_mira_lmcw0686_sormani22", 553, keep, "results/gaia_dr4_mira_lmcw0686_sormani22/design.csv"),
             ("DR4 Hunter+24 idx 175", "gaia_dr4_mira_lmcw0686_hunter24", 175, keep, "results/gaia_dr4_mira_lmcw0686_sormani22/design.csv"),
             ("H24 mock idx 47 (near truth)", "mw_hunter24_mock_from_osarg_ics", 47, None, "results/mw_hunter24_mock_from_osarg_ics/design_copy_of_osarg.csv")]
    models = ["none", "sfratio", "separable_32", "separable_16", "separable_8"]
    rows = []
    for lab, run, idx, kp, dcsv in cases:
        meta = json.load(open(RESULTS_DIR / run / "run_meta.json"))
        dat = data_lbdR(MOCK_DIR / meta["mock"])
        tr = np.asarray(np.load(f"{runs}/{run}/traj_{idx:03d}.npy", mmap_mode="r"), dtype=float)
        if kp is not None:
            dat, tr = tuple(np.asarray(a)[kp] for a in dat), tr[kp]
        p = pd.read_csv(ROOT / dcsv).set_index("idx").loc[idx]
        i0 = np.abs(tr[:, 0, 2]) < so.ZMAX
        a_data = np.nanmean(a2_weighted(tr[i0, 0, 0], tr[i0, 0, 1], np.ones(i0.sum()))[SEL])
        for lib, trl in (("real library", tr), ("bar destroyed (random azimuths)", rotate_random(tr, np.random.default_rng(5)))):
            K = 2
            ob, lbdR, nk = selection.observed_library(np.ascontiguousarray(trl), ssl.times_for_traj(trl), float(p.phi_b_deg),
                                                      float(meta["sigma_DM"]), seed=11, n_draw=K)
            m = np.abs(ob[:, 2]) < so.ZMAX
            for mod in models:
                w = weights(mod, trl, ob, lbdR, nk, dat, K)
                a = np.nanmean(a2_weighted(ob[m, 0], ob[m, 1], w[m])[SEL])
                rows.append(dict(case=lab, library=lib, selection_model=mod, A_data=a_data, A_lib=a, ratio=a / a_data))
                print(f"{lab:30s} {lib:32s} {mod:13s}: A_lib {a:+.3f}  / A_data {a_data:.3f} = {a / a_data:+.2f}", flush=True)
    pd.DataFrame(rows).to_csv(RESULTS_DIR / "selection_null_test_bar.csv", index=False)


if __name__ == "__main__":
    main()
