"""Stationarity reward with the observational selection forward-modelled, tested on mocks with a known truth (user,
2026-12-05: test the stationarity idea on t = 7 and Au18; "the raw data has a distance selection function that produces
selection features in the sample distribution that propagate to the rewarding matrix -- how do you account for that?").

The reward compares the bar-aligned A2/A0 (sum cos 2 phi / N of four-fold symmetrised positions, |z| < 3, mean of the
1-4 kpc rings) of the observed tracers with that of their stacked orbits (t 0.30-1.0 Gyr) observed the same way
(selection.observed_library, distance-modulus draws from the Sun, K = 2):
    reward = -0.5 [ln(A_lib / A_data) / tau]^2,   added to y = -(chi2 - min) / (2 T1) before the emulator.
The selection problem: the data's positions carry the survey selection (sky, distance, R), which is heliocentric. A
distance-limited sphere around the Sun has an m = 2 part aligned with the Sun-GC line, 20-30 deg from the bar, so it
projects onto the bar-aligned A2. Phase mixing erases it in the stacked orbits, so the two A2 differ even at the truth.
Forward model: weight each observed library sample by a SEPARABLE heliocentric selection S_sky(l, b) S_dist(d) S_R(R)
fitted to the data's margins by iterative proportional fitting (selection.empirical_tables, the pipeline's 'ipf'
estimator), normalised per orbit (S / tau_orbit, as in the likelihood). A separable heliocentric function reproduces the
survey's sky footprint and distance (and R) completeness, but cannot manufacture a Galactocentric bar (the 3-D joint
distribution is not fitted). Two variants are measured at every design point:
    "plain":     unweighted observed library samples (2026-12-05 first test);
    "selection": the same samples weighted by the separable selection fit.
Cases (CASES below): the Hunter+24 steady-state mock (its "selection" is a density match to OSARG in Galactocentric x, y,
z -- NOT heliocentric, a hard case), and the t = 7 N-body and Au18 mocks of the G < 16 suite (built with a separable
S_sky S_dist S_R, the case the forward model is made for).
Usage: python stationarity_reward_test.py --case h24mock --measure [--stride N --offset k] ; ... --posterior
Output: results/stationarity_reward_<case>.csv, results/stationarity_reward_<case>_posteriors.csv,
        figures/stationarity_reward_test_<case>.png
"""
import argparse
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import h5py

from common import ROOT, MOCK_DIR, RESULTS_DIR, set_style, savefig, INK, INK_2, ACCENT, BLUE_RAMP
import steady_state_likelihood as ssl
import selection
import stacked_orbit_bar_by_mode as so
from rescore_empirical_selection import data_lbdR

CASES = {
    "h24mock": dict(run="mw_hunter24_mock_from_osarg_ics", design="results/mw_hunter24_mock_from_osarg_ics/design_copy_of_osarg.csv",
                    jitter="h24mock", truth=dict(Omega_abs=32.5, phi_b_deg=25.0, S=1.0, bar_frac=1.0),
                    label="steady-state OSARG-like mock in Hunter+24 (selection: density match to OSARG in x, y, z)"),
    "t7_g16": dict(run="test2_t7_sf_12p5pct_g16_axifix", design=None, jitter="nbody_g16_axifix",
                   truth=dict(Omega_abs=25.20, phi_b_deg=27.0, S=1.0, bar_frac=1.0),
                   label="t = 7 N-body mock, G < 16, corrected family (separable heliocentric selection)"),
    # truth: the run is in Au18's OWN family (galaxy au18, axi fixed), so bar_frac 1 and S 1 are the truth, phi_b 27 deg, and
    # Omega_b = run_meta omega_truth (our Dehnen measurement, 36.27) -- as run_test2_g16_grid_strategies.sh (fixed 2026-12-07)
    "au18_g16": dict(run="test2_au18_sf_12p5pct_g16_axifix", design=None, jitter="au18_g16_axifix",
                     truth=dict(Omega_abs=36.27154723331446, phi_b_deg=27.0, S=1.0, bar_frac=1.0),
                     label="Au18 Auriga mock, G < 16, own family (separable heliocentric selection)"),
}
B = "fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024"
SEL = (so.RC > 1.0) & (so.RC < 4.0)
TAUS = (0.1, 0.2)


def a2_weighted(x, y, w):
    """Bar-aligned A2/A0 per ring of the four-fold symmetrised, weighted points (the cos 2 phi sum is fold-invariant)."""
    R, ph = np.hypot(x, y), np.arctan2(y, x)
    k = np.digitize(R, so.R_EDGES) - 1
    ok = (k >= 0) & (k < len(so.RC))
    n = np.bincount(k[ok], w[ok], len(so.RC))
    c = np.bincount(k[ok], (w * np.cos(2 * ph))[ok], len(so.RC))
    with np.errstate(invalid="ignore", divide="ignore"):
        return c / n


def setup(case):
    c = CASES[case]
    meta = json.load(open(RESULTS_DIR / c["run"] / "run_meta.json"))
    runs = Path(os.environ.get("MIRA_DR4_RUNS", Path.home() / "mira_dr4_runs")) / c["run"]
    if c["design"]:
        design = pd.read_csv(ROOT / c["design"])
    else:
        from test2b_qmc_distance_error_run import load_design
        design, _ = load_design(meta["galaxy"], meta.get("design_csv") and ROOT / meta["design_csv"])
    return c, meta, runs, design


def measure(case, stride, offset):
    c, meta, runs, design = setup(case)
    sigma_dm = float(meta["sigma_DM"])
    dat = data_lbdR(MOCK_DIR / meta["mock"])
    for _, p in design.iterrows():
        i = int(p.idx)
        out = runs / f"stationarity_{i:03d}.npz"
        if i % stride != offset or out.exists() or not (runs / f"traj_{i:03d}.npy").exists():
            continue
        tr = np.asarray(np.load(runs / f"traj_{i:03d}.npy", mmap_mode="r"), dtype=float)
        t = ssl.times_for_traj(tr)
        i0 = np.abs(tr[:, 0, 2]) < so.ZMAX
        a_data = a2_weighted(tr[i0, 0, 0], tr[i0, 0, 1], np.ones(i0.sum()))
        K = 2
        ob, lbdR, nk = selection.observed_library(np.ascontiguousarray(tr), t, float(p.phi_b_deg), sigma_dm, seed=11, n_draw=K)
        R0 = np.hypot(tr[:, 1:, 0], tr[:, 1:, 1])
        tau0 = np.clip(np.mean(R0 < ssl.R_SEL, axis=1), 1.0 / (tr.shape[1] - 1), 1.0)
        w0 = np.tile(np.repeat(1.0 / tau0, nk), K) / K
        tab = selection.empirical_tables(dat, lbdR, w0, nside=32)
        Se = selection.evaluate_raw(tab, *lbdR)
        tau = np.clip(Se.reshape(K, len(tr), nk).mean(axis=(0, 2)), selection.TAU_FLOOR, None)
        wsel = Se * np.tile(np.repeat(1.0 / tau, nk), K)
        m = np.abs(ob[:, 2]) < so.ZMAX
        a_plain = a2_weighted(ob[m, 0], ob[m, 1], np.ones(m.sum()))
        a_sel = a2_weighted(ob[m, 0], ob[m, 1], wsel[m])
        np.savez(out, a_data=a_data, a_plain=a_plain, a_sel=a_sel)
        print(f"idx {i} done", flush=True)


def posterior(case):
    import test1_gp_emulator as ge
    from compare_grid_strategies import posterior as post
    import matplotlib.pyplot as plt
    c, meta, runs, design = setup(case)
    rows = []
    for _, p in design.iterrows():
        f = runs / f"stationarity_{int(p.idx):03d}.npz"
        if f.exists():
            s = np.load(f)
            rows.append(dict(idx=int(p.idx), **{k: float(np.nanmean(s[k][SEL])) for k in ("a_data", "a_plain", "a_sel")}))
    ba = pd.DataFrame(rows)
    ev = pd.read_csv(RESULTS_DIR / c["run"] / "evals.csv")
    tr = ev[ev.kind == "qmc"].merge(ba, on="idx").reset_index(drop=True)
    tr["r_plain"], tr["r_sel"] = tr.a_plain / tr.a_data, tr.a_sel / tr.a_data
    tr.to_csv(RESULTS_DIR / f"stationarity_reward_{case}.csv", index=False)
    truth = c["truth"]
    if truth:
        near = (tr.bar_frac.between(0.85, 1.15)) & (tr.S.between(0.85, 1.15)) & ((tr.Omega_abs / truth["Omega_abs"] - 1).abs() < 0.08)
        weak = tr.bar_frac < 0.7
        print(f"{case}: {len(tr)} points; near the truth ({near.sum()}): r_plain {tr.r_plain[near].median():.2f}, r_sel "
              f"{tr.r_sel[near].median():.2f} | bar_frac < 0.7 ({weak.sum()}): r_plain {tr.r_plain[weak].median():.2f}, "
              f"r_sel {tr.r_sel[weak].median():.2f}", flush=True)
    ge.use_run(c["run"])
    u = ge.to_unit(tr)
    jit = pd.read_csv(RESULTS_DIR / f"chi2_jitter_per_grid_{c['jitter']}.csv")
    res, chains = [], {}
    # 0.3 kpc rings with one |z| < 2 layer added 2026-12-07 (Decision (user): use the regular linear grid with one layer
    # instead of geo20 for now)
    for g, glab in (("default", ""), ("_geo20_z2_dz2", "_geo20_z2_dz2"), ("_r0.3_z2_dz2", "_r0.3_z2_dz2")):
        col = f"chi2_{B}_sfratio{glab}"
        if col not in tr:
            continue
        j = jit[jit.grid == g]
        T1 = float(np.std(j.chi2.values[1:] - j.chi2.values[0], ddof=1))
        y0 = -(tr[col].values - tr[col].min()) / (2 * T1)
        variants = [("chi2 only", y0)]
        for tau in TAUS:
            for v in ("plain", "sel"):
                variants.append((f"+ stationarity {'(selection-weighted) ' if v == 'sel' else ''}tau {tau:g}",
                                 y0 - 0.5 * (np.log(tr[f"r_{v}"].values) / tau) ** 2))
        for lab, y in variants:
            ch = post(u, y)
            chains[(g, lab)] = ch
            q = np.percentile(ch, [16, 50, 84], axis=0)
            r = dict(grid=g, T1=T1, variant=lab, weak_share=float(np.mean(ch[:, 3] < 0.7)))
            for k, n in enumerate(["Omega_abs", "phi_b_deg", "S", "bar_frac"]):
                r[f"{n}_p16"], r[f"{n}_p50"], r[f"{n}_p84"] = q[:, k]
                if truth:
                    r[f"{n}_truth_in_68"] = bool(q[0, k] <= truth[n] <= q[2, k])
            res.append(r)
            ins = lambda n: ("in" if r.get(f"{n}_truth_in_68") else "OUT") if truth else ""
            print(f"{g:15s} {lab:44s} Omega {q[1,0]:.2f} ({q[0,0]:.2f}-{q[2,0]:.2f}) {ins('Omega_abs')} | bar_frac {q[1,3]:.2f} "
                  f"({q[0,3]:.2f}-{q[2,3]:.2f}) {ins('bar_frac')} | S {q[1,2]:.2f} | weak {r['weak_share']:.2f}", flush=True)
    pd.DataFrame(res).to_csv(RESULTS_DIR / f"stationarity_reward_{case}_posteriors.csv", index=False)

    set_style()
    fig, ax = plt.subplots(1, 4, figsize=(19, 5), layout="constrained")
    for a, v, t in ((ax[0], "r_plain", "unweighted"), (ax[1], "r_sel", "selection-weighted (separable S_sky S_dist S_R)")):
        sc = a.scatter(tr.bar_frac, tr[v], c=tr.Omega_abs, s=12, cmap="viridis")
        a.axhline(1, color=INK_2, lw=0.8)
        if truth:
            a.axvline(truth["bar_frac"], color=ACCENT, ls="--", lw=1)
        a.set(xlabel="bar_frac", ylabel="A_lib,observed / A_tracers,observed (1–4 kpc)", title=f"stationarity ratio, {t}")
        fig.colorbar(sc, ax=a, label="|Ω_b|")
    cols = {"chi2 only": INK}
    pal = [BLUE_RAMP[6], ACCENT, BLUE_RAMP[3], "#E8A33D"]
    for lab in sorted({k[1] for k in chains} - {"chi2 only"}):
        cols[lab] = pal[len(cols) - 1]
    for (g, lab), ch in chains.items():
        ls = {"default": "-", "_geo20_z2_dz2": "--", "_r0.3_z2_dz2": ":"}[g]
        gname = {"default": "default", "_geo20_z2_dz2": "geo20", "_r0.3_z2_dz2": "0.3 kpc, |z| < 2"}[g]
        ax[2].hist(ch[:, 0], bins=60, histtype="step", density=True, color=cols[lab], ls=ls, lw=1.5, label=f"{lab} ({gname})")
        ax[3].hist(ch[:, 3], bins=40, histtype="step", density=True, color=cols[lab], ls=ls, lw=1.5)
    for a, k, xl in ((ax[2], "Omega_abs", "|Ω_b| [km/s/kpc]"), (ax[3], "bar_frac", "bar_frac")):
        if truth:
            a.axvline(truth[k], color=ACCENT, lw=2)
        a.set(xlabel=xl, ylabel="posterior density", yticks=[])
    ax[2].legend(frameon=False, fontsize=6.5)
    fig.suptitle(f"{c['label']}: stationarity reward with and without the selection forward model "
                 f"(solid: default grid, dashed: geo20, dotted: 0.3 kpc rings |z| < 2 one layer; orange: truth)", fontsize=10.5, x=0.01, ha="left")
    savefig(fig, f"stationarity_reward_test_{case}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--case", required=True, choices=list(CASES))
    ap.add_argument("--measure", action="store_true")
    ap.add_argument("--posterior", action="store_true")
    ap.add_argument("--stride", type=int, default=1)
    ap.add_argument("--offset", type=int, default=0)
    args = ap.parse_args()
    if args.measure:
        measure(args.case, args.stride, args.offset)
    if args.posterior:
        posterior(args.case)


if __name__ == "__main__":
    main()
