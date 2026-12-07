"""The FINAL posterior converted to the bar's dynamical length (user, 2026-12-07: "what's the final dynamical length for Sormani+22 and
how does it compare to the fitted Hunter+24 potential? ... this is just to convert the final posterior to the observable physical space").

Final posterior: DR4 Miras (log P <= 2.6), solar frame fixed (the libraries' frame: the stored 6D of
gaia_dr4_mira_lmcw0686_observed_R8.hdf5, R0 8.122), symmetrised chi2 on the regular grid (0.3 kpc rings, one |z| < 2 layer) at T1,
with the prior 0.7 <= A2_potential / A2_Miras <= 1.3 (potential_bar_prior_posteriors.py; chains
potential_bar_prior_chain_<case>_potbar_prior_0p7_to_1p3.npy).
Per family, N_DRAW = 12 random posterior samples through the ADOPTED x1 pipeline (as bar_x1_regular_and_shape_filter_dr4_frame8 and
bar_dynamical_length_standard_frame_frame8): the stars rotated by +phi_b; a 1 Gyr pass for r_apo; the stars with r_apo < 7 kpc
re-integrated 10 Gyr at 1 Myr (Omega = -|Omega_b|, the run's accuracy); complex-signal frequencies, tol 0.1, Valluri drift <= -1.2,
Petersen windows (>= 90%); second-peak rule; L_dyn = p99 of the x1 R_apo (also p99.5 / p98 / p95, and p99 with the second-peak rule's
minimum group of 5 as a sensitivity).
Usage: python bar_dynamical_length_final_posterior.py --case dr4_s22|dr4_h24 --draw K [--threads 4]   (resumable)
       python bar_dynamical_length_final_posterior.py --summary
Output: ~/mira_dr4_runs/dynamical_length_final_posterior/<case>_draw_KK.npz, results/dynamical_length_final_posterior.{csv,txt},
        figures/dr4_x1_apocentres_final_posterior_draws_<family>.png
"""
import argparse
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
import h5py
import agama

import steady_state_likelihood as ssl
import test1_nbody_qmc as old
import bar_x1_regular_and_shape_filter_dr4_frame8 as bx
from x1_main_body import main_body_cut
from common import ROOT, MOCK_DIR, RESULTS_DIR

CASES = {"dr4_s22": ("sormani22", "Sormani+22"), "dr4_h24": ("mw", "Hunter+24")}
N_DRAW, SEED = 12, 20261207
RUNS = Path(os.environ.get("MIRA_DR4_RUNS", Path.home() / "mira_dr4_runs")) / "dynamical_length_final_posterior"
MASK = ROOT / "results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8__logp_le_2p6.npy"
PCTS = (99.5, 99, 98, 95)


def draws(case):
    ch = np.load(RESULTS_DIR / f"potential_bar_prior_chain_{case}_potbar_prior_0p7_to_1p3.npy")
    pick = np.random.default_rng(SEED).choice(len(ch), N_DRAW, replace=False)
    return pd.DataFrame(ch[pick], columns=["Omega_abs", "phi_b_deg", "S", "bar_frac"])


def run(case, k, threads):
    RUNS.mkdir(parents=True, exist_ok=True)
    out = RUNS / f"{case}_draw_{k:02d}.npz"
    if out.exists():
        print(f"{case} draw {k}: exists", flush=True)
        return
    agama.setUnits(mass=1, length=1, velocity=1)
    agama.setNumThreads(threads)
    p = draws(case).loc[k]
    with h5py.File(MOCK_DIR / "gaia_dr4_mira_lmcw0686_observed_R8.hdf5", "r") as f:
        stars = np.column_stack([f[c][:] for c in ("x", "y", "z", "vx", "vy", "vz")]).astype(float)
    keep = np.flatnonzero(np.load(MASK))
    ic = ssl.rotate_z(stars, np.radians(p.phi_b_deg))
    ssl.ACCURACY = old.ACCURACY
    pot = ssl.bar_aligned_potential(float(p.bar_frac), float(p.S), CASES[case][0])
    Om = -abs(float(p.Omega_abs))
    t0 = time.time()
    rapo1 = np.full(len(stars), np.inf)
    for a in range(0, len(keep), 5000):
        s = keep[a:a + 5000]
        orbs = agama.orbit(potential=pot, ic=ic[s], time=1.0 / ssl.TIME_UNIT_GYR, trajsize=1001, Omega=Om, accuracy=ssl.ACCURACY, **ssl.ORBIT_KW)
        rapo1[s] = [np.sqrt((tr[:, :3] ** 2).sum(1)).max() for tr in orbs[:, 1]]
    sel = keep[rapo1[keep] < bx.RAPO_MAX]
    print(f"{case} draw {k}: Omega {p.Omega_abs:.2f}, phi_b {p.phi_b_deg:.2f}, S {p.S:.3f}, bar_frac {p.bar_frac:.3f}; {len(sel):,} of "
          f"{len(keep):,} stars with 1 Gyr r_apo < {bx.RAPO_MAX}", flush=True)
    nt = int(round(bx.T_LONG / bx.DT)) + 1
    t = np.linspace(0, bx.T_LONG, nt)
    rows = []
    for a in range(0, len(sel), bx.CHUNK):
        s = sel[a:a + bx.CHUNK]
        orbs = agama.orbit(potential=pot, ic=ic[s], time=bx.T_LONG / ssl.TIME_UNIT_GYR, trajsize=nt, Omega=Om, accuracy=ssl.ACCURACY, **ssl.ORBIT_KW)
        tr = np.stack(orbs[:, 1])
        del orbs
        tab = bx.analyse_chunk(tr, t, s)
        tab[:, bx.COLS.index("R_apo_1gyr")] = np.nan
        rows.append(tab)
        del tr
    np.savez(out, table=np.vstack(rows).astype(np.float32), cols=np.array(bx.COLS), params=p.values.astype(float))
    print(f"{case} draw {k}: done, {len(sel)} orbits in {time.time() - t0:.0f} s", flush=True)


def summary():
    import matplotlib.pyplot as plt
    from common import set_style, savefig, BLUE_RAMP, ACCENT, INK, INK_2
    set_style()
    rows = []
    e = np.round(np.arange(0, 7.0001, 0.1), 3)
    for case, (galaxy, lab) in CASES.items():
        d = draws(case)
        fig, ax = plt.subplots(3, 4, figsize=(20, 12), layout="constrained", sharex=True)
        for k, a in zip(range(N_DRAW), ax.ravel()):
            f = RUNS / f"{case}_draw_{k:02d}.npz"
            if not f.exists():
                continue
            z = np.load(f)
            _, _, x1, g = bx.classify(z["table"], list(z["cols"]))
            Ra = g("R_apo")[x1]
            cut, nrem = main_body_cut(Ra)
            keep = Ra[Ra < cut]
            cut5, _ = main_body_cut(Ra, min_second=5)
            r = dict(family=lab, draw=k, **d.loc[k].to_dict(), n_x1=int(x1.sum()), n_removed=nrem, **{f"p{q:g}": float(np.percentile(keep, q)) for q in PCTS},
                     p99_min_second5=float(np.percentile(Ra[Ra < cut5], 99)))
            rows.append(r)
            a.hist(keep, bins=e, color=BLUE_RAMP[4], label=f"x1 kept ({len(keep)})")
            if nrem:
                a.hist(Ra[Ra >= cut], bins=e, color=INK_2, alpha=0.5, label=f"removed by the second-peak rule ({nrem})")
            for q, ls, c in ((98, ":", INK), (99, "-", ACCENT), (99.5, "--", INK)):
                a.axvline(np.percentile(keep, q), color=c, ls=ls, lw=1.5, label=f"p{q:g} = {np.percentile(keep, q):.2f} kpc")
            a.set_yscale("log")
            a.set_ylim(0.5, None)
            a.set_title(f"draw {k}: Ω_b {r['Omega_abs']:.1f}, φ_b {r['phi_b_deg']:.1f}, S {r['S']:.2f}, bar_frac {r['bar_frac']:.2f}", fontsize=9)
            a.legend(frameon=False, fontsize=7)
            if k >= 8:
                a.set_xlabel("R_apo of the x1 orbits (10 Gyr) [kpc]")
        fig.suptitle(f"DR4 Miras, {lab}, FINAL posterior (regular grid, potential-bar prior ±30%, frame fixed): filtered x1 apocentres of "
                     "12 posterior draws (log y)", fontsize=10.5, x=0.01, ha="left")
        savefig(fig, f"dr4_x1_apocentres_final_posterior_draws_{galaxy}")
        plt.close(fig)
    df = pd.DataFrame(rows)
    df.to_csv(RESULTS_DIR / "dynamical_length_final_posterior.csv", index=False)
    for lab, x in df.groupby("family", sort=False):
        for c in ("p99", "p99_min_second5", "p99.5", "p98", "p95"):
            v = np.percentile(x[c], [16, 50, 84])
            print(f"{lab} ({len(x)} draws): {c:16s} {v[1]:.2f} (16-84% {v[0]:.2f}-{v[2]:.2f}); range {x[c].min():.2f}-{x[c].max():.2f}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--case", choices=list(CASES))
    ap.add_argument("--draw", type=int)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--summary", action="store_true")
    a = ap.parse_args()
    if a.case is not None and a.draw is not None:
        run(a.case, a.draw, a.threads)
    if a.summary:
        summary()


if __name__ == "__main__":
    main()
