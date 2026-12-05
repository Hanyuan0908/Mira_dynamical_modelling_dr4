"""Does a soft reward for bar-strength alignment remove the unphysical weak-bar solutions without biasing the result?
Mock test first (user, 2026-12-05: "add a reward for the strength of the integrated library (after symmetry fold) to align
[with] the bar strength of the potential ... we reward if the strength is more aligned ... Test this idea in the mock data
test first").

Mock: the steady-state OSARG-like mock in the Hunter+24 family (run mw_hunter24_mock_from_osarg_ics; 26,564 stars,
sigma_DM 0.208; truth Omega_b 32.5, phi_b 25, S 1, bar_frac 1), whose posterior has the same weak-bar tail as the data.
384 design points (the OSARG design), saved trajectories, chi2 on the default grid and geo20 |z| < 2, T1 per grid.

Bar strength = bar-aligned A2/A0 = sum cos 2 phi / N of the four-fold symmetrised positions, |z| < 3, mean over the
rings between 1 and 4 kpc (as stacked_orbit_bar_by_mode.py), for:
  A_lib      the stacked library (t 0.30-1.0 Gyr), intrinsic positions;
  A_lib_obs  the same observed from the Sun with the run's sigma_DM (selection.observed_library, K = 2);
  A_pot      the trial potential's baryon surface density at (S, bar_frac);
  A_data     the mock's observed tracers (the t = 0 positions of the library, in that point's bar frame).
Rewards, added to the T1 log-likelihood y = -(chi2 - min) / (2 T1) at every design point before the emulator:
  (A) "potential" (the user's idea): -0.5 [ln(A_lib / A_pot) / tau]^2
  (B) "stationarity":                -0.5 [ln(A_lib_obs / A_data) / tau]^2
with tolerance tau = 0.1 and 0.2 (10% / 20% in the ratio: aligned, not reproduced). Posteriors with the pipeline's
emulator and sampler (compare_grid_strategies.posterior). Checks: the weak-bar tail (share with bar_frac < 0.7), Omega_b
and bar_frac against the truth, and the ratios near the truth (bar_frac and S within 0.9-1.1, Omega within 30-35).
Usage: python bar_alignment_reward_mock.py --measure [--stride N --offset k] | --posterior
Output: results/bar_alignment_reward_mock.{csv,json}, figures/bar_alignment_reward_mock_test.png
"""
import argparse
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

from common import RESULTS_DIR, set_style, savefig, INK, INK_2, ACCENT, BLUE_RAMP
import steady_state_likelihood as ssl
import selection
import stacked_orbit_bar_by_mode as so

RUN, CASE = "mw_hunter24_mock_from_osarg_ics", "h24mock"
GAL = "mw"
TRUTH = dict(Omega_abs=32.5, phi_b_deg=25.0, S=1.0, bar_frac=1.0)
RUNS = Path(os.environ.get("MIRA_DR4_RUNS", Path.home() / "mira_dr4_runs")) / RUN
B = "fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024"
SEL = (so.RC > 1.0) & (so.RC < 4.0)
TAUS = (0.1, 0.2)


def measure(args):
    meta = json.load(open(RESULTS_DIR / RUN / "run_meta.json"))
    sigma_dm = float(meta["sigma_DM"])
    design = pd.read_csv(RESULTS_DIR / RUN / "design_copy_of_osarg.csv")
    for _, p in design.iterrows():
        i = int(p.idx)
        out = RUNS / f"baralign_{i:03d}.npz"
        if i % args.stride != args.offset or out.exists() or not (RUNS / f"traj_{i:03d}.npy").exists():
            continue
        tr = np.asarray(np.load(RUNS / f"traj_{i:03d}.npy", mmap_mode="r"), dtype=float)
        t = ssl.times_for_traj(tr)
        snaps = np.flatnonzero(t >= ssl.T_MIN_GYR - 1e-9)
        i0 = np.abs(tr[:, 0, 2]) < so.ZMAX
        a_data = so.a2_signed(tr[i0, 0, 0], tr[i0, 0, 1])[0]
        xs, ys, zs = (tr[:, snaps, k].ravel() for k in range(3))
        m = np.abs(zs) < so.ZMAX
        a_lib = so.a2_signed(xs[m], ys[m])[0]
        ob, _, _ = selection.observed_library(np.ascontiguousarray(tr), t, float(p.phi_b_deg), sigma_dm, seed=11, n_draw=2)
        mo = np.abs(ob[:, 2]) < so.ZMAX
        a_obs = so.a2_signed(ob[mo, 0], ob[mo, 1])[0]
        a_pot = so.model_a2(so.baryons(GAL, float(p.bar_frac), float(p.S)))
        np.savez(out, a_data=a_data, a_lib=a_lib, a_lib_obs=a_obs, a_pot=a_pot)
        print(f"idx {i} done", flush=True)


def posterior():
    import test1_gp_emulator as ge
    from compare_grid_strategies import posterior as post
    design = pd.read_csv(RESULTS_DIR / RUN / "design_copy_of_osarg.csv")
    rows = []
    for _, p in design.iterrows():
        f = RUNS / f"baralign_{int(p.idx):03d}.npz"
        if f.exists():
            s = np.load(f)
            rows.append(dict(idx=int(p.idx), **{k: float(np.nanmean(s[k][SEL])) for k in ("a_data", "a_lib", "a_lib_obs", "a_pot")}))
    ba = pd.DataFrame(rows)
    ev = pd.read_csv(RESULTS_DIR / RUN / "evals.csv")
    tr = ev[ev.kind == "qmc"].merge(ba, on="idx").reset_index(drop=True)
    tr["ratio_potential"] = tr.a_lib / tr.a_pot
    tr["ratio_stationarity"] = tr.a_lib_obs / tr.a_data
    tr.to_csv(RESULTS_DIR / "bar_alignment_reward_mock.csv", index=False)
    near = (tr.bar_frac.between(0.85, 1.15)) & (tr.S.between(0.85, 1.15)) & (tr.Omega_abs.between(30, 35))
    weak = tr.bar_frac < 0.7
    print(f"{len(tr)} points; near the truth ({near.sum()} points): ratio_potential {tr.ratio_potential[near].median():.2f} "
          f"(range {tr.ratio_potential[near].min():.2f}-{tr.ratio_potential[near].max():.2f}), ratio_stationarity "
          f"{tr.ratio_stationarity[near].median():.2f} ({tr.ratio_stationarity[near].min():.2f}-{tr.ratio_stationarity[near].max():.2f})")
    print(f"weak bars (bar_frac < 0.7, {weak.sum()} points): ratio_potential {tr.ratio_potential[weak].median():.2f}, "
          f"ratio_stationarity {tr.ratio_stationarity[weak].median():.2f}")
    ge.use_run(RUN)
    u = ge.to_unit(tr)
    jit = pd.read_csv(RESULTS_DIR / f"chi2_jitter_per_grid_{CASE}.csv")
    res, chains = [], {}
    for g, glab in (("default", ""), ("_geo20_z2_dz2", "_geo20_z2_dz2")):
        j = jit[jit.grid == g]
        T1 = float(np.std(j.chi2.values[1:] - j.chi2.values[0], ddof=1))
        chi2 = tr[f"chi2_{B}_sfratio{glab}"].values
        y0 = -(chi2 - chi2.min()) / (2 * T1)
        variants = [("chi2 only", y0)]
        for tau in TAUS:
            variants.append((f"+ potential, tau {tau:g}", y0 - 0.5 * (np.log(tr.ratio_potential.values) / tau) ** 2))
            variants.append((f"+ stationarity, tau {tau:g}", y0 - 0.5 * (np.log(tr.ratio_stationarity.values) / tau) ** 2))
        for lab, y in variants:
            ch = post(u, y)
            chains[f"{g}|{lab}"] = ch
            q = np.percentile(ch, [16, 50, 84], axis=0)
            r = dict(grid=g, T1=T1, variant=lab, weak_share=float(np.mean(ch[:, 3] < 0.7)))
            for k, n in enumerate(["Omega_abs", "phi_b_deg", "S", "bar_frac"]):
                r[f"{n}_p16"], r[f"{n}_p50"], r[f"{n}_p84"] = q[:, k]
                r[f"{n}_truth_in_68"] = bool(q[0, k] <= TRUTH[n] <= q[2, k])
            res.append(r)
            print(f"{g:15s} {lab:26s} Omega {q[1,0]:.2f} ({q[0,0]:.2f}-{q[2,0]:.2f}) {'in' if r['Omega_abs_truth_in_68'] else 'OUT'} | "
                  f"bar_frac {q[1,3]:.2f} ({q[0,3]:.2f}-{q[2,3]:.2f}) {'in' if r['bar_frac_truth_in_68'] else 'OUT'} | S {q[1,2]:.2f} "
                  f"({q[0,2]:.2f}-{q[2,2]:.2f}) | phi {q[1,1]:.1f} | weak share {r['weak_share']:.2f}", flush=True)
    pd.DataFrame(res).to_csv(RESULTS_DIR / "bar_alignment_reward_mock_posteriors.csv", index=False)
    np.savez(RESULTS_DIR / "bar_alignment_reward_mock_chains.npz", **{k.replace("|", "__").replace(" ", "_").replace(",", ""): v for k, v in chains.items()})

    import matplotlib.pyplot as plt
    set_style()
    fig, ax = plt.subplots(2, 3, figsize=(17, 9.5), layout="constrained")
    a = ax[0, 0]
    sc = a.scatter(tr.bar_frac, tr.ratio_potential, c=tr.Omega_abs, s=12, cmap="viridis")
    a.axhline(1, color=INK_2, lw=0.8); a.axvline(1, color=ACCENT, lw=1, ls="--")
    a.set(xlabel="bar_frac", ylabel="A_lib / A_pot (1–4 kpc)", yscale="log", title="(A) library bar / potential bar, every design point")
    fig.colorbar(sc, ax=a, label="|Ω_b|")
    a = ax[0, 1]
    sc = a.scatter(tr.bar_frac, tr.ratio_stationarity, c=tr.Omega_abs, s=12, cmap="viridis")
    a.axhline(1, color=INK_2, lw=0.8); a.axvline(1, color=ACCENT, lw=1, ls="--")
    a.set(xlabel="bar_frac", ylabel="A_lib,observed / A_tracers,observed (1–4 kpc)", title="(B) stationarity: orbits keep the tracers' bar?")
    fig.colorbar(sc, ax=a, label="|Ω_b|")
    ax[0, 2].axis("off")
    ax[0, 2].text(0, 1, "\n".join(f"{r['grid']:14s} {r['variant']:26s} Ω {r['Omega_abs_p50']:.1f} "
                                  f"({r['Omega_abs_p16']:.1f}–{r['Omega_abs_p84']:.1f})  f {r['bar_frac_p50']:.2f}  weak {r['weak_share']:.2f}"
                                  for r in res), fontsize=7.5, family="monospace", va="top", transform=ax[0, 2].transAxes)
    cols = {"chi2 only": INK, "+ potential, tau 0.1": BLUE_RAMP[6], "+ potential, tau 0.2": BLUE_RAMP[3],
            "+ stationarity, tau 0.1": ACCENT, "+ stationarity, tau 0.2": "#E8A33D"}
    for g, ls in (("default", "-"), ("_geo20_z2_dz2", "--")):
        for lab, c in cols.items():
            ch = chains[f"{g}|{lab}"]
            ax[1, 0].hist(ch[:, 0], bins=np.arange(15, 45.01, 0.75), histtype="step", density=True, color=c, ls=ls, lw=1.6,
                          label=f"{lab} ({'default' if g == 'default' else 'geo20'})")
            ax[1, 1].hist(ch[:, 3], bins=np.linspace(0.5, 1.5, 41), histtype="step", density=True, color=c, ls=ls, lw=1.6)
            ax[1, 2].hist(ch[:, 2], bins=np.linspace(0.5, 1.5, 41), histtype="step", density=True, color=c, ls=ls, lw=1.6)
    for a, k, xl in ((ax[1, 0], "Omega_abs", "|Ω_b| [km/s/kpc]"), (ax[1, 1], "bar_frac", "bar_frac"), (ax[1, 2], "S", "S")):
        a.axvline(TRUTH[k], color=ACCENT, lw=2)
        a.set(xlabel=xl, ylabel="posterior density", yticks=[])
    ax[1, 0].legend(frameon=False, fontsize=6.5, loc="upper left")
    fig.suptitle("Steady-state mock in Hunter+24 (truth Ω_b 32.5, φ_b 25, S 1, bar_frac 1): does a bar-alignment reward remove the "
                 "weak-bar tail without bias? (solid: default grid, dashed: geo20; orange line: truth)", fontsize=11, x=0.01, ha="left")
    savefig(fig, "bar_alignment_reward_mock_test")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--measure", action="store_true")
    ap.add_argument("--posterior", action="store_true")
    ap.add_argument("--stride", type=int, default=1)
    ap.add_argument("--offset", type=int, default=0)
    args = ap.parse_args()
    if args.measure:
        measure(args)
    if args.posterior:
        posterior()


if __name__ == "__main__":
    main()
