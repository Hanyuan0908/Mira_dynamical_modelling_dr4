"""The selection-free stationarity term added to the 8-parameter Hunter+24 run (bar + solar frame free; user, 2026-12-06:
"why did the low bar strength peak appear again? Did you use the bar-strength stationarity constraint in the final
log-likelihood?" -- it was not; the overnight posterior was kinematics only).

Per design point of gaia_dr4_mira_lmcw0686_hunter24_frame8 (1024 points), with observe.FRAME set to that point's trial frame
(R0, (U, V, W)_sun), from the saved 50 Myr trajectories (all 41,107 stars; the log P <= 2.6 stars used):
  A_data = bar-aligned A2/A0 (sum cos 2 phi / N, |z| < 3, mean of the 0.25 kpc rings in 1-4 kpc) of the observed Miras =
           the trajectories' t = 0 positions (the stars converted in the trial frame, rotated by +phi_b);
  A_lib  = the same for their stacked orbits (t 0.30-1.0 Gyr) observed from the trial Sun with K = 2 distance draws, one
           star per orbit, NO selection model (stationarity_reward_dr4.py --ratio plain).
Final log-likelihood: ln L = -(chi2 - chi2_min) / (2 T1) - 0.5 [ln(A_lib / A_data) / tau]^2, tau = 0.1 and 0.2; 8-D emulator
and emcee as dr4_h24_bar_and_frame_search.py --posterior. PROVISIONAL: the term is validated on one mock only.
Usage: python stationarity_reward_frame8.py --measure [--stride N --offset k] ; --posterior
Family: DR4_FRAME8_FAMILY (default hunter24; sormani22 for the phi_b 15-30 Sormani+22 run), via dr4_h24_bar_and_frame_search.
Output: results/gaia_dr4_mira_lmcw0686_hunter24_frame8/stationarity_ratio.csv, posterior_with_stationarity.json,
        figures/dr4_mira_hunter24_bar_and_solar_frame_stationarity_corner_<grid>.png
"""
import argparse
import json

import numpy as np
import pandas as pd

import observe
import steady_state_likelihood as ssl
import selection
import stacked_orbit_bar_by_mode as so
from stationarity_reward_test import a2_weighted, SEL
import dr4_h24_bar_and_frame_search as fr

TAUS = (0.1, 0.2)


def measure(stride, offset):
    design = pd.read_csv(fr.OUT / "design.csv")
    O = fr.Observed()
    for _, p in design.iterrows():
        i = int(p.idx)
        out = fr.RUNS / f"stationarity_{i:04d}.npz"
        if i % stride != offset or out.exists():
            continue
        observe.FRAME = dict(galcen_distance=float(p.R0), z_sun=fr.Z_SUN, galcen_v_sun=(float(p.U_sun), float(p.V_sun), float(p.W_sun)))
        tr = np.asarray(np.load(fr.RUNS / f"traj_{i:04d}.npy", mmap_mode="r")[O.keep], dtype=float)
        i0 = np.abs(tr[:, 0, 2]) < so.ZMAX
        a_data = a2_weighted(tr[i0, 0, 0], tr[i0, 0, 1], np.ones(i0.sum()))
        ob, _, _ = selection.observed_library(np.ascontiguousarray(tr), ssl.times_for_traj(tr), float(p.phi_b_deg), O.sigma_dm,
                                              seed=11, n_draw=2)
        m = np.abs(ob[:, 2]) < so.ZMAX
        np.savez(out, a_data=a_data, a_lib=a2_weighted(ob[m, 0], ob[m, 1], np.ones(m.sum())))
        if i % 50 == 0:
            print(f"idx {i} done", flush=True)


def posterior():
    import emcee
    import corner
    import matplotlib.pyplot as plt
    from common import set_style, savefig, BLUE_RAMP
    set_style()
    ev = pd.read_csv(fr.OUT / "evals.csv")
    rows = []
    for i in ev.idx:
        s = np.load(fr.RUNS / f"stationarity_{int(i):04d}.npz")
        rows.append(dict(idx=int(i), A_data=float(np.nanmean(s["a_data"][SEL])), A_lib=float(np.nanmean(s["a_lib"][SEL]))))
    st = pd.DataFrame(rows)
    st["ratio"] = st.A_lib / st.A_data
    st.to_csv(fr.OUT / "stationarity_ratio.csv", index=False)
    ev = ev.merge(st, on="idx")
    weak = np.exp(ev.lnf) < 0.6
    strong = np.exp(ev.lnf).between(0.9, 1.2)
    print(f"ratio over 1024 points: median {ev.ratio.median():.2f}; bar_frac < 0.6: {ev.ratio[weak].median():.2f}; 0.9-1.2: {ev.ratio[strong].median():.2f}")
    jit = pd.read_csv(fr.OUT / "chi2_jitter.csv")
    u = fr.to_unit(ev)
    names = [r"$|\Omega_b|$", r"$\phi_b$", r"$S$", "bar_frac", r"$R_0$ [kpc]", r"$U_\odot$", r"$V_\odot$", r"$W_\odot$"]
    res = []
    for g, lab in (("_geo20_z2_dz2", "geometric 20 rings, |z| < 2"), ("_r0.3_z2_dz2", "0.3 kpc rings, |z| < 2")):
        col = f"chi2_{fr.B}_sfratio{g}"
        j = jit[jit.grid == g]
        T1 = float(np.std(j.chi2.values[1:] - j.chi2.values[0], ddof=1))
        y0 = -(ev[col].values - ev[col].min()) / (2 * T1)
        for tau in TAUS:
            y = y0 - 0.5 * (np.log(ev.ratio.values) / tau) ** 2
            emu = fr.emulator(u, y)
            best = u[np.argsort(-y)[:8]]
            smp = emcee.EnsembleSampler(48, len(fr.PARS), lambda q: -np.inf if np.any(q < 0) | np.any(q > 1) else float(emu(q)[0]))
            smp.random_state = np.random.RandomState(2).get_state()
            smp.run_mcmc(np.clip(best[np.arange(48) % 8] + 1e-3 * np.random.default_rng(1).standard_normal((48, len(fr.PARS))), 0, 1), 4000, progress=False)
            ch = fr.from_unit(smp.get_chain(discard=1500, thin=5, flat=True))
            ch[:, 2:4] = np.exp(ch[:, 2:4])
            np.save(fr.OUT / f"chain_stationarity_tau{tau:g}{g}.npy", ch)
            q = np.percentile(ch, [16, 50, 84], axis=0)
            r = dict(grid=g, tau=tau, T1=T1, share_Omega_below_30=float(np.mean(ch[:, 0] < 30)), share_barfrac_below_0p7=float(np.mean(ch[:, 3] < 0.7)),
                     V_over_R0=[float(x) for x in np.percentile(ch[:, 6] / ch[:, 4], [16, 50, 84])])
            for k_, n in enumerate(["Omega_abs", "phi_b_deg", "S", "bar_frac", "R0", "U_sun", "V_sun", "W_sun"]):
                r[n] = [float(q[0, k_]), float(q[1, k_]), float(q[2, k_])]
            res.append(r)
            print(f"== {lab}, tau {tau}: " + " | ".join(f"{n} {r[n][1]:.2f} ({r[n][0]:.2f}-{r[n][2]:.2f})" for n in
                  ["Omega_abs", "bar_frac", "S", "R0", "U_sun", "V_sun", "W_sun"]) + f" | V/R0 {r['V_over_R0'][1]:.2f} | Omega<30 {r['share_Omega_below_30']:.2f}, "
                  f"f<0.7 {r['share_barfrac_below_0p7']:.2f}", flush=True)
            if tau == 0.1:
                rng = [(np.exp(fr.BOX[k][0]), np.exp(fr.BOX[k][1])) if k.startswith("ln") else fr.BOX[k] for k in fr.PARS]
                fig = plt.figure(figsize=(17, 17))
                corner.corner(ch, fig=fig, labels=names, range=rng, color=BLUE_RAMP[5], quantiles=[0.16, 0.5, 0.84], show_titles=True,
                              title_fmt=".2f", bins=25, smooth=1.0, plot_datapoints=False, fill_contours=True, levels=(0.393, 0.865),
                              title_kwargs=dict(fontsize=9), label_kwargs=dict(fontsize=10))
                fig.text(0.55, 0.97, f"Gaia DR4 Miras, log P ≤ 2.6, {fr.FAM['label']}\nbar and solar frame free (8 parameters; φ_b box "
                                     f"{fr.BOX['phi_b_deg'][0]:g}–{fr.BOX['phi_b_deg'][1]:g}°), {len(ev)} libraries\n"
                                     f"kinematic χ² (T1 = {T1:.1f}) + stationarity term (no selection model, τ 0.1)\n{lab}\nPROVISIONAL (mock validation pending)",
                         fontsize=13, ha="left", va="top", linespacing=1.5)
                savefig(fig, f"dr4_mira_{fr.FAMILY}_bar_and_solar_frame_stationarity_corner{g}")
                plt.close(fig)
    json.dump(res, open(fr.OUT / "posterior_with_stationarity.json", "w"), indent=1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--measure", action="store_true")
    ap.add_argument("--posterior", action="store_true")
    ap.add_argument("--stride", type=int, default=1)
    ap.add_argument("--offset", type=int, default=0)
    args = ap.parse_args()
    if args.measure:
        measure(args.stride, args.offset)
    if args.posterior:
        posterior()


if __name__ == "__main__":
    main()
