"""The selection-weighted stationarity reward applied to the Gaia DR4 Miras (user, 2026-12-05: "apply this to the real data
and see what the results and posterior are"; the mock validation on t = 7 / Au18 is still pending -- the drive is not here,
so these results are provisional; on the Hunter+24 steady-state mock the selection-weighted reward at tau 0.1 removed the
weak-bar tail 0.26 -> 0.03 with the truth inside 68%, stationarity_reward_test.py).

Sample: log P <= 2.6 (34,990 stars). Families: Sormani+22 and Hunter+24, each with its 832 saved libraries.
Reward (as stationarity_reward_test.py): bar-aligned A2/A0 (1-4 kpc mean, |z| < 3) of the observed Miras vs their stacked
orbits observed from the Sun (K = 2 distance draws) and weighted by the separable heliocentric selection
S_sky(l, b) S_dist(d) S_R(R) fitted to the data's margins (IPF), normalised per orbit:
    reward = -0.5 [ln(A_lib / A_data) / tau]^2, added to y = -(chi2 - min) / (2 T1).
Likelihood variants per family and grid (geo20 and 0.3 kpc rings, one |z| < 2 layer): plain-library and symmetrised-library
chi2 (each at its own T1), each without and with the reward at tau 0.1 and 0.2. Posteriors with the pipeline's emulator
and sampler; the corner plot of the main variant (symmetrised chi2 + reward tau 0.1) per family and grid.
Usage: python stationarity_reward_dr4.py --family s22|h24 --measure [--stride N --offset k] ; --posterior
Output: results/stationarity_reward_dr4_<family>.csv, results/stationarity_reward_dr4_posteriors.csv,
        figures/dr4_mira_stationarity_reward_corner_<family>_<grid>.png, figures/dr4_mira_stationarity_reward_omega_b.png
"""
import argparse
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

from common import ROOT, MOCK_DIR, RESULTS_DIR, set_style, savefig, INK, INK_2, ACCENT, BLUE_RAMP
import steady_state_likelihood as ssl
import selection
import stacked_orbit_bar_by_mode as so
from rescore_empirical_selection import data_lbdR
from stationarity_reward_test import a2_weighted, SEL

FAM = {"s22": dict(run="gaia_dr4_mira_lmcw0686_sormani22", case="dr4_mira_lmcw_s22", label="Sormani+22"),
       "h24": dict(run="gaia_dr4_mira_lmcw0686_hunter24", case="dr4_mira_lmcw_h24", label="Hunter+24")}
TAGK = "logp_le_2p6"
MASK = ROOT / f"results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8__{TAGK}.npy"
B = "fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024"
GRIDS = (("_geo20_z2_dz2", "geometric 20 rings, |z| < 2"), ("_r0.3_z2_dz2", "0.3 kpc rings, |z| < 2"))
TAUS = (0.1, 0.2)


def measure(fam, stride, offset):
    f = FAM[fam]
    meta = json.load(open(RESULTS_DIR / f["run"] / "run_meta.json"))
    runs = Path(os.environ.get("MIRA_DR4_RUNS", Path.home() / "mira_dr4_runs")) / f["run"]
    keep = np.load(MASK)
    dat = tuple(np.asarray(a)[keep] for a in data_lbdR(MOCK_DIR / meta["mock"]))
    sigma_dm = float(meta["sigma_DM"])
    design = pd.read_csv(RESULTS_DIR / "gaia_dr4_mira_lmcw0686_sormani22" / "design.csv")
    for _, p in design.iterrows():
        i = int(p.idx)
        out = runs / f"stationarity_{TAGK}_{i:03d}.npz"
        if i % stride != offset or out.exists():
            continue
        tr = np.asarray(np.load(runs / f"traj_{i:03d}.npy", mmap_mode="r")[keep], dtype=float)
        t = ssl.times_for_traj(tr)
        i0 = np.abs(tr[:, 0, 2]) < so.ZMAX
        a_data = a2_weighted(tr[i0, 0, 0], tr[i0, 0, 1], np.ones(i0.sum()))
        K = 2
        ob, lbdR, nk = selection.observed_library(np.ascontiguousarray(tr), t, float(p.phi_b_deg), sigma_dm, seed=11, n_draw=K)
        R0 = np.hypot(tr[:, 1:, 0], tr[:, 1:, 1])
        tau0 = np.clip(np.mean(R0 < ssl.R_SEL, axis=1), 1.0 / (tr.shape[1] - 1), 1.0)
        tab = selection.empirical_tables(dat, lbdR, np.tile(np.repeat(1.0 / tau0, nk), K) / K, nside=32)
        Se = selection.evaluate_raw(tab, *lbdR)
        tau = np.clip(Se.reshape(K, len(tr), nk).mean(axis=(0, 2)), selection.TAU_FLOOR, None)
        w = Se * np.tile(np.repeat(1.0 / tau, nk), K)
        m = np.abs(ob[:, 2]) < so.ZMAX
        np.savez(out, a_data=a_data, a_plain=a2_weighted(ob[m, 0], ob[m, 1], np.ones(m.sum())), a_sel=a2_weighted(ob[m, 0], ob[m, 1], w[m]))
        print(f"idx {i} done", flush=True)


def corner_plot(ch, title, name):
    import corner
    import matplotlib.pyplot as plt
    names = [r"$|\Omega_b|$ [km s$^{-1}$ kpc$^{-1}$]", r"$\phi_b$ [deg]", r"$S$ (bar length)", "bar_frac (bar amplitude)"]
    box = [(15, 45), (20, 30), (0.5, 1.8), (0.25, 1.5)]
    fig = plt.figure(figsize=(11, 11))
    corner.corner(ch, fig=fig, labels=names, range=box, color=BLUE_RAMP[5], quantiles=[0.16, 0.5, 0.84], show_titles=True,
                  title_fmt=".2f", bins=30, smooth=1.0, plot_datapoints=False, fill_contours=True, levels=(0.393, 0.865),
                  title_kwargs=dict(fontsize=10), label_kwargs=dict(fontsize=11))
    fig.text(0.56, 0.975, title, fontsize=11, ha="left", va="top", color=INK, linespacing=1.5)
    savefig(fig, name)
    plt.close(fig)


def posterior(ratio="sel", corners_only=False):
    import test1_gp_emulator as ge
    from compare_grid_strategies import posterior as post
    import matplotlib.pyplot as plt
    set_style()                                  # the project style for the corner plots too
    design = pd.read_csv(RESULTS_DIR / "gaia_dr4_mira_lmcw0686_sormani22" / "design.csv")
    res, chains = [], {}
    for fam, f in FAM.items():
        runs = Path(os.environ.get("MIRA_DR4_RUNS", Path.home() / "mira_dr4_runs")) / f["run"]
        rows = []
        for i in design.idx:
            s = np.load(runs / f"stationarity_{TAGK}_{int(i):03d}.npz")
            rows.append(dict(idx=int(i), **{k: float(np.nanmean(s[k][SEL])) for k in ("a_data", "a_plain", "a_sel")}))
        ba = pd.DataFrame(rows)
        ba["r_sel"], ba["r_plain"] = ba.a_sel / ba.a_data, ba.a_plain / ba.a_data
        ba.to_csv(RESULTS_DIR / f"stationarity_reward_dr4_{fam}.csv", index=False)
        for lib, sub, sfx in (("plain", f"{f['run']}_{TAGK}", f"_{TAGK}"), ("symmetrised", f"{f['run']}_{TAGK}_sym4", f"_sym4_{TAGK}")):
            ev = pd.read_csv(RESULTS_DIR / sub / "evals.csv")
            tr = ev[ev.kind == "qmc"].merge(ba, on="idx").reset_index(drop=True)
            ge.use_run(sub)
            u = ge.to_unit(tr)
            jit = pd.read_csv(RESULTS_DIR / f"chi2_jitter_per_grid_{f['case']}{sfx}.csv")
            for g, glab in GRIDS:
                if corners_only and lib != "symmetrised":
                    continue
                j = jit[jit.grid == g]
                T1 = float(np.std(j.chi2.values[1:] - j.chi2.values[0], ddof=1))
                chi2 = tr[f"chi2_{B}_sfratio{g}{sfx}"].values
                y0 = -(chi2 - chi2.min()) / (2 * T1)
                for tau in ((0.1,) if corners_only else (None,) + TAUS):
                    y = y0 if tau is None else y0 - 0.5 * (np.log(tr[f"r_{ratio}"].values) / tau) ** 2
                    ch = post(u, y)
                    lab = "chi2 only" if tau is None else f"+ stationarity ({'selection-weighted' if ratio == 'sel' else 'no selection model'}), tau {tau:g}"
                    chains[(fam, lib, g, lab)] = ch
                    q = np.percentile(ch, [16, 50, 84], axis=0)
                    r = dict(family=f["label"], library=lib, grid=g, T1=T1, variant=lab, share_Omega_below_32=float(np.mean(ch[:, 0] < 32)),
                             share_barfrac_below_0p7=float(np.mean(ch[:, 3] < 0.7)))
                    for k, n in enumerate(["Omega_abs", "phi_b_deg", "S", "bar_frac"]):
                        r[f"{n}_p16"], r[f"{n}_p50"], r[f"{n}_p84"] = q[:, k]
                    best = int(np.argmax(y))
                    r.update(best_idx=int(tr.idx[best]), best_Omega=float(tr.Omega_abs[best]), best_bar_frac=float(tr.bar_frac[best]),
                             best_r_sel=float(tr.r_sel[best]))
                    res.append(r)
                    print(f"{f['label']:10s} {lib:11s} {g:14s} {lab:46s} Omega {q[1,0]:.2f} ({q[0,0]:.2f}-{q[2,0]:.2f}) "
                          f"{100 * (q[2,0] - q[0,0]) / q[1,0]:4.1f}% | phi {q[1,1]:.1f} | S {q[1,2]:.2f} | f {q[1,3]:.2f} ({q[0,3]:.2f}-{q[2,3]:.2f}) "
                          f"| <32: {r['share_Omega_below_32']:.2f}, f<0.7: {r['share_barfrac_below_0p7']:.2f}", flush=True)
                    if lib == "symmetrised" and tau == 0.1:
                        np.save(RESULTS_DIR / f"stationarity_reward_dr4{'' if ratio == 'sel' else '_noselection'}_chain_{fam}{g}.npy", ch)
                        corner_plot(ch, f"Gaia DR4 Miras, log P ≤ 2.6, {f['label']}\nsymmetrised library\n+ stationarity reward "
                                        f"({'selection-weighted' if ratio == 'sel' else 'no selection model'}, τ 0.1)\n{dict(GRIDS)[g]}, T1 {T1:.1f}\n"
                                        f"PROVISIONAL (mock validation pending)",
                                    f"dr4_mira_stationarity_reward{'' if ratio == 'sel' else '_noselection'}_corner_{fam}{g}")
    if corners_only:
        return
    pd.DataFrame(res).to_csv(RESULTS_DIR / f"stationarity_reward_dr4{'' if ratio == 'sel' else '_noselection'}_posteriors.csv", index=False)
    set_style()
    fig, ax = plt.subplots(2, 2, figsize=(14, 8), layout="constrained", sharex=True)
    wl = 'selection-weighted' if ratio == 'sel' else 'no selection model'
    cols = {"chi2 only": INK, f"+ stationarity ({wl}), tau 0.1": ACCENT, f"+ stationarity ({wl}), tau 0.2": BLUE_RAMP[4]}
    for r_, fam in enumerate(FAM):
        for c_, (g, glab) in enumerate(GRIDS):
            a = ax[r_, c_]
            for (fm, lib, gg, lab), ch in chains.items():
                if fm == fam and gg == g:
                    a.hist(ch[:, 0], bins=np.arange(15, 45.01, 0.5), histtype="step", density=True, color=cols[lab],
                           ls="-" if lib == "symmetrised" else ":", lw=1.8 if lib == "symmetrised" else 1.2, label=f"{lib}: {lab}")
            a.set(title=f"{FAM[fam]['label']}, {glab}", xlabel="|Ω_b| [km/s/kpc]", yticks=[])
            if r_ == 0 and c_ == 0:
                a.legend(frameon=False, fontsize=7.5, loc="upper left")
    fig.suptitle(f"Gaia DR4 Miras (log P ≤ 2.6): pattern-speed posteriors without and with the stationarity reward ({wl}; "
                 "PROVISIONAL: mock validation on t = 7 / Au18 pending)", fontsize=11, x=0.01, ha="left")
    savefig(fig, "dr4_mira_stationarity_reward_omega_b" + ("" if ratio == "sel" else "_noselection"))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--family", choices=list(FAM))
    ap.add_argument("--measure", action="store_true")
    ap.add_argument("--posterior", action="store_true")
    ap.add_argument("--stride", type=int, default=1)
    ap.add_argument("--offset", type=int, default=0)
    ap.add_argument("--corners-only", action="store_true", help="only the symmetrised + tau 0.1 posteriors: corner plots and chains")
    ap.add_argument("--ratio", default="sel", choices=["sel", "plain"],
                    help="sel: library weighted by the fitted separable selection; plain: no selection model (each observed "
                         "star against its own orbit, both observed with the same distance errors)")
    args = ap.parse_args()
    if args.measure:
        measure(args.family, args.stride, args.offset)
    if args.posterior:
        posterior(args.ratio, args.corners_only)


if __name__ == "__main__":
    main()
