"""Dynamical bar length with the second apocentre peak removed (user, 2026-12-06: "many orbits show a bimodal distribution
in r_apo ... a bar should not form with two bimodal radii -- neglect the second peak; remove all the stars in the second peak
if there is a discontinuity").

As bar_dynamical_length_dr4_frame8.py (x1: |Omega_R/Omega_x - 2| <= tol with the _withv frequencies, r_apo < 7 kpc; log P <= 2.6
Miras; run gaia_dr4_mira_lmcw0686_hunter24_frame8), but before taking p99.5 of R_apo the x1 orbits beyond the first
discontinuity of the R_apo histogram are removed (x1_main_body.main_body_cut; default rule: >= 2 consecutive 0.1 kpc bins with
<= 2 orbits, >= 10 orbits beyond). Variants of the rule and tol 0.1 for sensitivity. Posterior: GP emulator of the per-point
value (the run's 8-D emulator) evaluated on the posterior chains, with and without the stationarity term (tau 0.1); cross-check
on the design points within dlnL < 2 of the best (with the term).
Usage: python bar_dynamical_length_main_body_dr4_frame8.py
 -> results/<run>/dynamical_length_main_body_by_point.csv, dynamical_length_main_body_posterior.json,
    figures/dr4_mira_hunter24_bar_dynamical_length_second_apocentre_peak_removed.png,
    figures/dr4_mira_hunter24_x1_apocentre_histograms_best_points_with_discontinuity_cut.png
"""
import json

import numpy as np
import pandas as pd

import dr4_h24_bar_and_frame_search as fr
from x1_main_body import main_body_cut, DEFAULT
from common import set_style, savefig, INK, INK_2, ACCENT, BLUE_RAMP

VARIANTS = {"default (2 bins <= 2, >= 10 beyond)": DEFAULT,
            "looser (2 bins <= 3, >= 5 beyond)": dict(gap_bins=2, gap_max=3, min_second=5),
            "stricter (3 bins <= 1, >= 20 beyond)": dict(gap_bins=3, gap_max=1, min_second=20)}
GRIDS = ("_geo20_z2_dz2", "_r0.3_z2_dz2")


def x1_apo(i, keep, tol):
    d = np.load(fr.RUNS / f"freq_{i:04d}.npz")
    c, T = list(d["cols"]), d["table"][keep].astype(float)
    g = lambda k: T[:, c.index(k)]
    with np.errstate(invalid="ignore", divide="ignore"):
        sel = (np.abs(g("Omega_R_withv") / g("Omega_x_withv") - 2) <= tol) & (g("r_apo") < 7)
    return g("R_apo")[sel]


def per_point(keep):
    rows = []
    for i in range(fr.N_DESIGN):
        row = dict(idx=i)
        for tol in (0.2, 0.1):
            Ra = x1_apo(i, keep, tol)
            row[f"L995_all_tol{tol:g}"] = float(np.percentile(Ra, 99.5))
            for k, (name, v) in enumerate(VARIANTS.items()):
                if tol == 0.1 and k > 0:
                    continue
                rc, nrem = main_body_cut(Ra, **v)
                t = f"v{k}_tol{tol:g}"
                row[f"cut_{t}"], row[f"nrem_{t}"] = rc, nrem
                row[f"L995_main_{t}"] = float(np.percentile(Ra[Ra < rc], 99.5))
        rows.append(row)
    return pd.DataFrame(rows)


def lnl(ev, jit, g, tau=0.1):
    col = f"chi2_{fr.B}_sfratio{g}"
    T1 = float(np.std(jit[jit.grid == g].chi2.values[1:] - jit[jit.grid == g].chi2.values[0], ddof=1))
    y = -(ev[col] - ev[col].min()) / (2 * T1)
    return (y - 0.5 * (np.log(ev.ratio) / tau) ** 2).values, T1


def main():
    keep = np.load(fr.MASK)
    L = per_point(keep)
    ev = pd.read_csv(fr.OUT / "evals.csv").merge(pd.read_csv(fr.OUT / "stationarity_ratio.csv"), on="idx").merge(L, on="idx")
    ev.to_csv(fr.OUT / "dynamical_length_main_body_by_point.csv", index=False)
    jit = pd.read_csv(fr.OUT / "chi2_jitter.csv")
    u = fr.to_unit(ev)
    has = np.isfinite(ev["cut_v0_tol0.2"])
    print(f"design points with a discontinuity (default rule, tol 0.2): {has.sum()} of {len(ev)}; removed orbits median "
          f"{ev.loc[has, 'nrem_v0_tol0.2'].median():.0f} (range {ev.loc[has, 'nrem_v0_tol0.2'].min()}-{ev.loc[has, 'nrem_v0_tol0.2'].max()}); "
          f"cut radius median {ev.loc[has, 'cut_v0_tol0.2'].median():.2f} kpc", flush=True)
    stats = ["L995_all_tol0.2", "L995_main_v0_tol0.2", "L995_main_v1_tol0.2", "L995_main_v2_tol0.2", "L995_main_v0_tol0.1"]
    labels = {"L995_all_tol0.2": "all x1 orbits (as before)", "L995_main_v0_tol0.2": "second peak removed, default rule",
              "L995_main_v1_tol0.2": "second peak removed, looser rule", "L995_main_v2_tol0.2": "second peak removed, stricter rule",
              "L995_main_v0_tol0.1": "second peak removed, default rule, tol 0.1"}
    emus = {s: fr.emulator(u, ev[s].values) for s in stats}
    res, draws, near_tab = [], {}, {}
    for g in GRIDS:
        y, T1 = lnl(ev, jit, g)
        near = (y.max() - y) < 2
        near_tab[g] = ev[near].assign(dlnL=y.max() - y[near]).sort_values("dlnL")
        for lab, chf in (("kinematics + stationarity (tau 0.1)", f"chain_stationarity_tau0.1{g}.npy"), ("kinematics only", f"chain{g}.npy")):
            ch = np.load(fr.OUT / chf).copy()
            ch[:, 2:4] = np.log(ch[:, 2:4])
            uu = fr.to_unit(pd.DataFrame(ch, columns=fr.PARS))
            sub = uu[np.random.default_rng(0).choice(len(uu), min(4000, len(uu)), replace=False)]
            r = dict(grid=g, posterior=lab, T1=T1)
            for s in stats:
                v = emus[s](sub)
                r[s] = [float(x) for x in np.percentile(v, [16, 50, 84])]
                draws[(g, lab, s)] = v
            res.append(r)
            print(f"{g:15s} {lab:36s} " + " | ".join(f"{labels[s]}: {r[s][1]:.2f} ({r[s][0]:.2f}-{r[s][2]:.2f})" for s in stats), flush=True)
        nb = near_tab[g]
        print(f"{g:15s} cross-check, {near.sum()} design points within dlnL < 2 (with the term): all x1 median "
              f"{nb['L995_all_tol0.2'].median():.2f} ({nb['L995_all_tol0.2'].min():.2f}-{nb['L995_all_tol0.2'].max():.2f}); second peak removed "
              f"{nb['L995_main_v0_tol0.2'].median():.2f} ({nb['L995_main_v0_tol0.2'].min():.2f}-{nb['L995_main_v0_tol0.2'].max():.2f}); "
              f"{np.isfinite(nb['cut_v0_tol0.2']).sum()} of them have a discontinuity", flush=True)
        for _, p in nb.iterrows():
            print(f"   idx {int(p.idx):4d} dlnL {p.dlnL:4.2f} Om {p.Omega_abs:5.1f} S {np.exp(p.lnS):.2f} f {np.exp(p.lnf):.2f}: cut "
                  f"{p['cut_v0_tol0.2']:.1f} (removed {int(p['nrem_v0_tol0.2'])}); L995 {p['L995_all_tol0.2']:.2f} -> {p['L995_main_v0_tol0.2']:.2f}", flush=True)
        res.append(dict(grid=g, posterior="design points within dlnL < 2 (with the term)",
                        idx=[int(i) for i in nb.idx], L995_all=[float(x) for x in nb["L995_all_tol0.2"]],
                        L995_main=[float(x) for x in nb["L995_main_v0_tol0.2"]]))
    json.dump(res, open(fr.OUT / "dynamical_length_main_body_posterior.json", "w"), indent=1)

    import matplotlib.pyplot as plt
    set_style()
    y, _ = lnl(ev, jit, "_geo20_z2_dz2")
    fig, ax = plt.subplots(1, 3, figsize=(18, 5.4), layout="constrained")
    a = ax[0]
    o = np.argsort(-(y.max() - y))
    sc = a.scatter(ev["L995_all_tol0.2"].values[o], ev["L995_main_v0_tol0.2"].values[o], c=np.log10(y.max() - y + 0.1)[o], s=10, cmap="viridis_r")
    fig.colorbar(sc, ax=a, label="fit quality: log10(ln L_best − ln L + 0.1)\n(geometric 20 rings, kinematics + stationarity τ 0.1)")
    a.plot([1.5, 7], [1.5, 7], color=INK_2, lw=0.8, ls="--")
    a.set(xlabel="p99.5 of R_apo, all x1 orbits [kpc]", ylabel="p99.5 of R_apo, second peak removed [kpc]", xlim=(1.5, 7), ylim=(1.5, 7),
          aspect="equal", title=f"per design point: {has.sum()} of {len(ev)} have a discontinuity")
    a = ax[1]
    bins = np.linspace(2, 7, 51)
    for (g, lab, s), v in draws.items():
        if s not in ("L995_all_tol0.2", "L995_main_v0_tol0.2"):
            continue
        col = ACCENT if "stationarity" in lab else INK
        a.hist(v, bins=bins, histtype="step", density=True, color=col, lw=1.8 if s == "L995_main_v0_tol0.2" else 1.0,
               ls="-" if g == "_geo20_z2_dz2" else "--", alpha=1 if s == "L995_main_v0_tol0.2" else 0.45,
               label=f"{'with the stationarity term' if 'stationarity' in lab else 'kinematics only'}, {'geometric 20 rings' if 'geo20' in g else '0.3 kpc rings'}, "
                     f"{'second peak removed' if s == 'L995_main_v0_tol0.2' else 'all x1 (before)'}")
    a.set(xlabel="L_dyn = p99.5 of R_apo of x1 orbits [kpc]", ylabel="posterior density", yticks=[], title="posterior of the dynamical bar length")
    a.legend(frameon=False, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2)
    a = ax[2]
    rows = [(r["grid"], r["posterior"]) for r in res if "T1" in r]
    for k, s in enumerate(stats):
        for j, r in enumerate([r for r in res if "T1" in r]):
            q = r[s]
            yy = k + 0.18 * (j - 1.5)
            col = ACCENT if "stationarity" in r["posterior"] else INK
            a.errorbar(q[1], yy, xerr=[[q[1] - q[0]], [q[2] - q[1]]], fmt="o" if "geo20" in r["grid"] else "s", color=col, ms=4, capsize=2,
                       label=f"{'with the stationarity term' if 'stationarity' in r['posterior'] else 'kinematics only'}, {'geometric 20 rings' if 'geo20' in r['grid'] else '0.3 kpc rings'}" if k == 0 else None)
    a.set_yticks(range(len(stats)), [labels[s] for s in stats], fontsize=8)
    a.invert_yaxis()
    a.set(xlabel="L_dyn median and 16–84% [kpc]", title="sensitivity to the discontinuity rule and the tolerance")
    a.legend(frameon=False, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2)
    fig.suptitle("Gaia DR4 Miras (log P ≤ 2.6), Hunter+24, bar + solar frame free: dynamical bar length with the x1 orbits beyond the first "
                 "discontinuity of the R_apo distribution removed (x1: |Ω_R/Ω_x − 2| ≤ 0.2, r_apo < 7 kpc)", fontsize=10.5, x=0.01, ha="left")
    savefig(fig, "dr4_mira_hunter24_bar_dynamical_length_second_apocentre_peak_removed")
    plt.close(fig)

    nb = near_tab["_geo20_z2_dz2"]
    n = len(nb)
    nc = 4
    fig, ax = plt.subplots(int(np.ceil(n / nc)), nc, figsize=(18, 3.6 * np.ceil(n / nc)), layout="constrained", squeeze=False)
    for a, (_, p) in zip(ax.flat, nb.iterrows()):
        Ra = x1_apo(int(p.idx), keep, 0.2)
        rc = p["cut_v0_tol0.2"]
        e = np.round(np.arange(0, 7.01, 0.1), 3)
        a.hist(Ra[Ra < rc], bins=e, color=BLUE_RAMP[4], histtype="stepfilled", alpha=0.8, label=f"kept: p99.5 {p['L995_main_v0_tol0.2']:.2f} kpc")
        if np.isfinite(rc):
            a.hist(Ra[Ra >= rc], bins=e, color=ACCENT, histtype="stepfilled", alpha=0.9, label=f"removed (≥ {rc:.1f} kpc): {int(p['nrem_v0_tol0.2'])} orbits")
        a.axvline(p["L995_all_tol0.2"], color=INK_2, ls=":", lw=1.2, label=f"before: p99.5 {p['L995_all_tol0.2']:.2f} kpc")
        a.axvline(p["L995_main_v0_tol0.2"], color=INK, ls="--", lw=1.2)
        a.set(yscale="log", xlim=(0, 7), xlabel="R_apo of x1 orbits [kpc]", ylabel="orbits per 0.1 kpc")
        a.set_title(f"design point {int(p.idx)}, Δln L {p.dlnL:.2f}: Ω_b {p.Omega_abs:.1f}, S {np.exp(p.lnS):.2f}, bar_frac {np.exp(p.lnf):.2f}", fontsize=9)
        a.legend(frameon=False, fontsize=7.5, loc="upper right")
    for a in ax.flat[n:]:
        a.set_visible(False)
    fig.suptitle(f"The {n} design points within Δ ln L < 2 of the best (geometric 20 rings, kinematics + stationarity τ 0.1): x1 apocentre distribution, "
                 "orbits beyond the first discontinuity removed (orange)", fontsize=11, x=0.01, ha="left")
    savefig(fig, "dr4_mira_hunter24_x1_apocentre_histograms_best_points_with_discontinuity_cut")


if __name__ == "__main__":
    main()
