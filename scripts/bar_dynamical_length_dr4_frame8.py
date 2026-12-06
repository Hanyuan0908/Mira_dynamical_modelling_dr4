"""Dynamical length of the Galactic bar from the DR4 Mira fit (user, 2026-12-06): "99.5% of the apocentre radius of the
bar-supporting x1 orbits, x1 defined through the Omega_x / Omega_R ratio (Portail et al. 2015; Zhang et al. 2024)".

x1 criterion as recorded for this project (PROGRESS 2026-11-07, bar_dynamical_length.py): Zhang et al. (2024,
arXiv:2406.06678)
    |Omega_R / Omega_x - 2| <= 0.2   and   r_apo < 7 kpc,
with the frequencies of the complex signals x + i v_x and R + i v_R in the bar frame (Omega_*_withv); the length
    L_dyn = 99.5th percentile of R_apo (largest cylindrical radius) over the x1 orbits (user, 2026-11-08).
Also tabulated: the tolerance 0.1, p95 of R_apo, p99.5 of R_apo_mean, n_x1 and the share of x1 orbits with R_apo > 6.5 kpc
(the r_apo < 7 cut biting).

Orbits: the log P <= 2.6 Miras (34,990) of gaia_dr4_mira_lmcw0686_hunter24_frame8, integrated in each of the 1024 trial
potentials and frames, per-orbit frequencies from the 1 Myr dense pass (Hann-windowed, sub-bin refined; freq_NNNN.npz).
Posterior of L_dyn: L_dyn(theta) at the design points is emulated (the 8-D emulator of dr4_h24_bar_and_frame_search.py)
and evaluated on the posterior samples of (a) kinematics + stationarity (tau 0.1) and (b) kinematics only, for both grids.
Cross-check without an emulator: the design points within Delta ln L < 2 of the best (with the stationarity term).
Caveat (PROGRESS 2026-11-08): L_dyn from OBSERVED stars carries the selection function; on the t = 7 mock p99.5 was biased
+2.3% (p95 +8.5%), and over the 25-galaxy suite p99.5 recovered the truth with mean +13.6%, rms 25%.
Usage: python bar_dynamical_length_dr4_frame8.py -> results/<run>/dynamical_length_by_point.csv, dynamical_length_posterior.json,
       figures/dr4_mira_hunter24_bar_dynamical_length.png
"""
import json

import numpy as np
import pandas as pd

import dr4_h24_bar_and_frame_search as fr
from common import set_style, savefig, INK, INK_2, ACCENT, BLUE_RAMP

RATIO, R_APO_MAX = 2.0, 7.0


def per_point(keep):
    rows = []
    for i in range(fr.N_DESIGN):
        d = np.load(fr.RUNS / f"freq_{i:04d}.npz")
        c, T = list(d["cols"]), d["table"][keep]
        g = lambda k: T[:, c.index(k)].astype(float)
        with np.errstate(invalid="ignore", divide="ignore"):
            r = g("Omega_R_withv") / g("Omega_x_withv")
        row = dict(idx=i)
        for tol in (0.2, 0.1):
            sel = (np.abs(r - RATIO) <= tol) & (g("r_apo") < R_APO_MAX)
            Ra, Rm = g("R_apo")[sel], g("R_apo_mean")[sel]
            t = f"_tol{tol:g}"
            row[f"n_x1{t}"] = int(sel.sum())
            row[f"f_x1{t}"] = float(sel.mean())
            row[f"L995{t}"] = float(np.percentile(Ra, 99.5)) if sel.sum() >= 50 else np.nan
            row[f"L95{t}"] = float(np.percentile(Ra, 95)) if sel.sum() >= 50 else np.nan
            row[f"L995_mean{t}"] = float(np.percentile(Rm, 99.5)) if sel.sum() >= 50 else np.nan
            row[f"share_Rapo_gt_6p5{t}"] = float(np.mean(Ra > 6.5)) if sel.sum() else np.nan
        rows.append(row)
    return pd.DataFrame(rows)


def main():
    keep = np.load(fr.MASK)
    L = per_point(keep)
    ev = pd.read_csv(fr.OUT / "evals.csv").merge(pd.read_csv(fr.OUT / "stationarity_ratio.csv"), on="idx").merge(L, on="idx")
    old = fr.OUT / "dynamical_length_by_point.csv"
    if old.exists():  # keep columns added by later checks (e.g. L995_cut7/8/9 of the r_apo-cut test)
        prev = pd.read_csv(old)
        ev = ev.merge(prev[["idx"] + [k for k in prev.columns if k not in ev.columns]], on="idx")
    ev.to_csv(fr.OUT / "dynamical_length_by_point.csv", index=False)
    jit = pd.read_csv(fr.OUT / "chi2_jitter.csv")
    u = fr.to_unit(ev)
    stats = ["L995_tol0.2", "L95_tol0.2", "L995_mean_tol0.2", "L995_tol0.1", "f_x1_tol0.2", "share_Rapo_gt_6p5_tol0.2"]
    emus = {}
    for s in stats:
        ok = np.isfinite(ev[s].values)
        emus[s] = (fr.emulator(u[ok], ev[s].values[ok]), ok)
    res, draws = [], {}
    for g in ("_geo20_z2_dz2", "_r0.3_z2_dz2"):
        col = f"chi2_{fr.B}_sfratio{g}"
        T1 = float(np.std(jit[jit.grid == g].chi2.values[1:] - jit[jit.grid == g].chi2.values[0], ddof=1))
        y = -(ev[col] - ev[col].min()) / (2 * T1) - 0.5 * (np.log(ev.ratio) / 0.1) ** 2
        near = (y.max() - y) < 2
        for lab, chf in (("kinematics + stationarity (tau 0.1)", f"chain_stationarity_tau0.1{g}.npy"), ("kinematics only", f"chain{g}.npy")):
            ch = np.load(fr.OUT / chf)
            ch_u = ch.copy()
            ch_u[:, 2:4] = np.log(ch_u[:, 2:4])
            uu = fr.to_unit(pd.DataFrame(ch_u, columns=fr.PARS))
            sub = uu[np.random.default_rng(0).choice(len(uu), min(4000, len(uu)), replace=False)]
            r = dict(grid=g, posterior=lab, T1=T1)
            for s in stats:
                v = emus[s][0](sub)
                q = np.percentile(v, [16, 50, 84])
                r[s] = [float(x) for x in q]
                if s == "L995_tol0.2":
                    draws[(g, lab)] = v
            res.append(r)
            print(f"{g:15s} {lab:38s} L_dyn (p99.5 R_apo, tol 0.2) = {r['L995_tol0.2'][1]:.2f} ({r['L995_tol0.2'][0]:.2f}-{r['L995_tol0.2'][2]:.2f}) kpc | "
                  f"p95 {r['L95_tol0.2'][1]:.2f} | p99.5 R_apo_mean {r['L995_mean_tol0.2'][1]:.2f} | tol 0.1: {r['L995_tol0.1'][1]:.2f} | "
                  f"f_x1 {r['f_x1_tol0.2'][1]:.3f} | share R_apo > 6.5: {r['share_Rapo_gt_6p5_tol0.2'][1]:.3f}", flush=True)
        nb = ev[near]
        print(f"{g:15s} cross-check, {near.sum()} design points within dlnL < 2 of the best (with the term): L_dyn median "
              f"{nb['L995_tol0.2'].median():.2f}, range {nb['L995_tol0.2'].min():.2f}-{nb['L995_tol0.2'].max():.2f} kpc; their Omega "
              f"{nb.Omega_abs.median():.1f}, bar_frac {np.exp(nb.lnf).median():.2f}, S {np.exp(nb.lnS).median():.2f}", flush=True)
        res.append(dict(grid=g, posterior="design points within dlnL < 2 (with the term)", n=int(near.sum()),
                        L995_tol0_2_median=float(nb["L995_tol0.2"].median()), L995_range=[float(nb["L995_tol0.2"].min()), float(nb["L995_tol0.2"].max())]))
    json.dump(res, open(fr.OUT / "dynamical_length_posterior.json", "w"), indent=1)

    import matplotlib.pyplot as plt
    set_style()
    fig, ax = plt.subplots(1, 3, figsize=(18, 5.2), layout="constrained")
    a = ax[0]
    sc = a.scatter(ev.Omega_abs, ev["L995_tol0.2"], c=np.exp(ev.lnS), s=10, cmap="viridis")
    fig.colorbar(sc, ax=a, label="S (bar length scale)")
    a.set(xlabel="|Ω_b| [km/s/kpc]", ylabel="L_dyn = p99.5 of R_apo of x1 orbits [kpc]", title="L_dyn at the 1024 design points")
    a = ax[1]
    a.scatter(ev["L995_tol0.2"], (y.max() - y), s=8, color=BLUE_RAMP[4])
    a.set(xlabel="L_dyn [kpc]", ylabel="ln L_best − ln L (0.3 kpc rings, kinematics + stationarity τ 0.1)", yscale="log", title="how well each design point fits")
    a = ax[2]
    cols = {("_geo20_z2_dz2", "kinematics + stationarity (tau 0.1)"): ACCENT, ("_r0.3_z2_dz2", "kinematics + stationarity (tau 0.1)"): "#E8A33D",
            ("_geo20_z2_dz2", "kinematics only"): INK, ("_r0.3_z2_dz2", "kinematics only"): INK_2}
    for k, v in draws.items():
        a.hist(v, bins=np.linspace(2, 7, 51), histtype="step", density=True, color=cols[k], lw=1.8 if "stationarity" in k[1] else 1.2,
               ls="-" if "geo20" in k[0] else "--", label=f"{k[1].replace('tau', 'τ')}, {'geometric 20 rings' if 'geo20' in k[0] else '0.3 kpc rings'}")
    a.set(xlabel="L_dyn [kpc]", ylabel="posterior density", yticks=[], title="posterior of the dynamical bar length")
    a.legend(frameon=False, fontsize=7.5)
    fig.suptitle("Gaia DR4 Miras (log P ≤ 2.6), Hunter+24, bar + solar frame free: dynamical bar length = p99.5 of the apocentres of x1 "
                 "orbits (|Ω_R/Ω_x − 2| ≤ 0.2, r_apo < 7 kpc; Zhang et al. 2024)", fontsize=10.5, x=0.01, ha="left")
    savefig(fig, "dr4_mira_hunter24_bar_dynamical_length")


if __name__ == "__main__":
    main()
