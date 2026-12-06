"""Why does the stationarity term collapse the Omega_b - bar_frac degeneracy in Sormani+22 but not in Hunter+24? (user, 2026-12-06:
"why do we remove the bar strength - pattern speed degeneracy very nicely in the Sormani et al. potential but not in Hunter+24?
What's the difference between the potentials that leads to this?")

Both DR4 libraries (log P <= 2.6, 832 points) use the SAME design, so the families are compared point by point at identical
(Omega_b, phi_b, S, bar_frac). Inputs as stationarity_reward_dr4.py --ratio plain: the symmetrised-library chi2 on geometric
20 rings (|z| < 2) at each family's T1, and the plain stationarity ratio r = A_lib / A_Miras (1-4 kpc bar-aligned A2).
  lnL_kin = -(chi2 - min) / (2 T1);  lnL = lnL_kin - 0.5 [ln r / 0.1]^2.
Diagnostics:
  (1) profiles over Omega_b (2.5 km/s/kpc bins) of max lnL_kin and max lnL: all points, and strong bars only
      (bar_frac 0.9-1.2);
  (2) the stationarity ratio against Omega_b at fixed bar strength (bar_frac bins), per family;
  (3) the ridge: Omega_b and bar_frac of the points within 2 of each family's best lnL_kin, and their correlation;
  (4) the axisymmetric backgrounds (bar_frac = 0 members of each family): v_c, Omega, kappa; corotation, ILR (Omega - kappa/2)
      and OLR radii as functions of Omega_b; the bar's tangential-force ratio Q_T at bar_frac 1, S 1.
Usage: python family_degeneracy_comparison_dr4.py -> results/family_degeneracy_comparison_dr4.json,
       figures/dr4_mira_sormani22_vs_hunter24_degeneracy_diagnostics.png
"""
import json

import numpy as np
import pandas as pd
import agama

from common import RESULTS_DIR, set_style, savefig, INK, INK_2, ACCENT, BLUE_RAMP
import steady_state_likelihood as ssl

FAM = {"Sormani+22": dict(run="gaia_dr4_mira_lmcw0686_sormani22", case="dr4_mira_lmcw_s22", key="s22", galaxy="sormani22"),
       "Hunter+24": dict(run="gaia_dr4_mira_lmcw0686_hunter24", case="dr4_mira_lmcw_h24", key="h24", galaxy="mw")}
B = "fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024"
G = "_geo20_z2_dz2"
TAU = 0.1
OM_BINS = np.arange(15, 45.01, 2.5)


def load(f):
    sub = f"{f['run']}_logp_le_2p6_sym4"
    ev = pd.read_csv(RESULTS_DIR / sub / "evals.csv")
    ev = ev[ev.kind == "qmc"].merge(pd.read_csv(RESULTS_DIR / f"stationarity_reward_dr4_{f['key']}.csv"), on="idx")
    j = pd.read_csv(RESULTS_DIR / f"chi2_jitter_per_grid_{f['case']}_sym4_logp_le_2p6.csv")
    j = j[j.grid == G]
    T1 = float(np.std(j.chi2.values[1:] - j.chi2.values[0], ddof=1))
    chi2 = ev[f"chi2_{B}_sfratio{G}_sym4_logp_le_2p6"].values
    ev["chi2"] = chi2
    ev["lnL_kin"] = -(chi2 - chi2.min()) / (2 * T1)
    ev["lnL"] = ev.lnL_kin - 0.5 * (np.log(ev.r_plain) / TAU) ** 2
    ev["lnL"] -= ev.lnL.max()
    return ev, T1


def background(galaxy):
    pot = ssl.bar_aligned_potential(0.0, 1.0, galaxy)                     # bar_frac = 0: the family's axisymmetric part
    R = np.arange(0.3, 20.0, 0.01)
    ph = np.linspace(0, 2 * np.pi, 24, endpoint=False)
    vc2 = np.array([-(pot.force(np.column_stack([r * np.cos(ph), r * np.sin(ph), 0 * ph])) *
                      np.column_stack([np.cos(ph), np.sin(ph), 0 * ph])).sum(1).mean() * r for r in R])
    Om = np.sqrt(vc2) / R
    kap = np.sqrt(R * np.gradient(Om ** 2, R) + 4 * Om ** 2)
    full = ssl.bar_aligned_potential(1.0, 1.0, galaxy)
    QT = []
    for r in (1, 2, 3, 4, 5, 6):
        php = np.linspace(0, 2 * np.pi, 72, endpoint=False)
        F = full.force(np.column_stack([r * np.cos(php), r * np.sin(php), 0 * php]))
        Ft = -F[:, 0] * np.sin(php) + F[:, 1] * np.cos(php)
        Fr = (F[:, 0] * np.cos(php) + F[:, 1] * np.sin(php)).mean()
        QT.append(float(np.abs(Ft).max() / abs(Fr)))
    return R, np.sqrt(vc2), Om, kap, QT


def radius(R, curve, Om_b):
    """Outermost radius where curve crosses Om_b from above (curve decreasing through Om_b)."""
    s = curve - Om_b
    k = np.flatnonzero((s[:-1] > 0) & (s[1:] <= 0))
    if not len(k):
        return np.nan
    k = k[-1]
    return float(R[k] + s[k] / (s[k] - s[k + 1]) * (R[k + 1] - R[k]))


def main():
    agama.setUnits(mass=1, length=1, velocity=1)
    out, data = {}, {}
    for name, f in FAM.items():
        ev, T1 = load(f)
        data[name] = ev
        bins = pd.cut(ev.Omega_abs, OM_BINS)
        strong = ev.bar_frac.between(0.9, 1.2)
        prof = pd.DataFrame({"kin_all": ev.groupby(bins, observed=False).lnL_kin.max(), "kin_strong": ev[strong].groupby(bins[strong], observed=False).lnL_kin.max(),
                             "tot_all": ev.groupby(bins, observed=False).lnL.max(), "tot_strong": ev[strong].groupby(bins[strong], observed=False).lnL.max()})
        near = ev.lnL_kin > ev.lnL_kin.max() - 2
        near_t = ev.lnL > -2
        out[name] = dict(T1=T1, chi2_min=float(ev.chi2.min()),
                         profile_Omega_bin_centres=[float(b.mid) for b in prof.index], **{k: [None if np.isnan(v) else round(float(v), 2) for v in prof[k]] for k in prof},
                         near_kin=dict(n=int(near.sum()), Omega=[float(x) for x in np.percentile(ev.Omega_abs[near], [5, 50, 95])],
                                       bar_frac=[float(x) for x in np.percentile(ev.bar_frac[near], [5, 50, 95])],
                                       corr_Omega_lnf=float(np.corrcoef(ev.Omega_abs[near], np.log(ev.bar_frac[near]))[0, 1])),
                         near_tot=dict(n=int(near_t.sum()), Omega=[float(x) for x in np.percentile(ev.Omega_abs[near_t], [5, 50, 95])],
                                       bar_frac=[float(x) for x in np.percentile(ev.bar_frac[near_t], [5, 50, 95])]))
        rr = {}
        for lo, hi in ((0.25, 0.6), (0.6, 0.9), (0.9, 1.2), (1.2, 1.5)):
            m = ev.bar_frac.between(lo, hi)
            sl = np.polyfit(ev.Omega_abs[m], np.log(ev.r_plain[m]), 1)[0]
            rr[f"{lo}-{hi}"] = dict(median_ratio=float(ev.r_plain[m].median()), dlnratio_dOmega_per_10=float(10 * sl),
                                    ratio_Omega_lt30=float(ev.r_plain[m & (ev.Omega_abs < 30)].median()), ratio_Omega_gt32=float(ev.r_plain[m & (ev.Omega_abs > 32)].median()))
        out[name]["ratio_by_bar_frac"] = rr
        R, vc, Om, kap, QT = background(f["galaxy"])
        out[name]["vc_1_2_3_4_5_6_8"] = [round(float(np.interp(r, R, vc)), 1) for r in (1, 2, 3, 4, 5, 6, 8)]
        out[name]["QT_1to6"] = [round(q, 3) for q in QT]
        out[name]["resonances"] = {str(ob): dict(CR=radius(R, Om, ob), ILR=radius(R, Om - kap / 2, ob), OLR=radius(R, Om + kap / 2, ob),
                                                 UHR=radius(R, Om - kap / 4, ob)) for ob in (25, 28, 30, 32, 34, 36)}
        out[name]["_curves"] = (R, vc, Om, kap)
        print(f"== {name}: T1 {T1:.2f}, chi2_min {ev.chi2.min():.1f}")
        print("   Omega bin       :", " ".join(f"{b:5.1f}" for b in out[name]["profile_Omega_bin_centres"]))
        for k in ("kin_all", "kin_strong", "tot_all", "tot_strong"):
            print(f"   {k:16s}:", " ".join("  -  " if v is None else f"{v:5.1f}" for v in out[name][k]))
        print(f"   within 2 of best lnL_kin: n {near.sum()}, Omega 5/50/95% {out[name]['near_kin']['Omega']}, bar_frac {out[name]['near_kin']['bar_frac']}, "
              f"corr(Omega, ln bar_frac) {out[name]['near_kin']['corr_Omega_lnf']:.2f}")
        print(f"   within 2 of best lnL (with term): n {near_t.sum()}, Omega {out[name]['near_tot']['Omega']}, bar_frac {out[name]['near_tot']['bar_frac']}")
        for k, v in rr.items():
            print(f"   ratio, bar_frac {k}: median {v['median_ratio']:.3f}; Omega < 30: {v['ratio_Omega_lt30']:.3f}, > 32: {v['ratio_Omega_gt32']:.3f}; "
                  f"d ln ratio per +10 km/s/kpc {v['dlnratio_dOmega_per_10']:+.3f}")
        print(f"   v_c at 1,2,3,4,5,6,8 kpc: {out[name]['vc_1_2_3_4_5_6_8']}; Q_T at 1-6 kpc (bar_frac 1, S 1): {out[name]['QT_1to6']}")
        for ob, v in out[name]["resonances"].items():
            print(f"   Omega_b {ob}: CR {v['CR']:.2f}, ILR {v['ILR']:.2f}, UHR (4:1) {v['UHR']:.2f}, OLR {v['OLR']:.2f} kpc")
    s, h = data["Sormani+22"].set_index("idx"), data["Hunter+24"].set_index("idx")
    d = (h.chi2 - s.chi2)
    print(f"\nsame parameters, chi2(Hunter+24) - chi2(Sormani+22): median {d.median():.1f}; at bar_frac < 0.6: {d[s.bar_frac < 0.6].median():.1f}; "
          f"0.9-1.2: {d[s.bar_frac.between(0.9, 1.2)].median():.1f}; Omega < 30: {d[s.Omega_abs < 30].median():.1f}; Omega > 33: {d[s.Omega_abs > 33].median():.1f}")
    out["delta_chi2_h24_minus_s22"] = dict(median=float(d.median()), weak=float(d[s.bar_frac < 0.6].median()), strong=float(d[s.bar_frac.between(0.9, 1.2)].median()),
                                          slow=float(d[s.Omega_abs < 30].median()), fast=float(d[s.Omega_abs > 33].median()))
    curves = {k: out[k].pop("_curves") for k in FAM}
    json.dump(out, open(RESULTS_DIR / "family_degeneracy_comparison_dr4.json", "w"), indent=1, default=float)

    import matplotlib.pyplot as plt
    set_style()
    cols = {"Sormani+22": ACCENT, "Hunter+24": BLUE_RAMP[5]}
    fig, ax = plt.subplots(2, 3, figsize=(19, 10.5), layout="constrained")
    for name in FAM:
        o = out[name]
        x = o["profile_Omega_bin_centres"]
        y = lambda k: [np.nan if v is None else v for v in o[k]]
        ax[0, 0].plot(x, y("kin_all"), "-o", color=cols[name], ms=4, label=f"{name}, all bar_frac")
        ax[0, 0].plot(x, y("kin_strong"), "--s", color=cols[name], ms=4, label=f"{name}, bar_frac 0.9–1.2")
        ax[0, 1].plot(x, y("tot_all"), "-o", color=cols[name], ms=4, label=f"{name}, all bar_frac")
        ax[0, 1].plot(x, y("tot_strong"), "--s", color=cols[name], ms=4, label=f"{name}, bar_frac 0.9–1.2")
        ev = data[name]
        near = ev.lnL_kin > ev.lnL_kin.max() - 3
        ax[0, 2].scatter(ev.Omega_abs[near], ev.bar_frac[near], s=12, color=cols[name], alpha=0.7, label=f"{name}: within 3 of its best kinematic ln L")
        for (lo, hi), mk in zip(((0.25, 0.6), (0.9, 1.2)), ("o", "s")):
            m = ev.bar_frac.between(lo, hi)
            bc = pd.cut(ev.Omega_abs[m], OM_BINS)
            med = ev[m].groupby(bc, observed=False).r_plain.median()
            ax[1, 0].plot([b.mid for b in med.index], med.values, "-" + mk, color=cols[name], ms=4, label=f"{name}, bar_frac {lo}–{hi}")
        R, vc, Om, kap = curves[name]
        ax[1, 1].plot(R, vc, color=cols[name], label=name)
        obs = np.arange(20, 45.1, 0.5)
        for k, ls in (("CR", "-"), ("ILR", "--"), ("UHR", ":")):
            curve = {"CR": Om, "ILR": Om - kap / 2, "UHR": Om - kap / 4}[k]
            ax[1, 2].plot(obs, [radius(R, curve, ob) for ob in obs], ls, color=cols[name], label=f"{name} {k}")
    ax[0, 0].set(xlabel="|Ω_b| [km/s/kpc]", ylabel="max kinematic ln L in the bin", ylim=(-25, 1), title="kinematics only (symmetrised χ², T1)")
    ax[0, 1].set(xlabel="|Ω_b| [km/s/kpc]", ylabel="max ln L (kinematics + stationarity τ 0.1)", ylim=(-25, 1), title="with the stationarity term")
    ax[0, 2].set(xlabel="|Ω_b| [km/s/kpc]", ylabel="bar_frac", title="the ridge: points within 3 of each family's best (kinematics)")
    ax[1, 0].set(xlabel="|Ω_b| [km/s/kpc]", ylabel="stationarity ratio A_lib / A_Miras (median)", title="what the term sees at fixed bar strength")
    ax[1, 0].axhline(1, color=INK_2, lw=0.8, ls=":")
    ax[1, 1].set(xlabel="R [kpc]", ylabel="v_c [km/s] (axisymmetric part)", xlim=(0, 10), title="the two axisymmetric backgrounds (same bar)")
    ax[1, 2].set(xlabel="|Ω_b| [km/s/kpc]", ylabel="radius [kpc]", title="corotation, ILR (Ω − κ/2) and 4:1 (Ω − κ/4)")
    for a in ax.flat:
        a.legend(frameon=False, fontsize=7)
    fig.suptitle("Gaia DR4 Miras (log P ≤ 2.6), same 832-point design in both families: Sormani+22 vs Hunter+24 "
                 "(geometric 20 rings, |z| < 2, symmetrised library)", fontsize=11, x=0.01, ha="left")
    savefig(fig, "dr4_mira_sormani22_vs_hunter24_degeneracy_diagnostics")


if __name__ == "__main__":
    main()
