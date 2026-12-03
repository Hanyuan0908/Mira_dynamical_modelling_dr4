"""A Mira PL relation in the Wesenheit W_JKs = Ks - 0.686 (J - Ks) (the Gaia LPV / Lebzelter+2018 coefficient, a steeper
A_K/E(J - Ks) than the 0.473 of Wang & Chen 2019): does it remove the long-period distance bias that the circumstellar J - Ks excess
causes? (User, 2026-12-03.)

Relations compared (form a + b (log P - 2.3) below log P 2.6, a + 0.3 b + c (log P - 2.6) above; index Ks - e (J - Ks)):
  MW e=0.473   Sanders (2023) Milky Way, a -7.40, b -4.52, c -7.06 (adopted)
  LMC e=0.473  Sanders (2023) LMC appendix, a -7.53, b -4.05, c -6.99
  LMC e=0.686  our fit: LMC O-rich Miras with DR4 periods, Delta G >= 0.43 (about Sanders' 0.865 mag peak-to-peak cut; Delta G >= 0.3
               also printed), Sanders' model (broken line + sigma(P) + outliers; calibrate_mira_pl_relation_lmc_dr4.fit), DM 18.477;
               the same code on e = 0.473 as a control
  MW e=0.74    Sanders (2023) Milky Way with the Yuan+2013 extinction coefficients, a -7.74, b -4.66, c -8.04
Tests on the final catalogue's Galactic sample: v_R m = 2 near/far (R 1-4 kpc, |z| < 1 kpc) for all, log P < 2.45, >= 2.45; bulge peak
(KDE mode, |l| < 4, 1 < |b| < 6) by log P; bulge-peak slope with the colour excess E = (J - Ks) - (J - Ks)_0,LMC(P) for short / long;
Bailer-Jones EDR3 geometric distances (predicted EDR3 parallax/error > 5 from each relation's distance, RUWE < 1.4) by log P.
Figure: figures/gaia_dr4_lpv/mira_pl_relation_wesenheit_0686_vs_0473_near_far_bulge_bailer_jones.png
Run: python scripts/test_mira_pl_relation_wesenheit_0686.py
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import DATA_DIR, ACCENT, INK_2, BLUE_RAMP, set_style, savefig
from observe import to_galactocentric
from test_dr4_mira_vR_quadrupole_vs_osarg import m2
from dr4_lalpv_distance_error_model_for_pipeline import bulge_peak
from calibrate_mira_pl_relation_lmc_dr4 import load as load_lmc, fit, KEYS, DM_LMC
from test_mira_extinction_residual_wesenheit import intrinsic_colour

RNG = np.random.default_rng(71)
LP_EDGES = [1.9, 2.2, 2.3, 2.4, 2.45, 2.5, 2.55, 2.6, 2.7, 3.1]


def mag(p, lp):
    lp = np.asarray(lp, float)
    return np.where(lp <= 2.6, p["a"] + p["b"] * (lp - 2.3), p["a"] + 0.3 * p["b"] + p["c"] * (lp - 2.6))


def lmc_fit(e, min_amp, nboot=100):
    s = load_lmc(min_amp)
    W = s["ks_m"] - e * (s["j_m"] - s["ks_m"])
    eW = np.sqrt(((1 + e) * s["ks_msigcom"].fillna(0.03)) ** 2 + (e * s["j_msigcom"].fillna(0.03)) ** 2)
    lp, y, ey = s["logp"].to_numpy(), (W - DM_LMC).to_numpy(), eW.to_numpy()
    t, _ = fit(lp, y, ey)
    bs = np.array([fit(lp[i], y[i], ey[i], start=t)[0] for i in (RNG.integers(0, len(lp), len(lp)) for _ in range(nboot))])
    p = dict(zip(KEYS, t))
    err = dict(zip(KEYS, bs.std(axis=0)))
    print(f"  LMC fit, e = {e}, Delta G >= {min_amp} (N {len(lp):,}): a {p['a']:+.3f} +- {err['a']:.3f}, b {p['b']:+.3f} +- {err['b']:.3f}, "
          f"c {p['c']:+.3f} +- {err['c']:.3f}; ln sigma_2.3 {p['lns']:+.3f} (sigma {np.exp(p['lns']):.3f}), m- {p['msm']:+.3f}, m+ {p['msp']:+.3f}, "
          f"outlier f {1 / (1 + np.exp(-p['lf'])):.3f}")
    return p


def main():
    print("LMC calibrations (DR4 periods, Sanders 2023 model):")
    fits = {}
    for e in [0.473, 0.686]:
        for amp in [0.43, 0.3]:
            fits[(e, amp)] = lmc_fit(e, amp)
    rels = {"MW e=0.473 (Sanders, adopted)": (0.473, dict(a=-7.40, b=-4.52, c=-7.06)),
            "LMC e=0.473 (Sanders)": (0.473, dict(a=-7.53, b=-4.05, c=-6.99)),
            "LMC e=0.686 (our DR4 fit, dG>=0.43)": (0.686, fits[(0.686, 0.43)]),
            "MW e=0.74 (Sanders, Yuan coefficients)": (0.74, dict(a=-7.74, b=-4.66, c=-8.04))}

    f = pd.read_csv(DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv", low_memory=False)
    s = f[f["in_galactic_6d_sample"]].copy()
    s = s.merge(pd.read_csv(DATA_DIR / "gaia_edr3_bailer_jones_distances_for_dr4_miras.csv"), on="source_id", how="left")
    jk = (s["j_m"] - s["ks_m"]).to_numpy()
    s["E"] = jk - intrinsic_colour()(s["logp"].to_numpy())
    L = ((s["l"] + 180) % 360) - 180
    blg = ((L.abs() < 4) & (s["b"].abs() > 1) & (s["b"].abs() < 6)).to_numpy()
    short, long_ = (s["logp"] < 2.45).to_numpy(), (s["logp"] >= 2.45).to_numpy()
    bins = pd.cut(s["logp"], LP_EDGES)
    out = {}
    for name, (e, p) in rels.items():
        d = 10 ** ((s["ks_m"].to_numpy() - e * jk - mag(p, s["logp"].to_numpy())) / 5 - 2)
        o = {"d_ratio": np.median(d / s["d_kpc"].to_numpy())}
        X, Y, Z, VX, VY, VZ = to_galactocentric(s["l"].to_numpy(), s["b"].to_numpy(), d, s["pml"].to_numpy(), s["pmb"].to_numpy(), s["v0"].to_numpy())
        g = pd.DataFrame({"x": X, "y": Y, "z": Z, "vx": VX, "vy": VY})
        for lab, pm in [("all", np.ones(len(s), bool)), ("short", short), ("long", long_)]:
            gg = g[pm]
            qn, qf = m2(gg[gg["x"] < 0], 1, 4, nboot=60), m2(gg[gg["x"] > 0], 1, 4, nboot=60)
            o[f"ratio_{lab}"] = qf["amp"] / qn["amp"]
            o[f"rerr_{lab}"] = o[f"ratio_{lab}"] * np.hypot(qn["amp_err"] / qn["amp"], qf["amp_err"] / qf["amp"])
            o[f"amps_{lab}"] = (qn["amp"], qf["amp"])
        pk = []
        for bb, g2 in pd.Series(d[blg]).groupby(bins[blg].to_numpy(), observed=False):
            pv, pe, n = bulge_peak(g2)
            pk.append((bb.mid, pv, pe, n))
        o["peak"] = np.array(pk, float)
        for lab, pm in [("short", short), ("long", long_)]:
            m = blg & pm
            q = pd.DataFrame({"d": d[m], "E": s["E"].to_numpy()[m]})
            qe = np.percentile(q["E"], [0, 25, 50, 75, 100])
            pkE = np.array([(np.median(q.loc[(q["E"] >= lo) & (q["E"] <= hi), "E"]),) + tuple(bulge_peak(q.loc[(q["E"] >= lo) & (q["E"] <= hi), "d"])[:2])
                            for lo, hi in zip(qe[:-1], qe[1:])])
            ok = np.isfinite(pkE[:, 1])
            o[f"Eslope_{lab}"] = np.polyfit(pkE[ok, 0], np.log(pkE[ok, 1]), 1)[0]
            o[f"Epeaks_{lab}"] = pkE
        poe = (1 / d) / s["edr3_parallax_error"].to_numpy()
        sel = (poe > 5) & (s["edr3_ruwe"].to_numpy() < 1.4) & np.isfinite(s["r_med_geo"].to_numpy())
        dl = pd.Series(np.log(d[sel] / (s["r_med_geo"].to_numpy()[sel] / 1000)))
        bj = []
        for bb, g2 in dl.groupby(bins[sel].to_numpy(), observed=True):
            if len(g2) >= 20:
                bj.append((bb.mid, np.median(g2), 1.2533 * 1.4826 * np.median(np.abs(g2 - np.median(g2))) / np.sqrt(len(g2)), len(g2)))
        o["bj"] = np.array(bj)
        out[name] = o
        print(f"\n=== {name}: median d / d_adopted {o['d_ratio']:.3f}")
        print(f"  far/near: all {o['ratio_all']:.2f} +- {o['rerr_all']:.2f} {np.round(o['amps_all'], 1)}; short {o['ratio_short']:.2f} +- {o['rerr_short']:.2f} "
              f"{np.round(o['amps_short'], 1)}; long {o['ratio_long']:.2f} +- {o['rerr_long']:.2f} {np.round(o['amps_long'], 1)}")
        print("  bulge peak by log P: " + "; ".join(f"{r[0]:.3f}: {r[1]:.2f} +- {r[2]:.2f}" for r in o["peak"] if np.isfinite(r[1])))
        for lab in ["short", "long"]:
            print(f"  bulge peak vs E ({lab}): slope {o[f'Eslope_{lab}']:+.3f} per mag; peaks {np.round(o[f'Epeaks_{lab}'][:, 1], 2)} at E {np.round(o[f'Epeaks_{lab}'][:, 0], 2)}")
        print(f"  Bailer-Jones (predicted poe > 5; N {int(sel.sum()):,}): " + "; ".join(f"{r[0]:.3f}: {r[1]:+.3f} +- {r[2]:.3f} [{int(r[3])}]" for r in o["bj"]))

    set_style()
    fig, axs = plt.subplots(1, 4, figsize=(26, 6))
    cols = ["k", BLUE_RAMP[5], ACCENT, BLUE_RAMP[2]]
    ax = axs[0]
    for k, (name, col) in enumerate(zip(out, cols)):
        o = out[name]
        xs = np.arange(3) + 0.15 * (k - 1.5)
        ax.errorbar(xs, [o["ratio_all"], o["ratio_short"], o["ratio_long"]], yerr=[o["rerr_all"], o["rerr_short"], o["rerr_long"]], color=col, marker="o",
                    ls="none", capsize=2, label=name)
    ax.axhline(1, color=INK_2, lw=0.6)
    ax.set_xticks(range(3))
    ax.set_xticklabels(["all", "log P < 2.45", "log P ≥ 2.45"])
    ax.set_ylabel("v_R m = 2 far / near (R 1–4 kpc, |z| < 1)")
    ax.set_title("(a) near/far asymmetry", loc="left")
    ax.legend(fontsize=7)
    ax = axs[1]
    for name, col in zip(out, cols):
        p_ = out[name]["peak"]
        ok = np.isfinite(p_[:, 1])
        ax.errorbar(p_[ok, 0], p_[ok, 1], yerr=p_[ok, 2], color=col, marker="o", capsize=2, label=name)
    ax.axhspan(7.9, 8.0, color=INK_2, alpha=0.2, lw=0)
    ax.set_xlabel("log P (days)")
    ax.set_ylabel("bulge peak (kpc)")
    ax.set_title("(b) bulge peak by period (grey: unbiased expectation)", loc="left")
    ax.legend(fontsize=7)
    ax = axs[2]
    for k, (name, col) in enumerate(zip(out, cols)):
        o = out[name]
        ax.plot([0 + 0.1 * (k - 1.5), 1 + 0.1 * (k - 1.5)], [o["Eslope_short"], o["Eslope_long"]], color=col, marker="o", ls="none", ms=8, label=name)
    ax.axhline(0, color=INK_2, lw=0.6)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["log P < 2.45", "log P ≥ 2.45"])
    ax.set_ylabel("d ln(bulge peak) / dE(J−Ks) (per mag)")
    ax.set_title("(c) bulge peak against colour excess (0 = no bias with E)", loc="left")
    ax.legend(fontsize=7)
    ax = axs[3]
    for name, col in zip(out, cols):
        r = out[name]["bj"]
        ax.errorbar(r[:, 0], r[:, 1], yerr=r[:, 2], color=col, marker="o", capsize=2, label=name)
    ax.axhline(0, color=INK_2, lw=0.6)
    ax.set_xlabel("log P (days)")
    ax.set_ylabel("median ln(d / d_Bailer-Jones,geo)")
    ax.set_title("(d) against Bailer-Jones EDR3 (predicted ϖ/σ > 5)", loc="left")
    ax.legend(fontsize=7)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/mira_pl_relation_wesenheit_0686_vs_0473_near_far_bulge_bailer_jones")


if __name__ == "__main__":
    main()
