"""Which O-rich Mira period-luminosity relation for the dynamical model? Sanders (2023, MNRAS 523, 2369; arXiv:2304.01671)
W_{Ks,J-Ks} = Ks - 0.473 (J - Ks) relations, form a + b (log P - 2.3) for log P <= 2.6, a + 0.3 b + c (log P - 2.6) above;
scatter sigma = exp(ln sigma_2.3) + m_sigma- (log P - 2.3) below 2.6, exp(ln sigma_2.3) + 0.3 m_sigma- + m_sigma+ (log P - 2.6) above:
  LMC  (appendix table, full LMC, DM 18.477; = the "ZS23" relation used so far): a -7.53, b -4.05, c -6.99; ln s -1.47, m- 0.20, m+ 0.89
  MW   (main table, Milky Way disc Miras with Gaia EDR3 parallaxes; bulge |l| < 15, |b| < 10 and |b| < 3 excluded):
       a -7.40, b -4.52, c -7.06; ln s -1.90, m- 0.01, m+ 1.42
On the 6D Mira table (mira_lc RV release v1, data/gaia_dr4_mira_6d_mira_lc_vlos_v1.csv): (1) the two relations against each other;
(2) DR4 parallax - tentative_parallax_bias vs 1/d by log P (RUWE < 1.4, predicted parallax_over_error > 5, d 2-14 kpc);
(3) the bulge peak (KDE mode, |l| < 4 deg, 1 < |b| < 6 deg) by log P against the 7.9-8.0 kpc expected for an unbiased scale;
(4) v_R m = 2 near (x < 0) / far (x > 0) at R 1-4 kpc, |z| < 1 kpc; (5) each relation's scatter model sigma(P).
Figure: figures/gaia_dr4_lpv/mira_pl_relation_sanders2023_lmc_vs_mw_parallax_bulge_and_near_far_test.png
Run: python scripts/compare_mira_pl_relations_sanders2023_lmc_vs_mw.py
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import DATA_DIR, ACCENT, INK_2, BLUE_RAMP, set_style, savefig
from select_galactic_field_orich_miras_gaia_2mass import read_dr4_columns
from test_dr4_mira_vR_quadrupole_vs_osarg import m2
from dr4_lalpv_distance_error_model_for_pipeline import bulge_peak
from test_dr4_mira_distance_bias_and_near_far_asymmetry import six_d, LP_EDGES, robust_sd

REL = {"LMC (Sanders 2023 appendix; = ZS23 as used)": dict(a=-7.53, b=-4.05, c=-6.99, lns=-1.47, msm=0.20, msp=0.89),
       "MW (Sanders 2023 main table)": dict(a=-7.40, b=-4.52, c=-7.06, lns=-1.90, msm=0.01, msp=1.42)}
COL = {0: ACCENT, 1: BLUE_RAMP[5]}


def mag(r, lp):
    lp = np.asarray(lp, float)
    return np.where(lp <= 2.6, r["a"] + r["b"] * (lp - 2.3), r["a"] + 0.3 * r["b"] + r["c"] * (lp - 2.6))


def sig(r, lp):
    lp = np.asarray(lp, float)
    s0 = np.exp(r["lns"])
    return np.where(lp <= 2.6, s0 + r["msm"] * (lp - 2.3), s0 + 0.3 * r["msm"] + r["msp"] * (lp - 2.6))


def main():
    s = pd.read_csv(DATA_DIR / "gaia_dr4_mira_6d_mira_lc_vlos_v1.csv")
    s = s[np.isfinite(s["d_kpc"]) & (s["d_kpc"] < 30)].copy()
    s["source_id_dr4"] = s["source_id_dr4"].astype("Int64")
    W = s["ks_m"] - 0.473 * (s["j_m"] - s["ks_m"])
    names = list(REL)
    for k, nm in enumerate(names):
        s[f"d{k}"] = 10 ** ((W - mag(REL[nm], s["logp"])) / 5 - 2)
    print(f"6D Miras (v1, d < 30 kpc): {len(s):,}; check: LMC relation reproduces the table distances: median d0 / d_kpc "
          f"{np.median(s['d0'] / s['d_kpc']):.4f} (long-branch constant -8.745 here vs -8.75 in the code)")
    lps = [2.0, 2.1, 2.2, 2.3, 2.4, 2.5, 2.6, 2.7, 2.8, 2.9]
    print("\n1. M(MW) - M(LMC) (mag; positive = MW fainter = closer) and d_MW / d_LMC: " +
          "; ".join(f"log P {x}: {float(mag(REL[names[1]], x) - mag(REL[names[0]], x)):+.3f} ({10 ** (-0.2 * float(mag(REL[names[1]], x) - mag(REL[names[0]], x))):.3f})" for x in lps))
    print("   scatter sigma(P) (mag) LMC / MW: " + "; ".join(f"{x}: {float(sig(REL[names[0]], x)):.3f} / {float(sig(REL[names[1]], x)):.3f}" for x in lps))
    pct = np.percentile(s["logp"], [5, 25, 50, 75, 95])
    print(f"   sample log P percentiles 5/25/50/75/95: {pct.round(2)}")

    a = read_dr4_columns("gaiadr4_lpv_astrometry.fits", s["source_id_dr4"].dropna().astype(np.int64),
                         ["parallax", "parallax_error", "tentative_parallax_bias"]).rename(columns={"source_id": "source_id_dr4"})
    a["source_id_dr4"] = a["source_id_dr4"].astype("Int64")
    s = s.merge(a, on="source_id_dr4", how="left")
    plx = s["parallax"] - s["tentative_parallax_bias"]
    bins = pd.cut(s["logp"], LP_EDGES)
    L = ((s["l"] + 180) % 360) - 180
    blg = (L.abs() < 4) & (s["b"].abs() > 1) & (s["b"].abs() < 6)
    res = {}
    for k, nm in enumerate(names):
        d = s[f"d{k}"]
        delta = np.log(np.clip(d * plx, 1e-3, None))
        ok = (s["ruwe"] < 1.4) & np.isfinite(plx) & ((1 / d) / s["parallax_error"] > 5) & (d >= 2) & (d < 14)
        rows = []
        for b, g in delta[ok].groupby(bins[ok], observed=True):
            if len(g) >= 30:
                rows.append((b.mid, np.median(g), 1.2533 * robust_sd(g) / np.sqrt(len(g)), len(g)))
        pk = []
        for b, g in d[blg].groupby(bins[blg], observed=False):
            p, e, n = bulge_peak(g)
            pk.append((b.mid, p, e, n))
        g6 = six_d(s, d.to_numpy())
        q = {}
        for sub, msk in [("all", np.ones(len(s), bool)), ("log P < 2.45", (s["logp"] < 2.45).to_numpy()), ("log P >= 2.45", (s["logp"] >= 2.45).to_numpy())]:
            gg = g6[msk]
            q[sub] = (m2(gg, 1, 4), m2(gg[gg["x"] < 0], 1, 4), m2(gg[gg["x"] > 0], 1, 4))
        res[nm] = dict(plx=np.array(rows), peak=np.array(pk, float), m2=q, d_all_med=float(np.median(delta[ok])), n_ok=int(ok.sum()))
        print(f"\n=== {nm}")
        print(f"2. parallax (RUWE < 1.4, predicted poe > 5, d 2-14 kpc; N {ok.sum():,}): overall median ln(d plx) {np.median(delta[ok]):+.3f}; by log P: "
              + "; ".join(f"{r[0]:.3f}: {r[1]:+.3f} +- {r[2]:.3f} [{int(r[3])}]" for r in rows))
        print("3. bulge peak (1 < |b| < 6, |l| < 4) by log P: " + "; ".join(f"{p[0]:.3f}: {p[1]:.2f} +- {p[2]:.2f} [{int(p[3])}]" for p in pk))
        for sub, (qa, qn, qf) in q.items():
            print(f"4. v_R m = 2, {sub}: all {qa['amp']:.1f} +- {qa['amp_err']:.1f} @ {qa['node']:+.0f}; near {qn['amp']:.1f} +- {qn['amp_err']:.1f} "
                  f"@ {qn['node']:+.0f}; far {qf['amp']:.1f} +- {qf['amp_err']:.1f} @ {qf['node']:+.0f}; far/near {qf['amp'] / qn['amp']:.2f}")

    # ---------- figure ----------
    set_style()
    fig, axs = plt.subplots(2, 3, figsize=(20, 11.5))
    x = np.linspace(1.9, 3.0, 300)
    ax = axs[0, 0]
    for k, nm in enumerate(names):
        ax.plot(x, mag(REL[nm], x), color=COL[k], lw=2, label=nm)
    ax.invert_yaxis()
    ax.set_xlabel("log P (days)")
    ax.set_ylabel(r"$M_{W_{Ks,J-Ks}}$ (mag)")
    ax.set_title("(a) the two Sanders (2023) O-rich relations", loc="left")
    ax.legend(fontsize=8)
    ax = axs[0, 1]
    ax.plot(x, mag(REL[names[1]], x) - mag(REL[names[0]], x), color="k", lw=2)
    ax.axhline(0, color=INK_2, lw=0.6)
    ax.hist(s["logp"], bins=np.arange(1.9, 3.01, 0.025), weights=np.full(len(s), 0.25 / len(s) / 0.025 * 0.4), color="#c9c8c3",
            alpha=0.8, label="sample log P distribution (arbitrary scale)")
    ax.set_xlabel("log P (days)")
    ax.set_ylabel("M(MW) − M(LMC) (mag; positive: MW relation fainter, closer)")
    ax.set_title("(b) difference between the relations", loc="left")
    ax.legend(fontsize=8)
    ax = axs[0, 2]
    for k, nm in enumerate(names):
        ax.plot(x, 100 * np.log(10) / 5 * sig(REL[nm], x), color=COL[k], lw=2, label=nm)
    ax.set_xlabel("log P (days)")
    ax.set_ylabel("scatter about the relation (% in distance)")
    ax.set_title("(c) scatter models σ(P) (single-epoch 2MASS)", loc="left")
    ax.legend(fontsize=8)
    ax = axs[1, 0]
    for k, nm in enumerate(names):
        r = res[nm]["plx"]
        ax.errorbar(r[:, 0] + 0.005 * k, r[:, 1], yerr=r[:, 2], color=COL[k], marker="o", capsize=2, label=f"{nm}")
    ax.axhline(0, color=INK_2, lw=0.6)
    ax.set_xlabel("log P (days)")
    ax.set_ylabel(r"median ln($d\,\varpi$) (positive: distance too far)")
    ax.set_title("(d) against DR4 parallaxes (RUWE < 1.4, predicted ϖ/σ > 5, d 2–14 kpc)", loc="left")
    ax.legend(fontsize=8)
    ax = axs[1, 1]
    for k, nm in enumerate(names):
        p = res[nm]["peak"]
        ax.errorbar(p[:, 0] + 0.005 * k, p[:, 1], yerr=p[:, 2], color=COL[k], marker="o", capsize=2, label=nm)
    ax.axhspan(7.9, 8.0, color=INK_2, alpha=0.2, lw=0)
    ax.set_xlabel("log P (days)")
    ax.set_ylabel("PL-distance peak toward the bulge (kpc)")
    ax.set_title("(e) bulge peak, |l| < 4°, 1° < |b| < 6° (grey: unbiased expectation)", loc="left")
    ax.legend(fontsize=8)
    ax = axs[1, 2]
    subs = ["all", "log P < 2.45", "log P >= 2.45"]
    for k, nm in enumerate(names):
        for j, sub in enumerate(subs):
            qa, qn, qf = res[nm]["m2"][sub]
            xx = j + 0.18 * (k - 0.5)
            ax.errorbar([xx - 0.04], [qn["amp"]], yerr=[qn["amp_err"]], color=COL[k], marker="v", ms=8, capsize=2, ls="none",
                        label=f"{nm}: near" if j == 0 else None)
            ax.errorbar([xx + 0.04], [qf["amp"]], yerr=[qf["amp_err"]], color=COL[k], marker="^", ms=8, capsize=2, ls="none", mfc="white",
                        label=f"{nm}: far" if j == 0 else None)
    ax.set_xticks(range(3))
    ax.set_xticklabels(subs)
    ax.set_ylabel(r"$\langle v_R\rangle$ m = 2 amplitude, R 1–4 kpc (km/s)")
    ax.set_title("(f) near (▼) and far (△) side of the v_R butterfly", loc="left")
    ax.legend(fontsize=7)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/mira_pl_relation_sanders2023_lmc_vs_mw_parallax_bulge_and_near_far_test")


if __name__ == "__main__":
    main()
