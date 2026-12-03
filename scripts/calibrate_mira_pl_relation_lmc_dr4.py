"""Our own O-rich Mira period-luminosity relation, calibrated in the LMC with Gaia DR4 periods and single-epoch 2MASS, and
compared with the Sanders (2023) LMC relation we use (a -7.53 +- 0.03, b -4.05 +- 0.06, c -6.99 +- 0.34; ln sigma_2.3 -1.47,
m_sigma- 0.20, m_sigma+ 0.89; MNRAS 523, 2369, appendix table). No Gaia parallaxes are used (Decision (user) 2026-12-03:
the parallax zero point is not trusted; calibrate in the LMC).

Sample: LMC DR4 LPVs within 8 deg (load_lmc_2mass) with a G model, Delta G (dominant-fundamental G semi-amplitude) >= 0.3
(the Mira definition used for our Milky Way sample), 2MASS J and Ks quality A-C, Gaia-2MASS O-rich by the Lebzelter et al.
(2018) LMC boundary (as plot_lmc_orich_mira_plr_gaia_2mass_classification.py), 1.9 <= log P <= 3.0 (80-1000 d, as Sanders).
Index: W_KJK = Ks - 0.473 (J - Ks) (Wang & Chen 2019 law, as Sanders). Distance modulus 18.477 (Pietrzynski et al. 2019).
Model (Sanders 2023, appendix): mean a + b (log P - 2.3) below log P 2.6, a + 0.3 b + c (log P - 2.6) above; scatter
sigma(P) = exp(ln s) + m- (log P - 2.3) below, exp(ln s) + 0.3 m- + m+ (log P - 2.6) above, added in quadrature to the 2MASS
errors; a Gaussian outlier component (fraction f, extra width s_out). Maximum likelihood; 300 bootstrap resamples for errors.
Variants: Delta G >= 0.43 (about Sanders' peak-to-peak 0.865 mag), r < 3 deg, r 3-8 deg, the LMC disc geometry (van der Marel
& Cioni 2001 with the centre (82.25, -69.5), position angle 159.59 deg and inclination 33.14 deg used by Sanders).
Then: M_ours - M_Sanders by period, and what it does to the Milky Way 6D Miras (v1): distance ratio by period and the v_R m = 2
near / far sides.
Figure: figures/gaia_dr4_lpv/mira_pl_relation_lmc_calibration_dr4_vs_sanders2023.png
Run: python scripts/calibrate_mira_pl_relation_lmc_dr4.py
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import minimize

from common import DATA_DIR, ACCENT, INK_2, BLUE_RAMP, set_style, savefig
from check_dr4_lpv_2mass_crossmatch_lmc import load_lmc_2mass
from compare_dr3_mira_cut_on_dr4_lmc import dr4_photometry
from plot_lmc_orich_mira_plr_gaia_2mass_classification import boundary
from test_dr4_mira_vR_quadrupole_vs_osarg import m2
from test_dr4_mira_distance_bias_and_near_far_asymmetry import six_d

DM_LMC = 18.477
S23 = dict(a=-7.53, b=-4.05, c=-6.99, lns=-1.47, msm=0.20, msp=0.89)
S23_ERR = dict(a=0.03, b=0.06, c=0.34, lns=0.03, msm=0.04, msp=0.27)
LMC_C, LMC_PA, LMC_I = (82.25, -69.5), 159.59, 33.14
RNG = np.random.default_rng(23)


def mean_mag(p, lp):
    return np.where(lp <= 2.6, p["a"] + p["b"] * (lp - 2.3), p["a"] + 0.3 * p["b"] + p["c"] * (lp - 2.6))


def scatter(p, lp):
    s0 = np.exp(p["lns"])
    return np.where(lp <= 2.6, s0 + p["msm"] * (lp - 2.3), s0 + 0.3 * p["msm"] + p["msp"] * (lp - 2.6))


def geometry_dm(ra, dec):
    """Distance-modulus offset of each star from the LMC centre for an inclined disc (van der Marel & Cioni 2001):
    D/D0 = cos i / (cos i cos rho - sin i sin rho sin(phi - theta))."""
    a0, d0 = np.radians(LMC_C)
    a, d = np.radians(ra), np.radians(dec)
    cosr = np.cos(d) * np.cos(d0) * np.cos(a - a0) + np.sin(d) * np.sin(d0)
    rho = np.arccos(np.clip(cosr, -1, 1))
    phi = np.arctan2(np.cos(d) * np.sin(a - a0), np.sin(d) * np.cos(d0) - np.cos(d) * np.sin(d0) * np.cos(a - a0))
    i, th = np.radians(LMC_I), np.radians(LMC_PA)
    ratio = np.cos(i) / (np.cos(i) * np.cos(rho) - np.sin(i) * np.sin(rho) * np.sin(phi - th))
    return 5 * np.log10(ratio), np.degrees(rho)


def load(min_amp=0.3):
    m, _ = load_lmc_2mass()
    p = m[m["has_model"]].copy()
    p["logp"] = np.log10(p["period"])
    p = p.merge(dr4_photometry(set(p["source_id"])), on="source_id", how="left")
    q = p["ph_qual"].fillna("XXX")
    ok = (q.str[0].isin(list("ABC")) & q.str[2].isin(list("ABC")) & np.isfinite(p["j_m"]) & np.isfinite(p["ks_m"])
          & np.isfinite(p["phot_bp_mean_mag"]) & np.isfinite(p["phot_rp_mean_mag"]))
    s = p[(p["amp_g_dom"] >= min_amp) & ok].copy()
    s["dW"] = (s["phot_rp_mean_mag"] - 1.3 * (s["phot_bp_mean_mag"] - s["phot_rp_mean_mag"])) - (s["ks_m"] - 0.686 * (s["j_m"] - s["ks_m"]))
    s = s[s["dW"] < boundary(s["ks_m"])]
    s = s[(s["logp"] >= 1.9) & (s["logp"] <= 3.0)].copy()
    s["W"] = s["ks_m"] - 0.473 * (s["j_m"] - s["ks_m"])
    s["eW"] = np.sqrt((1.473 * s["ks_msigcom"].fillna(0.03)) ** 2 + (0.473 * s["j_msigcom"].fillna(0.03)) ** 2)
    s["ddm_geom"], s["rho"] = geometry_dm(s["tmass_ra"].to_numpy(), s["tmass_dec"].to_numpy())
    return s


KEYS = ["a", "b", "c", "lns", "msm", "msp", "lf", "lso"]


def nll(t, lp, y, ey):
    p = dict(zip(KEYS, t))
    mu = mean_mag(p, lp)
    sg = scatter(p, lp)
    if np.any(sg <= 0.01):
        return 1e12
    v1 = sg ** 2 + ey ** 2
    v2 = v1 + np.exp(p["lso"]) ** 2
    f = 1 / (1 + np.exp(-p["lf"]))
    r2 = (y - mu) ** 2
    like = (1 - f) * np.exp(-0.5 * r2 / v1) / np.sqrt(2 * np.pi * v1) + f * np.exp(-0.5 * r2 / v2) / np.sqrt(2 * np.pi * v2)
    return -np.sum(np.log(like + 1e-300))


def fit(lp, y, ey, start=None):
    t0 = np.array([S23["a"], S23["b"], S23["c"], S23["lns"], S23["msm"], S23["msp"], -3.0, np.log(1.0)]) if start is None else start
    best = None
    for st in [t0, t0 + np.array([0, 0, 0, 0, 0, 0, 1.0, 0.3])]:
        r = minimize(nll, st, args=(lp, y, ey), method="Nelder-Mead", options=dict(maxiter=20000, maxfev=20000, xatol=1e-5, fatol=1e-6))
        r = minimize(nll, r.x, args=(lp, y, ey), method="Powell", options=dict(xtol=1e-6, ftol=1e-9, maxfev=20000))
        if best is None or r.fun < best.fun:
            best = r
    return best.x, best.fun


def fit_with_errors(s, geom=False, nboot=300):
    lp = s["logp"].to_numpy()
    y = (s["W"] - DM_LMC - (s["ddm_geom"] if geom else 0.0)).to_numpy()
    ey = s["eW"].to_numpy()
    t, f0 = fit(lp, y, ey)
    bs = []
    for _ in range(nboot):
        i = RNG.integers(0, len(lp), len(lp))
        bs.append(fit(lp[i], y[i], ey[i], start=t)[0])
    bs = np.array(bs)
    return t, bs, f0


def fmt(t, bs):
    out = []
    for k, (v, e) in enumerate(zip(t, bs.std(axis=0))):
        if KEYS[k] == "lf":
            out.append(f"f {1 / (1 + np.exp(-v)):.3f}")
        elif KEYS[k] == "lso":
            out.append(f"s_out {np.exp(v):.2f}")
        else:
            out.append(f"{KEYS[k]} {v:+.3f} +- {e:.3f}")
    return ", ".join(out)


def main():
    lps = np.array([2.0, 2.1, 2.2, 2.3, 2.4, 2.5, 2.6, 2.7, 2.8, 2.9])
    runs = {}
    base = load(0.3)
    print(f"LMC O-rich Miras (Delta G >= 0.3, 2MASS A-C, Gaia-2MASS O-rich, 1.9 <= log P <= 3.0): {len(base):,}; "
          f"log P percentiles 5/50/95 {np.percentile(base['logp'], [5, 50, 95]).round(2)}; per 0.1 dex above 2.6: "
          f"{np.histogram(base['logp'], bins=[2.6, 2.7, 2.8, 2.9, 3.0])[0]}; geometry ddm percentiles 5/50/95 "
          f"{np.percentile(base['ddm_geom'], [5, 50, 95]).round(3)}")
    variants = [("baseline: Delta G >= 0.3, r < 8 deg", base, False),
                ("+ LMC disc geometry", base, True),
                ("Delta G >= 0.43 (~ Sanders' 0.865 peak-to-peak)", load(0.43), False),
                ("r < 3 deg", base[base["rho"] < 3], False),
                ("r 3-8 deg", base[base["rho"] >= 3], False)]
    for lab, s, geom in variants:
        t, bs, f0 = fit_with_errors(s, geom)
        runs[lab] = (t, bs, len(s))
        p = dict(zip(KEYS, t))
        d = np.array([mean_mag(dict(zip(KEYS, b)), lps) - mean_mag(S23, lps) for b in bs])
        print(f"\n{lab}: N {len(s):,}; -lnL {f0:.1f}\n   {fmt(t, bs)}")
        print("   M_ours - M_Sanders (mag; negative = ours brighter = MW distances larger): " +
              "; ".join(f"{x:.1f}: {float(mean_mag(p, x) - mean_mag(S23, x)):+.3f} +- {e:.3f}" for x, e in zip(lps, d.std(axis=0))))
        print("   sigma(P) ours / Sanders (mag): " + "; ".join(f"{x:.1f}: {float(scatter(p, x)):.3f} / {float(scatter(S23, x)):.3f}" for x in lps))
    print("\nSanders (2023) LMC, for reference: " + ", ".join(f"{k} {S23[k]:+.2f} +- {S23_ERR[k]:.2f}" for k in S23))

    # ---- what it does to the Milky Way Miras ----
    t = runs["baseline: Delta G >= 0.3, r < 8 deg"][0]
    p = dict(zip(KEYS, t))
    mw = pd.read_csv(DATA_DIR / "gaia_dr4_mira_6d_mira_lc_vlos_v1.csv")
    mw = mw[np.isfinite(mw["d_kpc"]) & (mw["d_kpc"] < 30)].copy()
    W = mw["ks_m"] - 0.473 * (mw["j_m"] - mw["ks_m"])
    d_s23 = 10 ** ((W - mean_mag(S23, mw["logp"])) / 5 - 2)
    d_new = 10 ** ((W - mean_mag(p, mw["logp"])) / 5 - 2)
    rr = d_new / d_s23
    print(f"\nMilky Way 6D Miras (v1, {len(mw):,}): d_ours / d_Sanders median {np.median(rr):.4f}; by log P: " +
          "; ".join(f"{lo}-{hi}: {np.median(rr[(mw['logp'] >= lo) & (mw['logp'] < hi)]):.3f}" for lo, hi in
                    [(1.9, 2.2), (2.2, 2.4), (2.4, 2.5), (2.5, 2.6), (2.6, 2.7), (2.7, 3.1)]))
    near_far = {}
    for lab, d in [("Sanders LMC (current)", d_s23.to_numpy()), ("our LMC calibration", d_new.to_numpy())]:
        g = six_d(mw, d)
        for sub, msk in [("all", np.ones(len(mw), bool)), ("log P < 2.45", (mw["logp"] < 2.45).to_numpy()), ("log P >= 2.45", (mw["logp"] >= 2.45).to_numpy())]:
            gg = g[msk]
            qa, qn, qf = m2(gg, 1, 4), m2(gg[gg["x"] < 0], 1, 4), m2(gg[gg["x"] > 0], 1, 4)
            near_far[(lab, sub)] = (qa, qn, qf)
            print(f"   {lab}, {sub}: all {qa['amp']:.1f} +- {qa['amp_err']:.1f} @ {qa['node']:+.0f}; near {qn['amp']:.1f} @ {qn['node']:+.0f}; "
                  f"far {qf['amp']:.1f} @ {qf['node']:+.0f}; far/near {qf['amp'] / qn['amp']:.2f}")

    # ---------- figure ----------
    set_style()
    fig, axs = plt.subplots(1, 3, figsize=(20, 6.2))
    ax = axs[0]
    s = base
    ax.scatter(s["logp"], s["W"] - DM_LMC, s=5, lw=0, color=INK_2, alpha=0.5, label=f"LMC O-rich Miras, ΔG ≥ 0.3 ({len(s):,})")
    x = np.linspace(1.9, 3.0, 300)
    ax.plot(x, mean_mag(p, x), color=ACCENT, lw=2.2, label="our LMC fit (DR4 periods)")
    ax.fill_between(x, mean_mag(p, x) - scatter(p, x), mean_mag(p, x) + scatter(p, x), color=ACCENT, alpha=0.15, lw=0)
    ax.plot(x, mean_mag(S23, x), color=BLUE_RAMP[5], lw=1.8, ls="--", label="Sanders (2023) LMC (current)")
    ax.invert_yaxis()
    ax.set_ylim(-5.5, -12)
    ax.set_xlabel("log P (days; DR4 dominant period)")
    ax.set_ylabel(r"$W_{K_s,J-K_s} - 18.477$ (mag)")
    ax.set_title("(a) LMC calibration (no parallaxes); band: fitted scatter", loc="left")
    ax.legend(fontsize=8)
    ax = axs[1]
    cols = [ACCENT, "k", BLUE_RAMP[3], BLUE_RAMP[5], "#8a8984"]
    for (lab, (t_, bs_, n_)), col in zip(runs.items(), cols):
        p_ = dict(zip(KEYS, t_))
        dd = np.array([mean_mag(dict(zip(KEYS, b)), x) - mean_mag(S23, x) for b in bs_])
        ax.plot(x, mean_mag(p_, x) - mean_mag(S23, x), color=col, lw=1.8, label=f"{lab} (N {n_:,})")
        if lab.startswith("baseline"):
            ax.fill_between(x, np.percentile(dd, 16, axis=0), np.percentile(dd, 84, axis=0), color=col, alpha=0.2, lw=0)
    ax.axhline(0, color=INK_2, lw=0.6)
    ax.set_xlabel("log P (days)")
    ax.set_ylabel("M_ours − M_Sanders (mag; negative: ours brighter)")
    ax.set_title("(b) difference from the relation in use (band: bootstrap 16–84%)", loc="left")
    ax.legend(fontsize=7)
    ax = axs[2]
    subs = ["all", "log P < 2.45", "log P >= 2.45"]
    for k, lab in enumerate(["Sanders LMC (current)", "our LMC calibration"]):
        for j, sub in enumerate(subs):
            qa, qn, qf = near_far[(lab, sub)]
            xx = j + 0.2 * (k - 0.5)
            ax.errorbar([xx - 0.04], [qn["amp"]], yerr=[qn["amp_err"]], color=[BLUE_RAMP[5], ACCENT][k], marker="v", ms=8, capsize=2, ls="none",
                        label=f"{lab}: near" if j == 0 else None)
            ax.errorbar([xx + 0.04], [qf["amp"]], yerr=[qf["amp_err"]], color=[BLUE_RAMP[5], ACCENT][k], marker="^", ms=8, capsize=2, ls="none",
                        mfc="white", label=f"{lab}: far" if j == 0 else None)
    ax.set_xticks(range(3))
    ax.set_xticklabels(subs)
    ax.set_ylabel(r"$\langle v_R\rangle$ m = 2 amplitude, R 1–4 kpc (km/s)")
    ax.set_title("(c) Milky Way Miras: near (▼) and far (△) side", loc="left")
    ax.legend(fontsize=8)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/mira_pl_relation_lmc_calibration_dr4_vs_sanders2023")


if __name__ == "__main__":
    main()
