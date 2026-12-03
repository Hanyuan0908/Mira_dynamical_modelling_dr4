"""The LMC O-rich Mira period-luminosity relation in two Wesenheit indices, W = Ks - e (J - Ks) with e = 0.686 and e = 0.473, and the
scatter about each as a function of period.

Sample: LMC O-rich Miras with DR4 periods, Delta G >= 0.43 (about Sanders 2023's peak-to-peak 0.865 mag cut), 2MASS J and Ks A-C,
Gaia-2MASS O-rich (calibrate_mira_pl_relation_lmc_dr4.load). Fits: Sanders (2023) model (broken line at log P 2.6, sigma(P) =
exp(ln s) + m- (log P - 2.3), + m+ above 2.6, Gaussian outliers; calibrate_mira_pl_relation_lmc_dr4.fit), DM 18.477.
Measured scatter per 0.1 dex: robust sd (1.4826 MAD) of the residuals and the 3-sigma-clipped sd, against the fitted sigma(P).
Figure: figures/gaia_dr4_lpv/lmc_mira_period_luminosity_relation_wesenheit_0686_vs_0473_and_scatter_by_period.png
Run: python scripts/plot_lmc_mira_pl_relation_w0686_vs_w0473.py
"""
import numpy as np
import matplotlib.pyplot as plt

from common import ACCENT, INK_2, BLUE_RAMP, set_style, savefig
from calibrate_mira_pl_relation_lmc_dr4 import load as load_lmc, fit, KEYS, DM_LMC


def mag(p, lp):
    return np.where(lp <= 2.6, p["a"] + p["b"] * (lp - 2.3), p["a"] + 0.3 * p["b"] + p["c"] * (lp - 2.6))


def sig(p, lp):
    s0 = np.exp(p["lns"])
    return np.where(lp <= 2.6, s0 + p["msm"] * (lp - 2.3), s0 + 0.3 * p["msm"] + p["msp"] * (lp - 2.6))


def robust_sd(x):
    x = np.asarray(x, float)
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def clipped_sd(x, n=3.0):
    x = np.asarray(x, float)
    k = np.ones(len(x), bool)
    for _ in range(10):
        m, sd = np.mean(x[k]), np.std(x[k])
        k = np.abs(x - m) < n * sd
    return np.std(x[k]), k.mean()


def main():
    s = load_lmc(0.43)
    lp = s["logp"].to_numpy()
    res = {}
    for e in [0.473, 0.686]:
        W = (s["ks_m"] - e * (s["j_m"] - s["ks_m"])).to_numpy()
        eW = np.sqrt(((1 + e) * s["ks_msigcom"].fillna(0.03)) ** 2 + (e * s["j_msigcom"].fillna(0.03)) ** 2).to_numpy()
        t, _ = fit(lp, W - DM_LMC, eW)
        p = dict(zip(KEYS, t))
        r = W - DM_LMC - mag(p, lp)
        rows = []
        for lo in np.arange(1.9, 2.9, 0.1):
            m = (lp >= lo) & (lp < lo + 0.1)
            if m.sum() >= 15:
                csd, kept = clipped_sd(r[m])
                rows.append((lo + 0.05, robust_sd(r[m]), csd, kept, m.sum(), float(sig(p, lo + 0.05))))
        res[e] = dict(p=p, W=W, r=r, rows=np.array(rows))
        print(f"e = {e}: N {len(lp):,}; a {p['a']:+.3f}, b {p['b']:+.3f}, c {p['c']:+.3f}; sigma(P) = {np.exp(p['lns']):.3f} + {p['msm']:.3f} (logP - 2.3), "
              f"+ {p['msp']:.3f} per dex above 2.6; outlier f {1 / (1 + np.exp(-p['lf'])):.3f}")
        print("   per 0.1 dex: log P: robust sd / 3-sigma-clipped sd (kept) / fitted sigma [N]: " +
              "; ".join(f"{q[0]:.2f}: {q[1]:.3f} / {q[2]:.3f} ({q[3]:.2f}) / {q[5]:.3f} [{int(q[4])}]" for q in rows))
        m = (lp >= 2.0) & (lp < 2.6)
        print(f"   log P 2.0-2.6 overall: robust sd {robust_sd(r[m]):.3f}, clipped sd {clipped_sd(r[m])[0]:.3f} (N {m.sum():,}); "
              f"distance error {100 * np.log(10) / 5 * robust_sd(r[m]):.1f}%")
    d = res[0.686]["r"] - res[0.473]["r"]
    print(f"residual difference (0.686 - 0.473) per star: median {np.median(d):+.4f}, robust sd {robust_sd(d):.4f} mag; correlation of the two residuals "
          f"{np.corrcoef(res[0.686]['r'], res[0.473]['r'])[0, 1]:.3f}")

    set_style()
    fig, axs = plt.subplots(1, 4, figsize=(25, 6))
    x = np.linspace(1.9, 2.95, 300)
    for ax, e, col in [(axs[0], 0.686, ACCENT), (axs[1], 0.473, BLUE_RAMP[5])]:
        q = res[e]
        ax.scatter(lp, q["W"] - DM_LMC, s=6, lw=0, color=INK_2, alpha=0.6, label=f"LMC O-rich Miras, ΔG ≥ 0.43 ({len(lp):,})")
        ax.plot(x, mag(q["p"], x), color=col, lw=2.2, label=f"fit: {q['p']['a']:.3f} {q['p']['b']:+.3f}(log P − 2.3); slope {q['p']['c']:.2f} above 2.6")
        ax.fill_between(x, mag(q["p"], x) - sig(q["p"], x), mag(q["p"], x) + sig(q["p"], x), color=col, alpha=0.18, lw=0, label="fitted scatter σ(P)")
        ax.invert_yaxis()
        ax.set_xlabel("log P (days; DR4 dominant period)")
        ax.set_ylabel(fr"$K_s - {e}\,(J - K_s) - 18.477$ (mag)")
        ax.set_title(f"({'a' if e == 0.686 else 'b'}) LMC PL relation, Wesenheit coefficient {e}", loc="left")
        ax.legend(fontsize=8, loc="upper left")
    ax = axs[2]
    for e, col, off in [(0.686, ACCENT, 0.006), (0.473, BLUE_RAMP[5], -0.006)]:
        ax.scatter(lp + off, res[e]["r"], s=5, lw=0, color=col, alpha=0.5, label=f"e = {e}")
    ax.axhline(0, color=INK_2, lw=0.6)
    ax.set_ylim(1.5, -1.5)
    ax.set_xlabel("log P (days)")
    ax.set_ylabel("residual about the fit (mag; up = brighter)")
    ax.set_title("(c) residuals of the two fits", loc="left")
    ax.legend(fontsize=8, markerscale=3)
    ax = axs[3]
    for e, col, mk in [(0.686, ACCENT, "o"), (0.473, BLUE_RAMP[5], "s")]:
        q = res[e]["rows"]
        ax.plot(q[:, 0], q[:, 1], color=col, marker=mk, ls="-", label=f"e = {e}: robust sd per 0.1 dex")
        ax.plot(q[:, 0], q[:, 2], color=col, marker=mk, ls=":", mfc="white", label=f"e = {e}: 3σ-clipped sd")
        ax.plot(x, sig(res[e]["p"], x), color=col, ls="--", lw=1.2, label=f"e = {e}: fitted σ(P)")
    ax.set_xlabel("log P (days)")
    ax.set_ylabel("scatter about the PL relation (mag)")
    ax.set_title("(d) scatter against period", loc="left")
    ax.legend(fontsize=7)
    sec = ax.secondary_yaxis("right", functions=(lambda m_: 100 * np.log(10) / 5 * m_, lambda p_: p_ / (100 * np.log(10) / 5)))
    sec.set_ylabel("distance error (%)")
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/lmc_mira_period_luminosity_relation_wesenheit_0686_vs_0473_and_scatter_by_period")


if __name__ == "__main__":
    main()
