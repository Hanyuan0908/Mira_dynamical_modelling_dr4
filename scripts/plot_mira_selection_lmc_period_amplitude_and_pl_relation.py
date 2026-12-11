"""Paper figure: how the Mira variables are selected (user, 2026-12-11: "a plot of the period-amplitude plane of all LPV in the LMC field
and highlight the region we selected for Mira variables. On the right, make two panels, with a big one shows the period-luminosity
relation of Mira variables in LMC, and the fitted line, the lower panel shows the residual and label the dispersion clearly").

Left: every Gaia DR4 LPV with a light-curve model within 8 deg of the LMC (check_dr4_lpv_2mass_crossmatch_lmc.load_lmc_2mass: dominant
  fundamental period and its G semi-amplitude Delta G). Highlighted: the Mira selection of the paper (Sect. 2.1), 80 < P < 1000 d and
  Delta G > 0.35 mag; dashed, the PLR calibration cut Delta G > 0.43 mag (Sanders 2023's peak-to-peak 0.865 mag).
Right: the LMC O-rich Mira PLR used for our distances (Decision (user), 2026-12-03): W_JKs = Ks - 0.686 (J - Ks), Sanders (2023) broken-line
  model fitted to the calibration stars (calibrate_mira_pl_relation_lmc_dr4.load(0.43): 80 < P < 1000 d, Delta G >= 0.43, 2MASS J and Ks
  quality A-C, Gaia-2MASS O-rich), distance modulus 18.477. The adopted coefficients (make_final_mira_6d_catalogue.REL["lmc686"]) are drawn;
  the script refits them on the same stars as a check. Bottom: residuals with the fitted scatter sigma(P) (+-1 sigma band) and the measured
  robust sd (1.4826 MAD).
Figure: figures/paper/lmc_mira_selection_period_amplitude_plane_and_wesenheit_0686_period_luminosity_relation.{png,pdf}
Run: python scripts/plot_mira_selection_lmc_period_amplitude_and_pl_relation.py
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Rectangle

from common import ACCENT, INK, INK_2, CMAP_SEQ_W, set_style, savefig
from check_dr4_lpv_2mass_crossmatch_lmc import load_lmc_2mass
from calibrate_mira_pl_relation_lmc_dr4 import load as load_pl_sample, fit, KEYS, DM_LMC
from make_final_mira_6d_catalogue import REL

P_LO, P_HI, AMP_MIRA, AMP_PLR = 80.0, 1000.0, 0.35, 0.43
ADOPTED = REL["lmc686"]
FIG = "paper/lmc_mira_selection_period_amplitude_plane_and_wesenheit_0686_period_luminosity_relation"


def mean_mag(p, lp):
    return np.where(lp <= 2.6, p["a"] + p["b"] * (lp - 2.3), p["a"] + 0.3 * p["b"] + p["c"] * (lp - 2.6))


def scatter(p, lp):
    s0 = np.exp(p["lns"])
    return np.where(lp <= 2.6, s0 + p["msm"] * (lp - 2.3), s0 + 0.3 * p["msm"] + p["msp"] * (lp - 2.6))


def robust_sd(x):
    x = np.asarray(x, float)
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def main():
    lpv, _ = load_lmc_2mass()
    a = lpv[lpv["has_model"] & np.isfinite(lpv["period"]) & np.isfinite(lpv["amp_g_dom"]) & (lpv["amp_g_dom"] > 0)]
    lpa, amp = np.log10(a["period"].to_numpy()), a["amp_g_dom"].to_numpy()
    box = (a["period"] > P_LO) & (a["period"] < P_HI)
    print(f"LMC field (r < 8 deg): {len(lpv):,} DR4 LPVs, {len(a):,} with a period and Delta G > 0; "
          f"in 80-1000 d: {box.sum():,}; of these Delta G > {AMP_MIRA}: {(box & (a['amp_g_dom'] > AMP_MIRA)).sum():,}, "
          f"> {AMP_PLR}: {(box & (a['amp_g_dom'] > AMP_PLR)).sum():,}")

    b2 = a[box & (a["amp_g_dom"] >= AMP_PLR)]
    tm = b2["ph_qual"].fillna("XXX")
    q2 = tm.str[0].isin(list("ABC")) & tm.str[2].isin(list("ABC"))
    print(f"  of the {len(b2):,} with Delta G >= {AMP_PLR} in 80-1000 d: DR4 chemical_type C {np.sum(b2['chemical_type'] == 'C'):,}, "
          f"O {np.sum(b2['chemical_type'] == 'O'):,}, unclassified {np.sum(~b2['chemical_type'].isin(['C', 'O'])):,}; "
          f"2MASS J and Ks quality A-C {q2.sum():,}")
    s = load_pl_sample(AMP_PLR)
    lp = s["logp"].to_numpy()
    e = ADOPTED["e"]
    W = (s["ks_m"] - e * (s["j_m"] - s["ks_m"])).to_numpy()
    eW = np.sqrt(((1 + e) * s["ks_msigcom"].fillna(0.03)) ** 2 + (e * s["j_msigcom"].fillna(0.03)) ** 2).to_numpy()
    M = W - DM_LMC
    p = {k: ADOPTED[k] for k in ["a", "b", "c", "lns", "msm", "msp"]}
    t, _ = fit(lp, M, eW)
    q = dict(zip(KEYS, t))
    print(f"PLR calibration stars: {len(s):,}. Adopted: a {p['a']:+.3f}, b {p['b']:+.3f}, c {p['c']:+.3f}, sigma_2.3 {np.exp(p['lns']):.3f}, "
          f"m- {p['msm']:.3f}, m+ {p['msp']:.3f}; refit on these stars: a {q['a']:+.3f}, b {q['b']:+.3f}, c {q['c']:+.3f}, "
          f"sigma_2.3 {np.exp(q['lns']):.3f}, m- {q['msm']:.3f}, m+ {q['msp']:.3f}, outlier fraction {1 / (1 + np.exp(-q['lf'])):.3f}")
    r = M - mean_mag(p, lp)
    lo, hi = lp < 2.6, lp >= 2.6
    rsd_all, rsd_lo, rsd_hi = robust_sd(r), robust_sd(r[lo]), robust_sd(r[hi])
    print(f"residuals: median {np.median(r):+.3f}; robust sd all {rsd_all:.3f} (N {len(r)}), log P < 2.6 {rsd_lo:.3f} (N {lo.sum()}), "
          f">= 2.6 {rsd_hi:.3f} (N {hi.sum()}); fitted sigma(P) at log P 2.0 / 2.3 / 2.6 / 2.9: "
          + " / ".join(f"{float(scatter(p, x)):.3f}" for x in [2.0, 2.3, 2.6, 2.9]) + f"; median 2MASS error in W {np.median(eW):.3f}")
    for lo_, hi_ in [(1.9, 2.1), (2.1, 2.3), (2.3, 2.5), (2.5, 2.6), (2.6, 2.8), (2.8, 3.0)]:
        m = (lp >= lo_) & (lp < hi_)
        print(f"  log P {lo_}-{hi_}: N {m.sum():4d}, robust sd {robust_sd(r[m]):.3f}, fitted sigma at the centre {float(scatter(p, 0.5 * (lo_ + hi_))):.3f}")

    set_style()
    fig = plt.figure(figsize=(10.0, 4.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1.0], height_ratios=[2.3, 1.0], wspace=0.30, hspace=0.06,
                          left=0.07, right=0.985, top=0.97, bottom=0.12)
    ax = fig.add_subplot(gs[:, 0])
    ex, ey = np.linspace(1.4, 3.4, 121), np.logspace(np.log10(0.002), np.log10(6), 121)
    h = np.histogram2d(lpa, amp, bins=[ex, ey])[0]
    im = ax.pcolormesh(ex, ey, np.where(h > 0, h, np.nan).T, cmap=CMAP_SEQ_W, norm=LogNorm(vmin=1, vmax=h.max()), rasterized=True)
    ax.set_yscale("log")
    x0, x1 = np.log10(P_LO), np.log10(P_HI)
    ax.add_patch(Rectangle((x0, AMP_MIRA), x1 - x0, ey[-1] - AMP_MIRA, fc=ACCENT, ec="none", alpha=0.12, zorder=3))
    ax.add_patch(Rectangle((x0, AMP_MIRA), x1 - x0, ey[-1] - AMP_MIRA, fc="none", ec=ACCENT, lw=1.8, zorder=4))
    ax.plot([x0, x1], [AMP_PLR, AMP_PLR], color=ACCENT, lw=1.3, ls=(0, (4, 2)), zorder=4)
    ax.text(x0 + 0.04, 3.9, "Mira variables", color=ACCENT, fontsize=12, fontweight="bold", ha="left", va="top", zorder=5)
    ax.text(x0 + 0.04, 2.25, rf"$80 < P < 1000$ d, $\Delta G > {AMP_MIRA}$" + "\n" + rf"dashed: PLR sample, $\Delta G > {AMP_PLR}$",
            color=INK, fontsize=9.5, ha="left", va="top", zorder=5, linespacing=1.3)
    ax.set_xlim(1.4, 3.4)
    ax.set_ylim(ey[0], ey[-1])
    ax.set_xlabel(r"$\log_{10}(P\,/\,\mathrm{day})$")
    ax.set_ylabel(r"$G$ semi-amplitude $\Delta G$ [mag]")
    ax.set_yticks([0.01, 0.1, 1], ["0.01", "0.1", "1"])
    cb = fig.colorbar(im, ax=ax, pad=0.015, fraction=0.045, aspect=32)     # outside the panel: inside, it covered LPVs or the Mira box
    cb.set_label("LPVs per pixel")
    ax.text(0.04, 0.97, "(a)", transform=ax.transAxes, ha="left", va="top", fontsize=13, fontweight="bold", color=INK)

    a1 = fig.add_subplot(gs[0, 1])
    a2 = fig.add_subplot(gs[1, 1], sharex=a1)
    xs = np.linspace(1.9, 3.0, 300)
    a1.scatter(lp, M, s=4, color=INK_2, alpha=0.6, lw=0, rasterized=True, zorder=2)
    a1.fill_between(xs, mean_mag(p, xs) - scatter(p, xs), mean_mag(p, xs) + scatter(p, xs), color=ACCENT, alpha=0.18, lw=0, zorder=1)
    a1.plot(xs, mean_mag(p, xs), color=ACCENT, lw=2.0, zorder=3)
    a1.axvline(2.6, color=INK_2, lw=0.6, ls=":")
    a1.set_ylim(-4.8, -12.1)
    a1.set_ylabel(r"$M_W = W - \mu_\mathrm{LMC}$ [mag]")
    a1.tick_params(labelbottom=False)
    a1.text(0.04, 0.95, "(b)", transform=a1.transAxes, ha="left", va="top", fontsize=13, fontweight="bold", color=INK)
    a1.text(0.97, 0.05, rf"LMC O-rich Miras, $N = {len(s)}$" + "\n" + r"$W = K_s - 0.686\,(J - K_s)$" + "\n" + rf"$\mu_\mathrm{{LMC}} = {DM_LMC}$",
            transform=a1.transAxes, ha="right", va="bottom", fontsize=10.5, color=INK)

    a2.scatter(lp, r, s=4, color=INK_2, alpha=0.6, lw=0, rasterized=True, zorder=2)
    a2.fill_between(xs, -scatter(p, xs), scatter(p, xs), color=ACCENT, alpha=0.18, lw=0, zorder=1)
    a2.plot(xs, scatter(p, xs), color=ACCENT, lw=1.0, zorder=3)
    a2.plot(xs, -scatter(p, xs), color=ACCENT, lw=1.0, zorder=3)
    a2.axhline(0, color=ACCENT, lw=1.4, zorder=3)
    a2.axvline(2.6, color=INK_2, lw=0.6, ls=":")
    a2.set_ylim(1.6, -1.6)
    a2.set_xlim(1.88, 3.02)
    a2.set_xlabel(r"$\log_{10}(P\,/\,\mathrm{day})$")
    a2.set_ylabel("residual [mag]")
    a2.text(0.04, 0.93, "(c)", transform=a2.transAxes, ha="left", va="top", fontsize=13, fontweight="bold", color=INK)
    a2.text(0.14, 0.93, rf"robust scatter: ${rsd_lo:.2f}$ mag ($\log P < 2.6$), ${rsd_hi:.2f}$ mag ($\log P \geq 2.6$)" + "\n"
            + rf"shaded: fitted $\sigma(P)$, ${float(scatter(p, 2.3)):.2f}$ mag at $\log P = 2.3$",
            transform=a2.transAxes, ha="left", va="top", fontsize=10, color=INK)
    out = savefig(fig, FIG)
    fig.savefig(out.with_suffix(".pdf"))
    print(f"saved {out.with_suffix('.pdf').name}")


if __name__ == "__main__":
    main()
