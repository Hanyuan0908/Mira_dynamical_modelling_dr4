"""The stationarity ratio in the Hunter+24 potential against bar_frac (user, 2026-12-07: "show me again, in the Hunter+24 potential,
the ratio of the stacked bar after integration / observed bar strength -- the value in the final log L -- as a function of bar_frac").

Ratio = A_lib / A_data: bar-aligned A2/A0 (four-fold symmetrised, |z| < 3, mean of the 1-4 kpc rings) of the stacked orbits observed
with K = 2 distance draws, over that of the observed tracers -- the "plain" statistic in ln L = -(chi2 - chi2_min) / (2 T1)
- 0.5 [ln(ratio) / tau]^2. Three panels, same axes:
  (1) DR4 Miras (log P <= 2.6), Hunter+24, solar frame fixed: the 832 libraries (results/stationarity_reward_dr4_h24.csv);
  (2) DR4 Miras, Hunter+24, bar + solar frame free: the 1024 libraries (results/gaia_dr4_mira_lmcw0686_hunter24_frame8/stationarity_ratio.csv);
  (3) the Hunter+24 steady-state mock (truth Omega_b 32.5, phi_b 25, S 1, bar_frac 1): 384 libraries (results/stationarity_reward_h24mock.csv).
Colour: Omega_b. Black line: median in bar_frac bins. Open circles: the 20 best design points by the kinematic chi2 on the regular grid
(0.3 kpc rings, one |z| < 2 layer; Decision (user) 2026-12-07). Grey band: the ratio AT THE TRUTH on the three mocks (0.65 Hunter+24
mock near the truth, 0.78 t = 7, 0.85 Au18; stationarity_ratio_decomposition_mocks.py).
Usage: python plot_stationarity_ratio_vs_bar_frac_hunter24.py -> figures/stationarity_ratio_vs_bar_frac_hunter24_dr4_and_mock.png
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import RESULTS_DIR, set_style, savefig, INK, INK_2, ACCENT

B = "fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024"
G = "_r0.3_z2_dz2"
EDGES = np.linspace(0.25, 2.0, 15)


def panels():
    design = pd.read_csv(RESULTS_DIR / "gaia_dr4_mira_lmcw0686_sormani22" / "design.csv")
    st = pd.read_csv(RESULTS_DIR / "stationarity_reward_dr4_h24.csv")
    ev = pd.read_csv(RESULTS_DIR / "gaia_dr4_mira_lmcw0686_hunter24_logp_le_2p6" / "evals.csv")
    ev = ev[ev.kind == "qmc"].merge(st, on="idx")
    p1 = dict(bar_frac=ev.bar_frac.values, Omega=ev.Omega_abs.values, ratio=ev.r_plain.values, chi2=ev[f"chi2_{B}_sfratio{G}_logp_le_2p6"].values,
              title=f"DR4 Miras, Hunter+24, solar frame fixed ({len(ev)} libraries)", truth=None)
    f8 = pd.read_csv(RESULTS_DIR / "gaia_dr4_mira_lmcw0686_hunter24_frame8" / "evals.csv").merge(
        pd.read_csv(RESULTS_DIR / "gaia_dr4_mira_lmcw0686_hunter24_frame8" / "stationarity_ratio.csv"), on="idx")
    p2 = dict(bar_frac=np.exp(f8.lnf.values), Omega=f8.Omega_abs.values, ratio=f8.ratio.values, chi2=f8[f"chi2_{B}_sfratio{G}"].values,
              title=f"DR4 Miras, Hunter+24, bar + solar frame free ({len(f8)} libraries)", truth=None)
    mk = pd.read_csv(RESULTS_DIR / "stationarity_reward_h24mock.csv")
    p3 = dict(bar_frac=mk.bar_frac.values, Omega=mk.Omega_abs.values, ratio=mk.r_plain.values, chi2=mk[f"chi2_{B}_sfratio{G}"].values,
              title=f"Hunter+24 steady-state mock, truth Ω_b 32.5, bar_frac 1 ({len(mk)} libraries)", truth=(1.0, 32.5))
    return [p1, p2, p3]


def main():
    set_style()
    P = panels()
    fig, ax = plt.subplots(1, 3, figsize=(22, 6.8), layout="constrained", sharey=True)
    for a, p in zip(ax, P):
        a.axhspan(0.65, 0.85, color="0.88", zorder=0, label="ratio at the truth on the three mocks (0.65–0.85)")
        a.axhline(1.0, color=INK_2, lw=1, label="ratio = 1 (what the term rewards)")
        sc = a.scatter(p["bar_frac"], p["ratio"], c=p["Omega"], cmap="viridis", vmin=15, vmax=45, s=14, zorder=2)
        k = np.digitize(p["bar_frac"], EDGES) - 1
        mids, med = [], []
        for i in range(len(EDGES) - 1):
            m = k == i
            if m.sum() >= 8:
                mids.append(0.5 * (EDGES[i] + EDGES[i + 1])); med.append(np.median(p["ratio"][m]))
        a.plot(mids, med, color=INK, lw=2.2, zorder=3, label="median in bar_frac bins")
        best = np.argsort(p["chi2"])[:20]
        a.scatter(p["bar_frac"][best], p["ratio"][best], s=70, facecolors="none", edgecolors=INK, lw=1.4, zorder=4,
                  label="20 best kinematic χ² (0.3 kpc rings, one |z| < 2 layer)")
        if p["truth"]:
            a.axvline(p["truth"][0], color=ACCENT, ls="--", lw=1.6, label="truth bar_frac = 1")
        a.set(xlabel="bar_frac", xlim=(0.2, 1.55), ylim=(0.25, 1.25), title=p["title"])
        a.legend(frameon=False, fontsize=8, loc="upper left")
        bf, r = p["bar_frac"][best], p["ratio"][best]
        print(f"{p['title']}: median ratio by bar_frac bin: " + ", ".join(f"{x:.2f}: {y:.2f}" for x, y in zip(mids, med)))
        print(f"   20 best kinematic chi2: bar_frac {np.median(bf):.2f} ({bf.min():.2f}-{bf.max():.2f}), ratio {np.median(r):.2f} ({r.min():.2f}-{r.max():.2f}); "
              f"Omega {np.median(p['Omega'][best]):.1f}")
        hi = p["bar_frac"] > 0.9
        print(f"   bar_frac 0.9-1.2: median ratio {np.median(p['ratio'][hi & (p['bar_frac'] < 1.2)]):.2f}; bar_frac < 0.6: {np.median(p['ratio'][p['bar_frac'] < 0.6]):.2f}; "
              f"ratio reaches 1 at bar_frac ~ {next((x for x, y in zip(mids, med) if y >= 1), np.nan):.2f} (median)")
    ax[0].set_ylabel("stationarity ratio  A_lib,observed / A_tracers,observed  (1–4 kpc)")
    fig.colorbar(sc, ax=ax, label="|Ω_b| [km/s/kpc]", shrink=0.9)
    fig.suptitle("The stationarity ratio in the Hunter+24 potential against bar_frac: stacked orbits (observed with distance errors) over the "
                 "observed bar; the ratio in the final ln L", fontsize=11.5, x=0.01, ha="left")
    savefig(fig, "stationarity_ratio_vs_bar_frac_hunter24_dr4_and_mock")


if __name__ == "__main__":
    main()
