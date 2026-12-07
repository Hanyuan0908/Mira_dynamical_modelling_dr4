"""Full corner plots of the stationarity-term mock test on the regular grid only (user, 2026-12-07: "show me the posterior of the
regular grid version; you have plotted too many lines in the same panel, I can't read it").

Grid: 0.3 kpc rings, ONE |z| < 2 layer (_r0.3_z2_dz2; Decision (user) 2026-12-07), T1 of that grid. One figure per mock, three
full corner plots side by side, one posterior each, no overlays: chi2 only | + stationarity term tau 0.1 | tau 0.2 (the plain,
selection-free statistic, as applied to DR4). Truth in orange. Same emulator and sampler as stationarity_reward_test.py
(compare_grid_strategies.posterior). Chains saved.
Usage: python plot_stationarity_mock_corners_regular_grid.py
Output: figures/stationarity_term_mock_corner_regular_grid_<case>.png, results/stationarity_reward_<case>_chain_r0.3_z2_dz2_<variant>.npy
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import corner

import test1_gp_emulator as ge
from compare_grid_strategies import posterior as post
from stationarity_reward_test import CASES, B
from common import RESULTS_DIR, set_style, savefig, BLUE_RAMP, ACCENT, INK

G = "_r0.3_z2_dz2"
NAMES = [r"$|\Omega_b|$", r"$\phi_b$", r"$S$", "bar_frac"]
KEYS = ["Omega_abs", "phi_b_deg", "S", "bar_frac"]
VARIANTS = [("chi2_only", "kinematic χ² only", None), ("tau0.1", "+ stationarity term, τ 0.1", 0.1), ("tau0.2", "+ stationarity term, τ 0.2", 0.2)]


def main():
    set_style()
    for case in ("h24mock", "t7_g16", "au18_g16"):
        c = CASES[case]
        tr = pd.read_csv(RESULTS_DIR / f"stationarity_reward_{case}.csv")
        ge.use_run(c["run"])
        u = ge.to_unit(tr)
        jit = pd.read_csv(RESULTS_DIR / f"chi2_jitter_per_grid_{c['jitter']}.csv")
        j = jit[jit.grid == G]
        T1 = float(np.std(j.chi2.values[1:] - j.chi2.values[0], ddof=1))
        col = f"chi2_{B}_sfratio{G}"
        y0 = -(tr[col].values - tr[col].min()) / (2 * T1)
        truth = [c["truth"][k] for k in KEYS]
        box = ge.from_unit(np.array([[0, 0, 0, 0], [1, 1, 1, 1]]))
        rng = [(box[0, i], box[1, i]) for i in range(4)]
        chains = []
        for tag, lab, tau in VARIANTS:
            y = y0 if tau is None else y0 - 0.5 * (np.log(tr.r_plain.values) / tau) ** 2
            ch = post(u, y)
            np.save(RESULTS_DIR / f"stationarity_reward_{case}_chain{G}_{tag}.npy", ch)
            chains.append((lab, ch))
            q = np.percentile(ch, [16, 50, 84], axis=0)
            print(f"{case} {lab:28s}: " + " | ".join(f"{k} {q[1, i]:.2f} ({q[0, i]:.2f}-{q[2, i]:.2f}) {'in' if q[0, i] <= truth[i] <= q[2, i] else 'OUT'}"
                                                       for i, k in enumerate(KEYS)) + f" | weak {np.mean(ch[:, 3] < 0.7):.2f}", flush=True)
        fig = plt.figure(figsize=(27, 10))
        outer = fig.add_gridspec(1, 3, wspace=0.16, left=0.04, right=0.99, bottom=0.07, top=0.83)
        for jx, (lab, ch) in enumerate(chains):
            inner = outer[jx].subgridspec(4, 4, wspace=0.07, hspace=0.07)
            q = np.percentile(ch, [16, 50, 84], axis=0)
            for r in range(4):
                for cc in range(r + 1):
                    ax = fig.add_subplot(inner[r, cc])
                    if r == cc:
                        ax.hist(ch[:, r], bins=30, range=rng[r], histtype="step", color=BLUE_RAMP[5], lw=1.5, density=True)
                        for v in q[:, r]:
                            ax.axvline(v, color=BLUE_RAMP[5], ls="--", lw=1)
                        ax.axvline(truth[r], color=ACCENT, lw=2)
                        ax.set_yticks([])
                        ax.set_title(f"{NAMES[r]} = {q[1, r]:.2f}$^{{+{q[2, r] - q[1, r]:.2f}}}_{{-{q[1, r] - q[0, r]:.2f}}}$", fontsize=9.5)
                    else:
                        corner.hist2d(ch[:, cc], ch[:, r], ax=ax, range=[rng[cc], rng[r]], bins=25, smooth=1.0, levels=(0.393, 0.865),
                                      plot_datapoints=False, plot_density=False, fill_contours=True, color=BLUE_RAMP[5])
                        ax.axvline(truth[cc], color=ACCENT, lw=1.5)
                        ax.axhline(truth[r], color=ACCENT, lw=1.5)
                        ax.plot(truth[cc], truth[r], "s", color=ACCENT, ms=5)
                        ax.set_ylim(rng[r])
                    ax.set_xlim(rng[cc])
                    if r == 3:
                        ax.set_xlabel(NAMES[cc])
                    else:
                        ax.set_xticklabels([])
                    if cc == 0 and r > 0:
                        ax.set_ylabel(NAMES[r])
                    elif r != cc:
                        ax.set_yticklabels([])
                    ax.tick_params(labelsize=8)
            pos = outer[jx].get_position(fig)
            ins = "; ".join(f"{k} {'in' if q[0, i] <= truth[i] <= q[2, i] else 'OUT'}" for i, k in zip((0, 3), ("Ω_b", "bar_frac")))
            fig.text(pos.x0 + 0.5 * pos.width, 0.875, f"{lab}\ntruth in 68%: {ins}; share bar_frac < 0.7: {np.mean(ch[:, 3] < 0.7):.2f}",
                     ha="center", va="bottom", fontsize=12)
        fig.suptitle(f"{c['label']} — regular grid (0.3 kpc rings, one |z| < 2 layer), T1 = {T1:.1f}; truth (orange): Ω_b {truth[0]:.2f}, "
                     f"φ_b {truth[1]:g}, S {truth[2]:g}, bar_frac {truth[3]:g}", fontsize=12.5, x=0.01, ha="left", y=0.995)
        savefig(fig, f"stationarity_term_mock_corner_regular_grid_{case}")
        plt.close(fig)


if __name__ == "__main__":
    main()
