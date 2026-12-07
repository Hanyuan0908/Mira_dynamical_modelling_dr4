"""Full corner plots side by side, one posterior per corner, no overlays (user, 2026-12-07: "too many lines in the same panel"), for any
number of parameters. Used by dr4_h24_bar4_vc_search.py."""
import numpy as np
import matplotlib.pyplot as plt
import corner

from common import savefig, BLUE_RAMP, ACCENT


def corner_side_by_side(chains, names, title, figname, truth=None):
    n = chains[0][1].shape[1]
    fig = plt.figure(figsize=(8.5 * len(chains) + 1, 8.5 + 1.2))
    outer = fig.add_gridspec(1, len(chains), wspace=0.14, left=0.04, right=0.99, bottom=0.07, top=0.84)
    allch = np.vstack([c for _, c in chains])
    rng = [tuple(np.percentile(allch[:, i], [0.3, 99.7])) for i in range(n)]
    rng = [(a - 0.05 * (b - a), b + 0.05 * (b - a)) for a, b in rng]
    for jx, (lab, ch) in enumerate(chains):
        inner = outer[jx].subgridspec(n, n, wspace=0.07, hspace=0.07)
        q = np.percentile(ch, [16, 50, 84], axis=0)
        for r in range(n):
            for c in range(r + 1):
                ax = fig.add_subplot(inner[r, c])
                if r == c:
                    ax.hist(ch[:, r], bins=30, range=rng[r], histtype="step", color=BLUE_RAMP[5], lw=1.5, density=True)
                    for v in q[:, r]:
                        ax.axvline(v, color=BLUE_RAMP[5], ls="--", lw=1)
                    if truth is not None:
                        ax.axvline(truth[r], color=ACCENT, lw=2)
                    ax.set_yticks([])
                    ax.set_title(f"{names[r]} = {q[1, r]:.2f}$^{{+{q[2, r] - q[1, r]:.2f}}}_{{-{q[1, r] - q[0, r]:.2f}}}$", fontsize=9)
                else:
                    if np.ptp(ch[:, c]) > 0 and np.ptp(ch[:, r]) > 0:
                        corner.hist2d(ch[:, c], ch[:, r], ax=ax, range=[rng[c], rng[r]], bins=25, smooth=1.0, levels=(0.393, 0.865),
                                      plot_datapoints=False, plot_density=False, fill_contours=True, color=BLUE_RAMP[5])
                    if truth is not None:
                        ax.axvline(truth[c], color=ACCENT, lw=1.5)
                        ax.axhline(truth[r], color=ACCENT, lw=1.5)
                    ax.set_ylim(rng[r])
                ax.set_xlim(rng[c])
                if r == n - 1:
                    ax.set_xlabel(names[c])
                else:
                    ax.set_xticklabels([])
                if c == 0 and r > 0:
                    ax.set_ylabel(names[r])
                elif r != c:
                    ax.set_yticklabels([])
                ax.tick_params(labelsize=7.5)
        pos = outer[jx].get_position(fig)
        fig.text(pos.x0 + 0.5 * pos.width, 0.88, f"{lab}\nshare bar_frac < 0.7: {np.mean(ch[:, 3] < 0.7):.2f}; share Ω_b < 30: {np.mean(ch[:, 0] < 30):.2f}",
                 ha="center", va="bottom", fontsize=11)
    fig.suptitle(title, fontsize=12, x=0.01, ha="left", y=0.995)
    savefig(fig, figname)
    plt.close(fig)
