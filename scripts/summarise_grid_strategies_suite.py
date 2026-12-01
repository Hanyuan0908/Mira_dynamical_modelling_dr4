"""Which Fourier grid is the best strategy? Suite-level comparison of every grid on the 25 G < 16 libraries. (2026-12-01)

For each grid and each galaxy whose results/test2_<g>_sf_12p5pct_g16_axifix/grid_strategies.csv has it
(compare_grid_strategies.py: posterior at the grid's own T1), and separately for the 12 N-body snapshots and the 13
Auriga galaxies:
  Omega_b   mean and rms bias, median 16-84% width, and in how many the truth lies inside 16-84%;
  phi_b, S, bar_frac   in how many the truth (27 deg, 1, 1) lies inside 16-84% (from grid_strategies_chains.npz);
  T1, N_data   medians.
Auriga caveat (PROGRESS 2026-11-30): its trial potentials lack Arepo's softening, which biases bar_frac (and through
the Omega_b-bar_frac correlation probably Omega_b); the N-body numbers are the clean comparison.

Usage: python summarise_grid_strategies_suite.py
Output: results/test2_g16_grid_strategies_suite.csv (per galaxy and grid), results/test2_g16_grid_strategies_summary.csv,
        figures/key_results_12p5pct/test2_g16_grid_strategies_bias_vs_width_nbody_and_auriga.png
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import RESULTS_DIR, set_style, savefig, INK, INK_2
from summarise_test2_g16_rerun import GALAXIES
from plot_posteriors_by_grid import GRIDS as GRID_INFO

NAMES = {lab: title.split(". ", 1)[1] for lab, _, title, _ in GRID_INFO}
ORDER = ["default", "_r0.3_z2", "_r0.3_z2_dz2", "_r0.5_z2", "_r0.5_z2_dz2", "_geo20_z2", "_geo20_z2_dz2"]
BLUE, ORANGE = "#3987e5", "#d95926"


def collect():
    rows = []
    for g in GALAXIES:
        run = RESULTS_DIR / f"test2_{g}_sf_12p5pct_g16_axifix"
        if not (run / "grid_strategies.csv").exists():
            continue
        s = pd.read_csv(run / "grid_strategies.csv").set_index("tag")
        ch = np.load(run / "grid_strategies_chains.npz")
        for tag in s.index:
            if tag not in ORDER or "Om_bias_pct" not in s.columns:
                continue
            r = s.loc[tag]
            truth = r.Om_p50 / (1 + r.Om_bias_pct / 100)
            q = np.percentile(ch[tag], [16, 84], axis=0)
            tv = np.array([truth, 27.0, 1.0, 1.0])
            ins = (q[0] <= tv) & (tv <= q[1])
            rows.append(dict(galaxy=g, suite="Auriga" if g.startswith("au") else "N-body", grid=tag, T1=r.T1,
                             N_data=r.N_data, bias_pct=r.Om_bias_pct, width_pct=r.Om_width_pct, Om_inside=bool(ins[0]),
                             phi_inside=bool(ins[1]), S_inside=bool(ins[2]), f_inside=bool(ins[3]),
                             f_p50=r.f_p50, S_p50=r.S_p50, phi_p50=r.phi_p50))
    return pd.DataFrame(rows)


def summary(t):
    out = []
    for tag in ORDER:
        for suite in ("N-body", "Auriga"):
            x = t[(t.grid == tag) & (t.suite == suite)]
            if len(x) == 0:
                continue
            out.append(dict(grid=tag, name=NAMES.get(tag, tag), suite=suite, n=len(x), mean_bias_pct=x.bias_pct.mean(),
                            rms_bias_pct=np.sqrt(np.mean(x.bias_pct ** 2)), median_width_pct=x.width_pct.median(),
                            Om_inside=int(x.Om_inside.sum()), phi_inside=int(x.phi_inside.sum()),
                            S_inside=int(x.S_inside.sum()), f_inside=int(x.f_inside.sum()),
                            median_T1=x.T1.median(), median_N_data=x.N_data.median()))
    return pd.DataFrame(out)


SHORT = {"default": "0.3 kpc rings × 3 layers (default; in practice 2)", "_r0.3_z2": "0.3 kpc rings × 2 layers",
         "_r0.3_z2_dz2": "0.3 kpc rings × 1 layer", "_r0.5_z2": "0.5 kpc rings × 2 layers",
         "_r0.5_z2_dz2": "0.5 kpc rings × 1 layer", "_geo20_z2": "geometric 20 rings × 2 layers",
         "_geo20_z2_dz2": "geometric 20 rings × 1 layer"}
MARKERS = {"default": "o", "_r0.3_z2": "s", "_r0.3_z2_dz2": "D", "_r0.5_z2": "^", "_r0.5_z2_dz2": "v",
           "_geo20_z2": "P", "_geo20_z2_dz2": "X"}
FULL = {"N-body": 12, "Auriga": 13}


def plot(s):
    """Only grids already scored for the whole suite are drawn (a grid run grid by grid is partial for a while)."""
    set_style()
    fig, AX = plt.subplots(1, 2, figsize=(13, 5.6))
    for ax, suite, c in ((AX[0], "N-body", BLUE), (AX[1], "Auriga", ORANGE)):
        x = s[(s.suite == suite) & (s.n == FULL[suite])]
        for _, r in x.iterrows():
            ax.scatter(r.median_width_pct, r.rms_bias_pct, s=90, marker=MARKERS.get(r.grid, "o"), color=c,
                       edgecolor="white", linewidth=1.0, zorder=3,
                       label=f"{SHORT.get(r.grid, r.grid)}: Ω_b inside {r.Om_inside}/{r.n}, "
                             f"φ_b {r.phi_inside}, S {r.S_inside}, bar_frac {r.f_inside}")
        ax.set(xlabel=r"median $|\Omega_b|$ width, 16–84% [%]", ylabel=r"rms $|\Omega_b|$ bias [%]",
               title=f"{suite}: {FULL[suite]} galaxies, {len(x)} grids complete so far")
        ax.legend(frameon=False, fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=1)
        ax.grid(color="#e6e5e0", lw=0.8)
        ax.set_axisbelow(True)
        ax.tick_params(top=False, right=False)
        ax.margins(0.15)
    fig.suptitle("Fourier grid strategies on the G < 16 libraries, each at its own T1: lower and further left is better "
                 "(Auriga: trial potentials lack Arepo's softening)", fontsize=11, color=INK)
    fig.tight_layout()
    savefig(fig, "key_results_12p5pct/test2_g16_grid_strategies_bias_vs_width_nbody_and_auriga")


def main():
    t = collect()
    t.to_csv(RESULTS_DIR / "test2_g16_grid_strategies_suite.csv", index=False)
    s = summary(t)
    s.to_csv(RESULTS_DIR / "test2_g16_grid_strategies_summary.csv", index=False)
    pd.set_option("display.width", 220)
    print(s.round(2).to_string(index=False))
    plot(s)


if __name__ == "__main__":
    main()
