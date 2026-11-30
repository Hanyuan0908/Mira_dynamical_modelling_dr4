"""Summary of the G < 16 Test 2 re-run (fixed trial families, 36k mocks), across every galaxy finished so far.

For each run test2_<g>_sf_12p5pct_g16_axifix with grid_strategies.csv (compare_grid_strategies.py):
  - Omega_b at T1 on the default grid and on geo20 one layer (median, 16-84%), bias against the truth, width;
  - the same run's sqrt(2N) posterior (pipeline emulator), and the old run test2_<g>_sf_12p5pct (50k mock,
    defective family) at sqrt(2N), the only temperature it has;
  - whether the truth (Omega_b, 27 deg, 1, 1) lies inside 16-84% for each of the four parameters, and the
    phi_b-bar_frac correlation, from the T1 chains (grid_strategies_chains.npz).
Truth: the finite-difference Omega_b for the N-body snapshots (Omega_bias_pct gives it back), omega_truth for Auriga.

Usage: python summarise_test2_g16_rerun.py
Output: results/test2_g16_axifix_summary.csv,
        figures/key_results_12p5pct/test2_g16_rerun_pattern_speed_recovery_by_galaxy.png
"""
import json

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import RESULTS_DIR, set_style, savefig, INK, INK_2, INK_MUTED, ACCENT, BLUE_RAMP

B = "fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024"
GALAXIES = ["t2", "t2.375", "t2.625", "t3", "t3.375", "t3.625", "t4", "t4.5", "t5", "t5.5", "t6.25", "t7"] + \
           [f"au{h}" for h in (5, 9, 10, 12, 14, 17, 18, 20, 22, 24, 26, 27, 28)]
GRIDS = {"default": "default", "_geo20_z2_dz2": "geo20"}
PARS = ["Om", "phi", "S", "f"]


def collect():
    rows = []
    for g in GALAXIES:
        run = RESULTS_DIR / f"test2_{g}_sf_12p5pct_g16_axifix"
        if not (run / "grid_strategies.csv").exists():
            continue
        summ = pd.read_csv(run / "grid_strategies.csv").set_index("tag")
        chains = np.load(run / "grid_strategies_chains.npz")
        oj = RESULTS_DIR / f"test2_{g}_sf_12p5pct" / f"emulator_results_logLs_{B}_sfratio.json"
        old = json.load(open(oj))["posterior"]["Omega_abs"] if oj.exists() else None
        for tag, grid in GRIDS.items():
            s, x = summ.loc[tag], chains[tag]
            truth = s.Om_p50 / (1 + s.Om_bias_pct / 100)
            q = np.percentile(x, [16, 50, 84], axis=0)
            tv = np.array([truth, 27, 1, 1])
            r = dict(galaxy=g, suite="Auriga" if g.startswith("au") else "N-body", grid=grid, truth=truth,
                     T1=s.T1, sqrt_2N=s.sqrt_2N, Om_p16=q[0, 0], Om_p50=q[1, 0], Om_p84=q[2, 0],
                     width_pct=100 * (q[2, 0] - q[0, 0]) / q[1, 0], bias_pct=100 * (q[1, 0] / truth - 1),
                     corr_phi_f=np.corrcoef(x[:, 1], x[:, 3])[0, 1], phi_p50=q[1, 1], S_p50=q[1, 2], f_p50=q[1, 3])
            r.update({f"{p}_inside": bool(q[0, i] <= tv[i] <= q[2, i]) for i, p in enumerate(PARS)})
            o = s.pipe_Om.replace("(", "").replace(")", "").replace("-", " ").split()
            r.update(sqrt2N_p50=float(o[0]), sqrt2N_p16=float(o[1]), sqrt2N_p84=float(o[2]))
            r.update(sqrt2N_bias_pct=100 * (r["sqrt2N_p50"] / truth - 1), sqrt2N_width_pct=s.pipe_width_pct)
            if old and tag == "default":
                r.update(old_p50=old["p50"], old_p16=old["p16"], old_p84=old["p84"],
                         old_bias_pct=100 * (old["p50"] / truth - 1),
                         old_width_pct=100 * (old["p84"] - old["p16"]) / old["p50"])
            rows.append(r)
    return pd.DataFrame(rows)


def report(t):
    rms = lambda v: np.sqrt(np.mean(np.asarray(v) ** 2))
    for grid in GRIDS.values():
        d = t[t.grid == grid]
        for name, x in [("N-body", d[d.suite == "N-body"]), ("Auriga", d[d.suite == "Auriga"]), ("all", d)]:
            if len(x) == 0:
                continue
            ins = " ".join(f"{p} {int(x[f'{p}_inside'].sum())}" for p in PARS)
            print(f"{grid:8s} {name:7s} n={len(x):2d}  T1: mean bias {x.bias_pct.mean():+.2f}%  rms {rms(x.bias_pct):.2f}%  "
                  f"median width {x.width_pct.median():.1f}%  inside 16-84 [{ins}]  median T1/sqrt(2N) "
                  f"{(x.T1 / x.sqrt_2N).median():.2f}  median |corr(phi,f)| {x.corr_phi_f.abs().median():.2f}")
    d = t[(t.grid == "default") & t.old_p50.notna()]
    print(f"same temperature sqrt(2N), default grid, n={len(d)}: new rms bias {rms(d.sqrt2N_bias_pct):.2f}% "
          f"median width {d.sqrt2N_width_pct.median():.1f}% | old (50k, defective) rms bias {rms(d.old_bias_pct):.2f}% "
          f"median width {d.old_width_pct.median():.1f}% | median width ratio new/old "
          f"{(d.sqrt2N_width_pct / d.old_width_pct).median():.2f}")


def plot(t):
    gals = [g for g in GALAXIES if g in set(t.galaxy)]
    x0 = np.arange(len(gals))
    fig, ax = plt.subplots(figsize=(12, 5))
    series = [("default", "p", "new: default grid at T1", BLUE_RAMP[5], "o", True, -0.22),
              ("geo20", "p", "new: geo20 one layer at T1", ACCENT, "s", True, 0.0),
              ("default", "old", "old: 50k mock, defective family, √(2N)", INK_MUTED, "D", False, 0.22)]
    for grid, kind, lab, c, m, filled, dx in series:
        d = t[t.grid == grid].set_index("galaxy").reindex(gals)
        if kind == "p":
            mid, lo, hi = d.Om_p50, d.Om_p16, d.Om_p84
        else:
            mid, lo, hi = d.old_p50, d.old_p16, d.old_p84
        y = 100 * (mid / d.truth - 1)
        yerr = [100 * (mid - lo) / d.truth, 100 * (hi - mid) / d.truth]
        ax.errorbar(x0 + dx, y, yerr=yerr, fmt=m, ms=7, color=c, mfc=c if filled else "white", mec=c, lw=1.5,
                    capsize=0, label=lab)
    ax.axhline(0, color=INK, lw=1, ls="--")
    nb = sum(not g.startswith("au") for g in gals)
    if 0 < nb < len(gals):
        ax.axvline(nb - 0.5, color=INK_MUTED, lw=0.8)
        ax.text(nb - 0.6, 0.97, "N-body snapshots", transform=ax.get_xaxis_transform(), ha="right", va="top",
                color=INK_2, fontsize=9)
        ax.text(nb - 0.4, 0.97, "Auriga", transform=ax.get_xaxis_transform(), ha="left", va="top", color=INK_2,
                fontsize=9)
    ax.set_xticks(x0, [g.replace("t", "t = ") if not g.startswith("au") else g for g in gals], rotation=45,
                  ha="right", fontsize=9)
    ax.set_ylabel(r"$|\Omega_b|$ recovered $-$ truth [% of truth]" + "\nmedian and 16–84%")
    ax.legend(frameon=False, fontsize=9, loc="lower left", ncol=3)
    ax.set_title(f"G < 16 re-run (36k stars, 12.5% distance error, fixed trial families): {len(gals)} of 25 galaxies",
                 fontsize=11, color=INK, loc="left")
    fig.tight_layout()
    savefig(fig, "key_results_12p5pct/test2_g16_rerun_pattern_speed_recovery_by_galaxy")


def main():
    set_style()
    t = collect()
    t.to_csv(RESULTS_DIR / "test2_g16_axifix_summary.csv", index=False)
    report(t)
    plot(t)


if __name__ == "__main__":
    main()
