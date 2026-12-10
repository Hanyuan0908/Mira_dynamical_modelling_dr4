"""Summary of the focused m = 2-only spiral search with the adopted bar (spiral_arm_focused_m2_search.py; 256 models; user-approved
test 1, 2026-12-10): where in pattern speed, arm phase and pitch does the inward Sirius/Horn (A < -0.1, qualitative criterion, Decision
(user) 2026-12-10) occur, and do the arms of those solutions sit on Reid et al. (2019)'s Local arm (crossing R0 at 11.8 deg)?
Usage: python spiral_arm_focused_m2_search_analysis.py
Output: figures/spiral_arm_focused_m2_search_sirius_horn_vs_parameters.png, results/spiral_arm_focused_m2_search_summary.json
"""
import json

import numpy as np
import pandas as pd

import spiral_arm_focused_m2_search as F
from common import RESULTS_DIR, set_style, savefig, INK, ACCENT

LOCAL = 9.0 - np.degrees(np.log(8.178 / 8.26) / np.tan(np.radians(11.4)))


def main():
    import matplotlib.pyplot as plt
    set_style()
    d = pd.read_csv(F.OUT / "evals.csv")
    d = d[d.valid.astype(str) == "True"].copy()
    for c in d.columns:
        if c not in ("name", "kind", "spirals", "reason", "valid"):
            d[c] = pd.to_numeric(d[c], errors="coerce")
    d["ph"] = (d.ph2 + 90) % 180 - 90
    q = d[d.A_sirius_horn_40 < -0.1]
    out = dict(n=len(d), n_inward=len(q), n_dr4_level=int((d.A_sirius_horn_40 <= -0.287).sum()), local_arm_phase=LOCAL,
               inward_percentiles={k: np.percentile(q[c], [16, 50, 84]).tolist() for k, c in (("Omega_s", "Om2"), ("phase", "ph"), ("pitch", "p2"),
                                                                                                 ("contrast", "c2"))},
               disc_rms_inward_median=float(q.rms_disc_40.median()), disc_rms_bar_only=7.70)
    json.dump(out, open(RESULTS_DIR / "spiral_arm_focused_m2_search_summary.json", "w"), indent=1)
    fig, ax = plt.subplots(1, 4, figsize=(22, 5.4), layout="constrained", sharey=True)
    for a, (c, lab, bins) in zip(ax, (("Om2", r"m = 2 $\Omega_s$ [km s$^{-1}$ kpc$^{-1}$]", np.arange(8.9, 14.01, 1.0)),
                                       ("ph", "arm nearest the Sun at $R_0$ [deg ahead]", np.arange(-30, 60.01, 10)),
                                       ("p2", "pitch [deg]", np.arange(6, 22.01, 4)), ("c2", "density contrast", np.arange(0.05, 0.41, 0.07)))):
        sc = a.scatter(d[c], d.A_sirius_horn_40, c=d.rms_disc_40, cmap="viridis_r", vmin=5, vmax=20, s=18)
        a.axhline(-0.287, color=INK, ls="--", lw=1.4)
        a.axhline(-0.1, color=ACCENT, ls=":", lw=1.4)
        a.axhline(0, color="0.5", lw=0.8)
        frac = [((d[c] >= lo) & (d[c] < hi) & (d.A_sirius_horn_40 < -0.1)).sum() / max(((d[c] >= lo) & (d[c] < hi)).sum(), 1)
                for lo, hi in zip(bins[:-1], bins[1:])]
        for lo, hi, fr in zip(bins[:-1], bins[1:], frac):
            a.text(0.5 * (lo + hi), 0.62, f"{fr:.0%}", ha="center", fontsize=9.5, color=ACCENT)
        if c == "ph":
            a.axvline(LOCAL, color="0.35", lw=1.6)
            a.text(LOCAL + 1.5, -0.6, "Local arm\n(Reid+19)", fontsize=9.5, color="0.3")
        a.set(xlabel=lab, ylim=(-0.75, 0.7))
    ax[0].set_ylabel(r"$A_{\rm Sirius/Horn}$ (σ$_R$ 40)")
    fig.colorbar(sc, ax=ax, location="right", shrink=0.9, label=r"disc median $v_R$ rms [km s$^{-1}$] (bar only 7.7)")
    fig.suptitle(f"Focused m = 2-only spiral search with the adopted bar: {len(q)} of {len(d)} models make Sirius/Horn inward; "
                 f"their arm phase {out['inward_percentiles']['phase'][1]:.0f}° ({out['inward_percentiles']['phase'][0]:.0f}…{out['inward_percentiles']['phase'][2]:.0f}°), "
                 f"$\\Omega_s$ {out['inward_percentiles']['Omega_s'][1]:.1f} ({out['inward_percentiles']['Omega_s'][0]:.1f}…{out['inward_percentiles']['Omega_s'][2]:.1f})"
                 "\ndashed: DR4 (−0.29); dotted: qualitative cut (−0.1); orange: fraction of models inward per bin", fontsize=13)
    savefig(fig, "spiral_arm_focused_m2_search_sirius_horn_vs_parameters")
    print(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
