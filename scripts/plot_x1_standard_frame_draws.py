"""Verification figure for the standard-frame dynamical bar length (bar_dynamical_length_standard_frame_frame8.py; 2026-12-07):
R_apo histograms of the filtered x1 orbits for each of the 12 draws of the standard-frame conditional posterior, 0.1 kpc bins
(the bins of the second-peak rule), with the part removed by the rule shaded and p98 / p99 (adopted) / p99.5 marked.
Usage: DR4_FRAME8_FAMILY=sormani22 python plot_x1_standard_frame_draws.py -> figures/dr4_mira_<family>_x1_apocentres_standard_frame_draws.png
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import dr4_h24_bar_and_frame_search as fr
import bar_x1_regular_and_shape_filter_dr4_frame8 as bx
from x1_main_body import main_body_cut
from common import set_style, savefig, BLUE_RAMP, ACCENT, INK, INK_2


def main():
    set_style()
    d = pd.read_csv(fr.OUT / "dynamical_length_standard_frame_draws.csv").set_index("draw")
    fig, ax = plt.subplots(3, 4, figsize=(20, 12), layout="constrained", sharex=True)
    e = np.round(np.arange(0, 7.0001, 0.1), 3)
    for k, a in zip(d.index, ax.ravel()):
        z = np.load(fr.RUNS / f"x1_standard_frame_draw_{k:02d}.npz")
        _, _, x1, g = bx.classify(z["table"], list(z["cols"]))
        Ra = g("R_apo")[x1]
        cut, nrem = main_body_cut(Ra)
        keep = Ra[Ra < cut]
        a.hist(keep, bins=e, color=BLUE_RAMP[4], label=f"x1 kept ({len(keep)})")
        if nrem:
            a.hist(Ra[Ra >= cut], bins=e, color=INK_2, alpha=0.5, label=f"removed by the second-peak rule ({nrem})")
        for q, ls, c in ((98, ":", INK), (99, "-", ACCENT), (99.5, "--", INK)):
            v = np.percentile(keep, q)
            a.axvline(v, color=c, ls=ls, lw=1.5, label=f"p{q:g} = {v:.2f} kpc")
        a.set_yscale("log")
        a.set_ylim(0.5, None)
        a.set_title(f"draw {k}: Ω_b {d.loc[k, 'Omega_abs']:.1f}, φ_b {d.loc[k, 'phi_b_deg']:.1f}, S {np.exp(d.loc[k, 'lnS']):.2f}, "
                    f"bar_frac {np.exp(d.loc[k, 'lnf']):.2f}", fontsize=9)
        a.legend(frameon=False, fontsize=7)
        if k >= 8:
            a.set_xlabel("R_apo of the x1 orbits (10 Gyr) [kpc]")
        if k % 4 == 0:
            a.set_ylabel("orbits per 0.1 kpc")
    fig.suptitle(f"{fr.FAM['label']}, standard solar frame (R0 8.178, (U, V, W) = (11.1, 247.4, 7.25)): filtered x1 apocentres of the 12 draws of the "
                 "conditional posterior (tol 0.1, Valluri drift ≤ −1.2, Petersen windows; log y)", fontsize=10.5, x=0.01, ha="left")
    savefig(fig, f"dr4_mira_{fr.FAMILY}_x1_apocentres_standard_frame_draws")


if __name__ == "__main__":
    main()
