"""Diagnostic (not for publication): A2/A0(R) of the Hunter+24 bar when only its LENGTH is rescaled (user, 2026-12-11: "Not for publication,
but can you show me the A2 profile if we only rescale the bar length by 1.5?").

Potentials (steady_state_likelihood.bar_aligned_potential("mw"): Phi_axi + S_A [Phi_bary(x / S_L) - Phi_bary,axi(x / S_L)]):
  Hunter+24 as published (S_L = 1, S_A = 1); length only x 1.5 (S_L = 1.5, S_A = 1); the adopted fit's posterior median (S_L 1.173, S_A 1.066).
A2/A0 of the midplane density (plot_bar_strength_profile_recovery.a2_over_a0 grid). Expectation from Poisson's equation (verified in
test_bar_strength_scale_vs_density_and_force.py): A2/A0(R) = (S_A / S_L^2) A2_H24(R / S_L) / A0_H24(R) -- the density contrast drops by
S_L^2 at the stretched radius while the bar's potential keeps its amplitude; also printed: the peak tangential-force ratio Q_T.
Figure: figures/bar_strength_profile_A2_over_A0_hunter24_bar_length_rescaled_1p5_diagnostic.png
Run: python scripts/plot_bar_strength_profile_bar_length_rescaled_hunter24.py
"""
import numpy as np
import matplotlib.pyplot as plt

from common import INK, INK_2, ACCENT, BLUE_RAMP, set_style, savefig
from test_bar_strength_scale_vs_density_and_force import profiles, R

CASES = [("Hunter+24 ($S_L = 1$, $S_A = 1$)", 1.0, 1.0, INK, "--"),
         ("length only $\\times 1.5$ ($S_L = 1.5$, $S_A = 1$)", 1.0, 1.5, ACCENT, "-"),
         ("adopted fit median ($S_L = 1.17$, $S_A = 1.07$)", 1.066, 1.173, BLUE_RAMP[5], "-")]


def main():
    H = profiles(1.0, 1.0)
    set_style()
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10.5, 4.0), gridspec_kw=dict(wspace=0.28))
    for lab, SA, SL, col, ls in CASES:
        P = H if (SA, SL) == (1.0, 1.0) else profiles(SA, SL)
        y = P["a2"] / P["a0"]
        pred = (SA / SL ** 2) * np.interp(R / SL, R, H["a2"]) / H["a0"]
        k = np.argmax(y)
        kq = np.argmax(np.where(R < 7, P["QT"], -1))
        print(f"{lab}: peak A2/A0 {y[k]:.3f} at R {R[k]:.1f} kpc; R where A2/A0 falls below 0.1: "
              f"{R[np.flatnonzero((R > R[k]) & (y < 0.1))[0]]:.1f} kpc; peak Q_T {P['QT'][kq]:.3f} at R {R[kq]:.1f} kpc; "
              f"max |A2/A0 - (S_A/S_L^2) prediction| {np.max(np.abs(y - pred)[R / SL >= R[0]]):.4f}")
        a1.plot(R, y, color=col, ls=ls, lw=2.0, label=lab)
        a2.plot(R, P["QT"], color=col, ls=ls, lw=2.0, label=lab)
    a1.set(xlim=(0, 8), ylim=(0, None), xlabel=r"$R$ [kpc]", ylabel=r"$A_2/A_0$ (midplane density)")
    a2.set(xlim=(0, 8), ylim=(0, None), xlabel=r"$R$ [kpc]", ylabel=r"$Q_T = \max_\phi |F_\phi| / |\langle F_R \rangle|$")
    h, l = a1.get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", bbox_to_anchor=(0.5, -0.12), ncol=3, frameon=False, fontsize=10.5)   # below: inside it hid the curves
    a1.set_title("bar density contrast", fontsize=12)
    a2.set_title("bar torque (force) strength", fontsize=12)
    savefig(fig, "bar_strength_profile_A2_over_A0_hunter24_bar_length_rescaled_1p5_diagnostic")


if __name__ == "__main__":
    main()
