"""Paper figure: full corner plot of the ADOPTED final model (Decision (user), 2026-12-09): Hunter+24 with the four bar parameters and a free
circular-speed scale, symmetrised library, 0.3 kpc rings with one |z| < 2 layer, scheme B at T1, the +-30% potential-bar prior
(user, 2026-12-11: "Make a corner plot of the final model choice perturbing Hunter+24 potential with Vc_rescaling as a free parameter. Rename
the S, bar_frac, and vc_XXX to something that is more human readable").

Chain: results/gaia_dr4_mira_lmcw0686_hunter24_bar4_vc_phib15to30/chain_sym_r0.3_z2_dz2_B_vc_scale_free_with_potential_bar_prior.npy
(24,000 samples; columns |Omega_b|, phi_b, S, bar_frac, vc_scale; made by dr4_h24_bar4_vc_search.py --posterior --sym).
What the parameters are (potential_family / dr4_h24_bar4_vc_search.py):
  pattern speed Omega_b    the bar's rotation rate;
  bar angle phi_b          angle between the bar's major axis and the Sun-Galactic-centre line;
  bar length (x Hunter+24) S: the bar's non-axisymmetric potential is evaluated at x / S, i.e. the bar stretched by S;
  bar strength (x H+24)    bar_frac: that non-axisymmetric potential multiplied by bar_frac;
  v_c(R0)                  vc_scale: the whole potential multiplied by vc_scale^2, so the rotation curve scales by vc_scale; shown as the
                           circular speed at the Sun, vc_scale x v_c,H24(R0), with v_c,H24(R0) from the Hunter+24 axisymmetric potential at
                           R0 = 8.122 kpc (the bar terms have no axisymmetric part, so this is exact).
Grey lines: Hunter+24 as published (bar length 1, bar strength 1, its own v_c(R0)).
Figure: figures/paper/final_model_corner_hunter24_bar_and_rotation_curve_rescaled.{png,pdf}
Run: python scripts/plot_final_model_corner_hunter24_vc_rescaled.py
"""
import numpy as np
import matplotlib.pyplot as plt
import corner

from common import RESULTS_DIR, INK, INK_2, BLUE_RAMP, set_style, savefig
from potential_family import load_axi

CHAIN = RESULTS_DIR / "gaia_dr4_mira_lmcw0686_hunter24_bar4_vc_phib15to30" / "chain_sym_r0.3_z2_dz2_B_vc_scale_free_with_potential_bar_prior.npy"
R0 = 8.122
FIG = "paper/final_model_corner_hunter24_bar_and_rotation_curve_rescaled"
LABELS = [r"pattern speed" + "\n" + r"$\Omega_b$ [km s$^{-1}$ kpc$^{-1}$]",
          r"bar angle" + "\n" + r"$\phi_b$ [deg]",
          r"bar length" + "\n" + r"($\times$ Hunter+24)",
          r"bar strength" + "\n" + r"($\times$ Hunter+24)",
          r"circular speed" + "\n" + r"at the Sun" + "\n" + r"$v_c(R_0)$ [km s$^{-1}$]"]   # three lines: two were cut at the right edge
SHORT = [r"$\Omega_b$", r"$\phi_b$", "length", "strength", r"$v_c(R_0)$"]
UNITS = ["", r"$^\circ$", "", "", ""]


def main():
    ch = np.load(CHAIN).astype(float)
    pot = load_axi("mw")
    vc0 = float(np.sqrt(R0 * -pot.force([R0, 0.0, 0.0])[0]))
    x = ch.copy()
    x[:, 4] = ch[:, 4] * vc0
    q = np.percentile(x, [16, 50, 84], axis=0)
    print(f"{CHAIN.name}: {len(ch):,} samples; Hunter+24 v_c(R0 = {R0}) = {vc0:.2f} km/s")
    for i, lab in enumerate(["Omega_b", "phi_b", "bar length S", "bar strength bar_frac", "v_c(R0) [km/s]"]):
        print(f"  {lab}: {q[1, i]:.4g} (16-84%: {q[0, i]:.4g} - {q[2, i]:.4g})")
    print(f"  vc_scale: {np.percentile(ch[:, 4], [16, 50, 84]).round(4)}")
    print("  correlation matrix:\n" + np.array2string(np.corrcoef(x.T), precision=2, suppress_small=True))

    set_style()
    plt.rcParams.update({"axes.labelsize": 13, "xtick.labelsize": 10.5, "ytick.labelsize": 10.5})
    col = BLUE_RAMP[5]
    fig = corner.corner(x, labels=LABELS, bins=30, smooth=1.0, color=col, quantiles=[0.16, 0.5, 0.84], plot_datapoints=False,
                        fill_contours=True, levels=(0.393, 0.865), truths=[None, None, 1.0, 1.0, vc0], truth_color=INK_2,
                        label_kwargs=dict(fontsize=13), labelpad=0.12, max_n_ticks=4,
                        hist_kwargs=dict(lw=1.6), contour_kwargs=dict(linewidths=1.2))
    fig.set_size_inches(9.8, 9.4)
    axes = np.array(fig.axes).reshape(5, 5)
    for i in range(5):
        lo, md, hi = q[:, i]
        fmt = ".1f" if i in (0, 1, 4) else ".2f"
        axes[i, i].set_title(f"{SHORT[i]} = {md:{fmt}}" + rf"$^{{+{hi - md:{fmt}}}}_{{-{md - lo:{fmt}}}}$" + UNITS[i], fontsize=12, color=INK)
    fig.text(0.55, 0.80, "Hunter+24 potential, bar and rotation curve rescaled\n"
             "DR4 Miras, log P ≤ 2.6; 1024 trial potentials\n"
             "±30% potential-bar prior\n"
             "contours: 39% and 86% (1σ, 2σ in 2D)\n"
             "grey: Hunter+24 as published", fontsize=11, color=INK_2, va="top", linespacing=1.4)
    fig.subplots_adjust(left=0.12, bottom=0.12, right=0.93, top=0.95)      # room for the last label and title on the right
    from common import FIG_DIR
    out = FIG_DIR / f"{FIG}.png"
    for ext in (".png", ".pdf"):
        fig.savefig(out.with_suffix(ext), pad_inches=0.15)     # house style crops tight; a small pad keeps the edge labels whole
    print(f"saved figures/{FIG}.png")
    print(f"saved {out.with_suffix('.pdf').name}")


if __name__ == "__main__":
    main()
