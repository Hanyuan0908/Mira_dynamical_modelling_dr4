"""Paper figure: full corner plot of the ADOPTED final model (Decision (user), 2026-12-09): Hunter+24 with the four bar parameters and a free
rotation-curve scale, symmetrised library, 0.3 kpc rings with one |z| < 2 layer, scheme B at T1, the +-30% potential-bar prior, with three
panels in the empty upper triangle that help read the result (user, 2026-12-11).

User, 2026-12-11: "Make a corner plot of the final model ... Rename the S, bar_frac, and vc_XXX to something more human readable"; then
"Leave column name without words in it. And write Omega_b, phi_b, S_L, S_A, S_Vc, and we later need to define all these in the paper ...
Remove the word annotation in the upper right blank space. Add three panels there: an x-y view of the classified x1 orbits that tells us the
bar dynamical length ... use two vertical lines to label the dynamical length R_x1; an A2/A0 vs R plot of the fitted bar with 16-84th
percentile too, and label the Hunter+24 one as a dashed black line; a Vc vs R plot with Hunter+24 and McMillan17 potential line added".

Chain: results/gaia_dr4_mira_lmcw0686_hunter24_bar4_vc_phib15to30/chain_sym_r0.3_z2_dz2_B_vc_scale_free_with_potential_bar_prior.npy
(24,000 samples; columns |Omega_b|, phi_b, S, bar_frac, vc_scale). Symbols (to be defined in the paper; potential_family /
dr4_h24_bar4_vc_search.py):
  Omega_b   pattern speed;  phi_b  bar angle (bar major axis vs the Sun-GC line);
  S_L = S          bar LENGTH scale: the bar's non-axisymmetric potential evaluated at x / S_L (bar stretched by S_L);
  S_A = bar_frac   bar AMPLITUDE (strength) scale: that non-axisymmetric potential multiplied by S_A;
  S_Vc = vc_scale  ROTATION-CURVE scale: the whole potential multiplied by S_Vc^2, so v_c(R) -> S_Vc v_c(R) at EVERY radius (the bar terms
                   have no m = 0 part).
(The grey Hunter+24 reference lines, S_L = S_A = S_Vc = 1, were removed: user 2026-12-11, "Remove also the black lines".) Diagonal: median and 16-84% (dashed), written inside the panel.
Upper-triangle panels:
  x1 orbits: the x1 orbits (adopted pipeline, bar_x1_dynamical_length_adopted_hunter24_vc_model.py) at the design point closest to the
      posterior median, their positions in the bar frame stacked over the library snapshots t = 0.30-1.0 Gyr (traj_NNNN.npy), log density;
      vertical dashed lines at x = +-R_x1 (p99 of the x1 R_apo after the second-peak rule);
  A2/A0(R): m = 2 amplitude of the midplane density over the azimuthal mean (plot_bar_strength_profile_recovery.a2_over_a0) at N_DRAW
      posterior draws of (S_L, S_A) (S_Vc scales the density uniformly and leaves A2/A0 unchanged): median and 16-84%; Hunter+24 (S_L = S_A
      = 1) dashed black;
  (V_c(R) panel removed, user 2026-12-11: "remove the rotation curve figure and only have the bar strength and length figure"; the
  numbers are still printed.) The two panels are stacked vertically in the free block rows 1-3 x columns 4-5 (1.5 cells tall each);
  the x1 panel carries "R_x1 = X.X kpc".
Cache: data/final_model_corner_insets_cache.npz.
Figure: figures/paper/final_model_corner_hunter24_bar_and_rotation_curve_rescaled.{png,pdf}
Run: python scripts/plot_final_model_corner_hunter24_vc_rescaled.py [--replot] [--vc-fixed-at-1]
     (--vc-fixed-at-1: S_Vc = 1 chain, 4 x 4 -> figures/paper/final_model_corner_hunter24_bar_without_rotation_curve_rescaling.{png,pdf})
"""
import argparse
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import corner
import agama

from common import DATA_DIR, RESULTS_DIR, FIG_DIR, INK, INK_2, BLUE_RAMP, CMAP_SEQ_W, set_style
from potential_family import load_axi

RUN = "gaia_dr4_mira_lmcw0686_hunter24_bar4_vc_phib15to30"
CHAIN = RESULTS_DIR / RUN / "chain_sym_r0.3_z2_dz2_B_vc_scale_free_with_potential_bar_prior.npy"
X1_JSON = RESULTS_DIR / RUN / "x1_adopted_model_point.json"
RUNS = Path(os.environ.get("MIRA_DR4_RUNS", Path.home() / "mira_dr4_runs")) / RUN
CACHE = DATA_DIR / "final_model_corner_insets_cache.npz"
FIG = "paper/final_model_corner_hunter24_bar_and_rotation_curve_rescaled"
# the same fit with S_Vc fixed at 1 (user, 2026-12-14: "another version of the corner plots ... with our final version of the posterior without
# Vc rescaling"): 4 x 4 corner; x1 inset from x1_vc_fixed_at_1_model_point.json (design point 973, see bar_x1_dynamical_length_adopted_...)
CHAIN_VC1 = RESULTS_DIR / RUN / "chain_sym_r0.3_z2_dz2_B_vc_scale_fixed_at_1_with_potential_bar_prior.npy"
X1_JSON_VC1 = RESULTS_DIR / RUN / "x1_vc_fixed_at_1_model_point.json"
CACHE_VC1 = DATA_DIR / "final_model_corner_insets_cache_vc_fixed_at_1.npz"
FIG_VC1 = "paper/final_model_corner_hunter24_bar_without_rotation_curve_rescaling"
N_DRAW, WORKERS = 300, 6
LABELS = [r"$\Omega_b$ [km s$^{-1}$ kpc$^{-1}$]", r"$\phi_b$ [deg]", r"$S_L$", r"$S_A$", r"$S_{V_c}$"]
SHORT = [r"$\Omega_b$", r"$\phi_b$", r"$S_L$", r"$S_A$", r"$S_{V_c}$"]
UNITS = ["", r"$^\circ$", "", "", ""]
R_VC = np.linspace(0.3, 15.0, 150)


def _a2(draws):
    from plot_bar_strength_profile_recovery import a2_over_a0
    return np.array([a2_over_a0("mw", f, S) for S, f in draws])


def insets_data(ch, x1_json=X1_JSON):
    from plot_bar_strength_profile_recovery import a2_over_a0, R_GRID
    import steady_state_likelihood as ssl
    idx = np.random.default_rng(7).choice(len(ch), N_DRAW, replace=False)
    draws = [(ch[i, 2], ch[i, 3]) for i in idx]
    with ProcessPoolExecutor(WORKERS) as ex:
        a2 = np.vstack(list(ex.map(_a2, [draws[k::WORKERS] for k in range(WORKERS)])))
    a2_q = np.nanpercentile(a2, [16, 50, 84], axis=0)
    a2_h24 = a2_over_a0("mw", 1.0, 1.0)
    pot = load_axi("mw")
    vc_h24 = np.sqrt(R_VC * -pot.force(np.column_stack([R_VC, 0 * R_VC, 0 * R_VC]))[:, 0])
    mc = agama.Potential(os.path.join(os.path.dirname(agama.__file__), "data", "McMillan17.ini"))
    vc_mc = np.sqrt(R_VC * -mc.force(np.column_stack([R_VC, 0 * R_VC, 0 * R_VC]))[:, 0])
    x1 = json.load(open(x1_json))
    traj = np.load(RUNS / f"traj_{x1['idx']:04d}.npy", mmap_mode="r")
    t = ssl.times_for_traj(traj)
    snaps = np.flatnonzero(t >= ssl.T_MIN_GYR - 1e-9)
    pos = np.asarray(traj[np.array(x1["x1_stars"])][:, snaps, :2], dtype=float).reshape(-1, 2)
    return dict(R_a2=R_GRID, a2_q=a2_q, a2_h24=a2_h24, R_vc=R_VC, vc_h24=vc_h24, vc_mc=vc_mc, xy=pos, R_x1=x1["R_x1_p99"],
                x1_idx=x1["idx"], x1_n=x1["n_x1_main"], t_lo=t[snaps[0]], t_hi=t[snaps[-1]])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replot", action="store_true")
    ap.add_argument("--vc-fixed-at-1", action="store_true", help="the S_Vc = 1 posterior (4 x 4 corner)")
    a = ap.parse_args()
    chain, x1_json, cache, fig_name = ((CHAIN_VC1, X1_JSON_VC1, CACHE_VC1, FIG_VC1) if a.vc_fixed_at_1 else (CHAIN, X1_JSON, CACHE, FIG))
    ch_all = np.load(chain).astype(float)
    n = 4 if a.vc_fixed_at_1 else 5
    ch = ch_all[:, :n]
    q = np.percentile(ch, [16, 50, 84], axis=0)
    print(f"{chain.name}: {len(ch):,} samples")
    for i, lab in enumerate(["Omega_b", "phi_b", "S_L (S)", "S_A (bar_frac)", "S_Vc (vc_scale)"][:n]):
        print(f"  {lab}: {q[1, i]:.4g} (16-84%: {q[0, i]:.4g} - {q[2, i]:.4g})")
    if a.replot and cache.exists():
        f = np.load(cache)
        D = {k: f[k] for k in f.files}
    else:
        D = insets_data(ch, x1_json)
        np.savez_compressed(cache, **D)
    k_m, k_h = np.nanargmax(D["a2_q"][1]), np.nanargmax(D["a2_h24"])
    i8 = np.argmin(np.abs(D["R_vc"] - 8.122))
    vq = np.percentile(ch_all[:, 4], [16, 50, 84])
    print(f"A2/A0: fitted peak {D['a2_q'][1][k_m]:.3f} ({D['a2_q'][0][k_m]:.3f}-{D['a2_q'][2][k_m]:.3f} at that R) at R {D['R_a2'][k_m]:.1f} kpc; "
          f"Hunter+24 peak {D['a2_h24'][k_h]:.3f} at {D['R_a2'][k_h]:.1f} kpc")
    print(f"V_c(R {D['R_vc'][i8]:.2f}): Hunter+24 {D['vc_h24'][i8]:.1f}, fitted {vq[1] * D['vc_h24'][i8]:.1f} ({vq[0] * D['vc_h24'][i8]:.1f}-"
          f"{vq[2] * D['vc_h24'][i8]:.1f}), McMillan17 {D['vc_mc'][i8]:.1f} km/s")
    print(f"x1: design point {int(D['x1_idx'])}, {int(D['x1_n'])} orbits, R_x1 = {float(D['R_x1']):.2f} kpc; snapshots {float(D['t_lo']):.2f}-"
          f"{float(D['t_hi']):.2f} Gyr")

    set_style()
    plt.rcParams.update({"axes.labelsize": 14, "xtick.labelsize": 10.5, "ytick.labelsize": 10.5})
    col = BLUE_RAMP[5]
    fig = corner.corner(ch, labels=LABELS[:n], bins=30, smooth=1.0, color=col, quantiles=[0.16, 0.5, 0.84], plot_datapoints=False,
                        fill_contours=True, levels=(0.393, 0.865), truths=None,   # Hunter+24 reference lines removed (user, 2026-12-11)
                        label_kwargs=dict(fontsize=14), labelpad=0.4 * (n + 0.05 * (n - 1)) / 5.2 - 0.3, max_n_ticks=4, hist_kwargs=dict(lw=1.6),
                        # corner puts the labels at -(0.3 + labelpad) panel sizes; this keeps the 5 x 5 distance (0.10) in inches for 4 x 4
                        contour_kwargs=dict(linewidths=1.2))
    fig.set_size_inches(11.0, 11.0)
    fig.subplots_adjust(left=0.09, bottom=0.09, right=0.985, top=0.985, wspace=0.05, hspace=0.05)
    axes = np.array(fig.axes).reshape(n, n)
    for i in range(n):                                   # median and 16-84% INSIDE the diagonal panel (frees the cell above for the insets)
        ax = axes[i, i]
        ax.set_ylim(0, ax.get_ylim()[1] * 1.45)
        lo, md, hi = q[:, i]
        fmt = ".1f" if i in (0, 1) else ".2f" if i in (2, 3) else ".3f"
        ax.text(0.5, 0.97, f"{SHORT[i]} = {md:{fmt}}" + rf"$^{{+{hi - md:{fmt}}}}_{{-{md - lo:{fmt}}}}$" + UNITS[i], transform=ax.transAxes,
                ha="center", va="top", fontsize=11.5, color=INK, zorder=10,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.9))   # over the dashed quantile lines

    def box(r0, c0, r1, c1, pl=0.0, pb=0.0, pt=0.0, pr=0.0):
        p0, p1 = axes[r0, c0].get_position(), axes[r1, c1].get_position()
        x0, x1_, y1, y0 = p0.x0 + pl, p1.x1 - pr, p0.y1 - pt, p1.y0 + pb
        return fig.add_axes([x0, y0, x1_ - x0, y1 - y0])

    # the two panels stacked vertically in the free block rows 0-2 x columns 3-4, 1.5 cells tall each (user, 2026-12-11: "Make the two
    # additional panels larger and maybe stack them vertically. In the bar length one, also label R_x1 = X.X kpc")
    c0 = n - 2                                                    # 5 x 5: rows 0-2 x columns 3-4; 4 x 4: rows 0-1 x columns 2-3
    top, bot = axes[0, c0].get_position().y1, axes[n - 3, c0].get_position().y0
    xl, xr = axes[0, c0].get_position().x0 + 0.06, axes[0, n - 1].get_position().x1 - 0.005
    mid = 0.5 * (top + bot)
    gap_lab = 0.052                                               # room for the upper panel's x label
    ax = fig.add_axes([xl, mid + gap_lab, xr - xl, top - 0.006 - mid - gap_lab])
    R = D["R_a2"]
    ax.fill_between(R, D["a2_q"][0], D["a2_q"][2], color=col, alpha=0.25, lw=0)
    ax.plot(R, D["a2_q"][1], color=col, lw=2.0, label="this work")
    ax.plot(R, D["a2_h24"], color=INK, lw=1.5, ls="--", label="Hunter+24")
    ax.legend(loc="upper right", frameon=False, fontsize=10.5, handlelength=1.6, borderaxespad=0.3)
    ax.set_xlim(0, 8)
    ax.set_ylim(0, 0.6)
    ax.set_xlabel(r"$R$ [kpc]")
    ax.set_ylabel(r"$A_2/A_0$")
    ax.text(0.03, 0.96, "(a)", transform=ax.transAxes, ha="left", va="top", fontsize=13, fontweight="bold", color=INK)   # user, 2026-12-12
    # x1 orbits (lower half): bar length; equal scale, the box decides the y range
    ax = fig.add_axes([xl, bot + gap_lab, xr - xl, mid - 0.012 - bot - gap_lab])
    ex, ey = np.linspace(-6, 6, 121), np.linspace(-4, 4, 81)
    h = np.histogram2d(D["xy"][:, 0], D["xy"][:, 1], bins=[ex, ey])[0]
    ax.pcolormesh(ex, ey, np.where(h > 0, h, np.nan).T, cmap=CMAP_SEQ_W, norm=LogNorm(vmin=1, vmax=h.max()), rasterized=True)
    Rx1 = float(D["R_x1"])
    for s in (-1, 1):
        ax.axvline(s * Rx1, color=INK, lw=1.3, ls="--")
    ax.set_xlim(-6, 6)
    ax.set_ylim(-4, 4)
    ax.set_aspect("equal", adjustable="datalim")
    ax.text(Rx1 - 0.15, 0.95, rf"$R_{{x1}} = {Rx1:.1f}$ kpc", transform=ax.get_xaxis_transform(), ha="right", va="top", fontsize=11.5,
            color=INK, bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))
    ax.set_xlabel(r"$x$ [kpc]")
    ax.set_ylabel(r"$y$ [kpc]")
    ax.set_xticks([-5, 0, 5])
    ax.text(0.03, 0.96, "(b)", transform=ax.transAxes, ha="left", va="top", fontsize=13, fontweight="bold", color=INK, zorder=10,
            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85))
    ax.text(0.03, 0.05, "x1 orbits", transform=ax.transAxes, ha="left", va="bottom", fontsize=10.5, color=INK,
            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))

    out = FIG_DIR / f"{fig_name}.png"
    for ext in (".png", ".pdf"):
        fig.savefig(out.with_suffix(ext), pad_inches=0.15)     # house style crops tight; a small pad keeps the edge labels whole
    print(f"saved figures/{fig_name}.png")


if __name__ == "__main__":
    main()
