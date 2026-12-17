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
  numbers are still printed.)
Layout (2026-12-14): SINGLE COLUMN ONLY, 3.6 in wide at print size (labels 10 pt, ticks 7.5 pt); the 11 in full-page version was deleted
(user: "Don't save so many version. Delete the original one and we only keep the single column one"). Inset limits from the data
(user: "the small panels ... are non-readable ... the choice of the axis limit is bad"): A2/A0 over R 0-6 kpc, 0-0.7; x_1 orbits over
x +-5, y +-3 kpc at equal aspect. 5 x 5: (a) across row 0 x columns 2-4, (b) in rows 1-2 x columns 3-4. 4 x 4 (S_Vc = 1): (a) and (b)
stacked in columns 2-3 with a 0.4 in strip added above the grid (3.6 x 3.96 in). Notation x_1 (user, 2026-12-14).
Cache: data/final_model_corner_insets_cache{,_vc_fixed_at_1}.npz.
Figures: figures/paper/final_model_corner_hunter24_bar_and_rotation_curve_rescaled_single_column.{png,pdf} (adopted, 5 x 5);
         figures/paper/final_model_corner_hunter24_bar_without_rotation_curve_rescaling_single_column.{png,pdf} (--vc-fixed-at-1, 4 x 4)
Run: python scripts/plot_final_model_corner_hunter24_vc_rescaled.py [--replot] [--vc-fixed-at-1]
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
FIG = "paper/final_model_corner_hunter24_bar_and_rotation_curve_rescaled_single_column"
# the same fit with S_Vc fixed at 1 (user, 2026-12-14: "another version of the corner plots ... with our final version of the posterior without
# Vc rescaling"): 4 x 4 corner; x1 inset from x1_vc_fixed_at_1_model_point.json (design point 973, see bar_x1_dynamical_length_adopted_...)
CHAIN_VC1 = RESULTS_DIR / RUN / "chain_sym_r0.3_z2_dz2_B_vc_scale_fixed_at_1_with_potential_bar_prior.npy"
X1_JSON_VC1 = RESULTS_DIR / RUN / "x1_vc_fixed_at_1_model_point.json"
CACHE_VC1 = DATA_DIR / "final_model_corner_insets_cache_vc_fixed_at_1.npz"
FIG_VC1 = "paper/final_model_corner_hunter24_bar_without_rotation_curve_rescaling_single_column"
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
    ap.add_argument("--readmitted", action="store_true",
                    help="the posterior WITH the 2,827 DR4-readmitted stars (dr4_h24_bar4_vc_add_readmitted_stars.py, 2026-12-16): chain from "
                         "results/<RUN>_plus_dr4_readmitted/, figure and cache names + '_plus_dr4_readmitted'; the x1 inset (orbits of the "
                         "old library stars at the adopted design point) is unchanged")
    ap.add_argument("--final-catalogue", action="store_true",
                    help="the posterior of the FINAL catalogue's modelling sample (38,303; dr4_h24_bar4_vc_final_catalogue_sample.py, "
                         "2026-12-17): chain from results/<RUN>_final_catalogue/, names + '_final_catalogue'; x1 inset unchanged")
    a = ap.parse_args()
    chain, x1_json, cache, fig_name = ((CHAIN_VC1, X1_JSON_VC1, CACHE_VC1, FIG_VC1) if a.vc_fixed_at_1 else (CHAIN, X1_JSON, CACHE, FIG))
    for flag, sfx in ((a.readmitted, "_plus_dr4_readmitted"), (a.final_catalogue, "_final_catalogue")):
        if flag:
            chain = RESULTS_DIR / f"{RUN}{sfx}" / chain.name
            cache = cache.with_name(cache.stem + f"{sfx}.npz")
            fig_name = fig_name + sfx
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

    # SINGLE-COLUMN figure only (user, 2026-12-14: "I'm using that plot as a single columned figure" ... "Don't save so many version.
    # Delete the original one and we only keep the single column one"): 3.6 in wide, built at print size (labels 10 pt, ticks 7.5 pt).
    # Inset axis limits from the data (user: "the small panels on the top right are too small ... the choice of the axis limit is bad"):
    # A2/A0 is ~0 beyond R 6 kpc and its 16-84% band peaks at 0.44 / 0.49 -> R 0-6, A2/A0 0-0.7 (room for the legend); the x_1 orbits
    # stay within |x| < 4.24 and |y| < 2.66 kpc (99.9%) -> x +-5, y +-3, equal aspect.
    W, LAB, TICK, TXT = 3.6, 10.0, 7.5, 7.0
    YLAB_IN, XLAB_IN, TICKSPACE_IN, MAR_IN = 0.34, 0.26, 0.27, 0.52
    # 4 x 4: the free upper-triangle block (rows 0-1 x columns 2-3) is too short for two readable panels -> a 0.4 in strip above the grid
    # gives them room (the figure is 3.6 x 3.96 in); 5 x 5: (a) across row 0 x columns 2-4, (b) in rows 1-2 x columns 3-4, no strip
    TOP_IN = 0.40 if n == 4 else 0.04
    ws = 0.06
    grid_w = W - MAR_IN - 0.036                                  # left margin, right margin 0.036 in
    H = MAR_IN + grid_w + TOP_IN                                 # square cells
    set_style()
    plt.rcParams.update({"axes.labelsize": LAB, "xtick.labelsize": TICK, "ytick.labelsize": TICK, "lines.linewidth": 0.8})
    col = BLUE_RAMP[5]
    cell = grid_w / (n + ws * (n - 1))
    lp = TICKSPACE_IN / cell - 0.3                               # corner puts axis labels at -(0.3 + labelpad) panel sizes
    labels = list(LABELS[:n])
    labels[0] = r"$\Omega_b$" + "\n" + r"[km s$^{-1}$ kpc$^{-1}$]"   # the long unit on two lines (it would run into the next label)
    fig = corner.corner(ch, labels=labels, bins=30, smooth=1.0, color=col, quantiles=[0.16, 0.5, 0.84], plot_datapoints=False,
                        fill_contours=True, levels=(0.393, 0.865), truths=None,   # Hunter+24 reference lines removed (user, 2026-12-11)
                        label_kwargs=dict(fontsize=LAB), labelpad=lp, max_n_ticks=3, hist_kwargs=dict(lw=0.9),
                        contour_kwargs=dict(linewidths=0.7))
    fig.set_size_inches(W, H)
    fig.subplots_adjust(left=MAR_IN / W, bottom=MAR_IN / H, right=1 - 0.036 / W, top=(MAR_IN + grid_w) / H, wspace=ws, hspace=ws)
    axes = np.array(fig.axes).reshape(n, n)
    for ax in fig.axes:
        ax.tick_params(length=2.5, width=0.6, pad=1.5)
        for sp in ax.spines.values():
            sp.set_linewidth(0.6)
    rend = fig.canvas.get_renderer()
    for i in range(n):            # median and 16-84% inside the diagonal panel; the number only (the column's axis label names it)
        ax = axes[i, i]
        ax.set_ylim(0, ax.get_ylim()[1] * 1.45)
        lo, md, hi = q[:, i]
        fmt = ".1f" if i in (0, 1) else ".2f" if i in (2, 3) else ".3f"
        fs = 7.5
        tx = ax.text(0.5, 0.97, f"{md:{fmt}}" + rf"$^{{+{hi - md:{fmt}}}}_{{-{md - lo:{fmt}}}}$" + UNITS[i], transform=ax.transAxes,
                     ha="center", va="top", fontsize=fs, color=INK, zorder=10, bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.9))
        while tx.get_window_extent(rend).width > 0.95 * ax.get_window_extent(rend).width and fs > 5.5:
            fs -= 0.25
            tx.set_fontsize(fs)

    # inset rectangles (figure fractions)
    def pos(c):
        return axes[0, c].get_position() if c < n else None
    xr = axes[0, n - 1].get_position().x1
    fig_top = 1 - 0.03 / H
    if n == 4:
        c0 = axes[0, 2].get_position()
        xa = c0.x0 + YLAB_IN / W
        y_bot = axes[1, 2].get_position().y0                     # bottom of the block (row 1)
        hb_in = 0.66                                             # (b): x +-5 / y +-3 at equal aspect over ~1.1 in
        rect_b = [xa, y_bot + XLAB_IN / H, xr - xa, hb_in / H]
        ya0 = rect_b[1] + rect_b[3] + XLAB_IN / H
        rect_a = [xa, ya0, xr - xa, fig_top - ya0]
    else:
        r0, r2 = axes[0, 2].get_position(), axes[2, 3].get_position()
        xa = r0.x0 + YLAB_IN / W
        rect_a = [xa, r0.y0, xr - xa, fig_top - r0.y0]
        xb = axes[0, 3].get_position().x0 + YLAB_IN / W
        yb1 = r0.y0 - XLAB_IN / H
        rect_b = [xb, r2.y0 + XLAB_IN / H, xr - xb, yb1 - r2.y0 - XLAB_IN / H]

    # (a) A2/A0(R)
    ax = fig.add_axes(rect_a)
    R = D["R_a2"]
    ax.fill_between(R, D["a2_q"][0], D["a2_q"][2], color=col, alpha=0.25, lw=0)
    ax.plot(R, D["a2_q"][1], color=col, lw=1.2, label="this work")
    ax.plot(R, D["a2_h24"], color=INK, lw=1.0, ls="--", label="Hunter+24")
    ax.legend(loc="upper right", frameon=False, fontsize=TXT, handlelength=1.4, borderaxespad=0.2, labelspacing=0.1, borderpad=0.1)
    ax.set_xlim(0, 6)
    ax.set_ylim(0, 0.7)
    ax.set_xticks([0, 2, 4, 6])
    ax.set_yticks([0, 0.2, 0.4, 0.6])
    ax.set_xlabel(r"$R$ [kpc]", labelpad=1)
    ax.set_ylabel(r"$A_2/A_0$", labelpad=1)
    ax.text(0.03, 0.96, "(a)", transform=ax.transAxes, ha="left", va="top", fontsize=8.5, fontweight="bold", color=INK)   # user, 2026-12-12
    insets = [ax]
    # (b) x_1 orbits ("x_1, not x1": user, 2026-12-14)
    ax = fig.add_axes(rect_b)
    ex, ey = np.linspace(-5, 5, 101), np.linspace(-3, 3, 61)
    h = np.histogram2d(D["xy"][:, 0], D["xy"][:, 1], bins=[ex, ey])[0]
    ax.pcolormesh(ex, ey, np.where(h > 0, h, np.nan).T, cmap=CMAP_SEQ_W, norm=LogNorm(vmin=1, vmax=h.max()), rasterized=True)
    Rx1 = float(D["R_x1"])
    for s in (-1, 1):
        ax.axvline(s * Rx1, color=INK, lw=0.9, ls="--")
    ax.set_xlim(-5, 5)
    ax.set_ylim(-3, 3)
    ax.set_aspect("equal", adjustable="box")
    ax.set_anchor("C")
    ax.set_xticks([-4, -2, 0, 2, 4])
    ax.set_yticks([-2, 0, 2])
    ax.set_xlabel(r"$x$ [kpc]", labelpad=1)
    ax.set_ylabel(r"$y$ [kpc]", labelpad=1)
    ax.text(0.02, 0.97, r"$\bf{(b)}$ $x_1$ orbits", transform=ax.transAxes, ha="left", va="top", fontsize=TXT, color=INK, zorder=10,
            bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.85))
    ax.text(0.5, 0.03, rf"$R_{{x_1}} = {Rx1:.1f}$ kpc", transform=ax.transAxes, ha="center", va="bottom", fontsize=TXT, color=INK, zorder=10,
            bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.85))
    insets.append(ax)
    for ax in insets:
        ax.tick_params(length=2.5, width=0.6, pad=1.5, labelsize=TICK - 0.5)
        ax.xaxis.label.set_size(LAB - 1.5)
        ax.yaxis.label.set_size(LAB - 1.5)
        for sp in ax.spines.values():
            sp.set_linewidth(0.6)

    out = FIG_DIR / f"{fig_name}.png"
    for ext in (".png", ".pdf"):
        fig.savefig(out.with_suffix(ext), pad_inches=0.03, dpi=400)   # house style crops tight; a small pad keeps the edge labels whole
    print(f"saved figures/{fig_name}.png")


if __name__ == "__main__":
    main()
