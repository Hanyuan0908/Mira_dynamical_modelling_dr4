"""Paper figure: the concept of the dynamical modelling (user, 2026-12-11: "only keep the style in the top panel to illustrate the concept.
We have three column and three rows. 1st column: True potential, 2nd column: wrong pattern speed, 3rd column: wrong strength. 1st row: t=0,
2nd row: t=1 and bottom panels are just one panel shows the evolution of the quadrupole strength as a function of time").

The N-body mock, whose potential is known: the same 1,493,610 star particles with R < 8 kpc, rotated by the true bar angle (27 deg) and
integrated forward for 1 Gyr (41 snapshots, every 25 Myr) in three potentials of the trial family (steady_state_likelihood.
bar_aligned_potential): the true one (|Omega_b| 26.02 km/s/kpc, bar_frac 1, S 1), a wrong pattern speed (|Omega_b| 33, +27%) and a wrong bar
strength (bar_frac 0.5). Trajectories saved by make_animation_vR_quadrupole_correct_vs_wrong_potential.py (--stage integrate, pool),
~/mira_dr4_runs/animations/traj_pool_<case>_cNN.npy.
Maps: that script's vR_map, bar-frame mean v_R, |z| < 1 kpc, folded (x, y) -> (-x, -y), 0.25 kpc pixels, Gaussian 0.5 kpc, R < 6 kpc.
Bottom: amplitude of the <v_R> quadrupole (least-squares m = 2 term in 1 < R < 4 kpc, |z| < 1) relative to t = 0, from that script's
quadrupole_vs_time_pool.npz.
Figure: figures/paper/dynamical_modelling_concept_vR_quadrupole_true_vs_wrong_pattern_speed_and_bar_strength.{png,pdf}
--layout compact (user, 2026-12-11: "less redundant by showing that figure only once"): the t = 0 map once, an arrow, the three t = 1 Gyr
maps in one row, the quadrupole panel below -> ..._compact_single_start_map.{png,pdf}.
--layout tree (user, 2026-12-11): the t = 0 map alone, centred on the top row, three arrows down to the t = 1 Gyr maps (wrong pattern speed
left, true potential centre, wrong bar strength right), quadrupole panel below -> ..._start_map_on_top_three_arrows.{png,pdf}.
Contours (compact and tree; user, 2026-12-11): <v_R> = +-5, +-10, +-15, +-20 km/s, red positive, blue negative.
Compact layout (the paper figure), 2026-12-17 (user): circular map panels (clipped at R 5.85 kpc, no box), dashed x = 0 and y = 0, and in (a)
the bar as an ellipse along x_bar (semi-major axis = the true dynamical length 5.05 kpc of the t = 7 N-body; semi-minor 1.5 kpc illustrative).
Run: python scripts/plot_dynamical_modelling_concept_correct_vs_wrong_potential.py [--layout grid | compact | tree]
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse

from common import ACCENT, INK, INK_2, INK_MUTED, set_style, savefig
from make_animation_vR_quadrupole_correct_vs_wrong_potential import vR_map, quadrupole, OUT_DIR as ANIM_DIR
from plot_dr4_mira_bar_kinematic_maps_publication import CMAP_DIV

CASES = [("truth", "true potential", INK), ("pattern_speed", r"wrong pattern speed ($\Omega_b$ +27%)", ACCENT),
         ("bar_strength", r"wrong bar strength ($\times 0.5$)", "#2f6fbf")]
SNAPS = [(0, "$t = 0$"), (40, "$t = 1$ Gyr")]
PIX, SMOOTH, RMAX, VLIM = 0.25, 0.5, 6.0, 30.0           # maps reach ~+-25 km/s; +-30 for contrast
FIG = "paper/dynamical_modelling_concept_vR_quadrupole_true_vs_wrong_pattern_speed_and_bar_strength"
FIG_COMPACT = FIG + "_compact_single_start_map"
FIG_TREE = FIG + "_start_map_on_top_three_arrows"
CONTOUR_LEVELS = [-20.0, -15.0, -10.0, -5.0, 5.0, 10.0, 15.0, 20.0]   # red positive, blue negative (user, 2026-12-11: first +-10, +-20,
                                                            # then "add slightly more contours"), as the v_R contours of the
                                                            # publication kinematic maps


def maps_and_quadrupoles():
    edges = np.arange(-7.0, 7.0 + 1e-9, PIX)
    out, qcheck = {}, {}
    for case, _, _ in CASES:
        snaps = {k: [] for k, _ in SNAPS}
        j = 0
        while (ANIM_DIR / f"traj_pool_{case}_c{j:02d}.npy").exists():
            a = np.load(ANIM_DIR / f"traj_pool_{case}_c{j:02d}.npy", mmap_mode="r")
            for k, _ in SNAPS:
                snaps[k].append(np.asarray(a[:, k], dtype=np.float64))
            j += 1
        w = {k: np.concatenate(v) for k, v in snaps.items()}
        out[case] = [vR_map(w[k], edges, SMOOTH, RMAX) for k, _ in SNAPS]
        q0, q1 = quadrupole(w[0]), quadrupole(w[40])
        qcheck[case] = (abs(q1) / abs(q0), np.degrees(np.angle(q1 / q0)) / 2, len(w[0]))
    return edges, out, qcheck


CONTOUR_WIDTHS = [0.8 + 0.7 * (abs(v) - 5) / 15 for v in CONTOUR_LEVELS]    # 0.8 pt at +-5 to 1.5 pt at +-20


def contours(ax, edges, M):
    c = 0.5 * (edges[1:] + edges[:-1])
    return ax.contour(c, c, M, levels=CONTOUR_LEVELS, colors=[CMAP_DIV(0.0) if v < 0 else CMAP_DIV(1.0) for v in CONTOUR_LEVELS],
                      linewidths=CONTOUR_WIDTHS, linestyles="solid", alpha=0.75, zorder=3)


# circular map panels (user, 2026-12-17, on this paper figure: "changing the upper panels into circular panels instead of box, and add
# dashed line for both x=0 and y=0, and add a bar ellipse to label the bar major axis in the left one"): the map and its contours clipped
# to a circle just inside the R < RMAX mask (hides the mask's pixel steps), a circular border, no box; dashed x = 0 and y = 0
R_CLIP = RMAX - 0.15
# the bar in panel (a): semi-major axis = the true dynamical length of this N-body snapshot (the fiducial t = 7, |Omega_b| 26.02;
# results/bar_dynamical_length.csv, row nbody, L_true 5.05 kpc), along x_bar; the semi-minor axis (1.5 kpc) is illustrative only
BAR_A, BAR_B = 5.05, 1.5


def circular_map(ax, im, cs):
    disk = Circle((0, 0), R_CLIP, transform=ax.transData)
    im.set_clip_path(disk)
    cs.set_clip_path(disk)
    ax.add_patch(Circle((0, 0), R_CLIP, fill=False, ec=INK, lw=0.9, zorder=5))
    for xy in (([-R_CLIP, R_CLIP], [0, 0]), ([0, 0], [-R_CLIP, R_CLIP])):
        ax.plot(*xy, color=INK, lw=0.8, ls=(0, (4, 3)), alpha=0.75, zorder=4)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0, pad=2)


def style_map(ax, edges):
    ax.axhline(0, color=INK, lw=0.8, ls=":", alpha=0.7)
    lim = RMAX * 1.02
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")
    ax.set_xticks([-5, 0, 5])
    ax.set_yticks([-5, 0, 5])
    ax.set_xlabel(r"$x_\mathrm{bar}$ [kpc]")


def plot_compact(edges, maps, qz, t):
    """The t = 0 map once (identical for the three potentials: same stars), then an arrow and the three t = 1 Gyr maps, one row; the
    quadrupole strength against time below (user, 2026-12-11: "make it less redundant by showing that figure only once")."""
    set_style()
    W, H = 11.4, 6.0                                            # 0.1 in taller than before, for the suptitle
    fig = plt.figure(figsize=(W, H))
    fig.suptitle("Methodology illustration", y=(H - 0.10) / H, va="top", fontsize=16, fontweight="bold", color=INK)   # user, 2026-12-11
    left, side, gap, arrow_gap, cbw = 0.72, 2.25, 0.14, 0.62, 0.14
    y_map, h_strip, y_strip = 2.72, 1.42, 0.62
    xs = [left, left + side + arrow_gap] + [left + side + arrow_gap + k * (side + gap) for k in (1, 2)]
    panels = [(maps["truth"][0], "start ($t = 0$)\nsame for every potential", INK)] + \
             [(maps[c][1], f"$t = 1$ Gyr\n{lab}", col) for c, lab, col in CASES]
    for k, (x0, (M, ttl, col)) in enumerate(zip(xs, panels)):
        ax = fig.add_axes([x0 / W, y_map / H, side / W, side / H])
        im = ax.pcolormesh(edges, edges, M, cmap=CMAP_DIV, vmin=-VLIM, vmax=VLIM, rasterized=True)
        cs = contours(ax, edges, M)
        style_map(ax, edges)
        ax.lines[0].remove()                                   # style_map's dotted y = 0: replaced by the dashed axes of circular_map
        circular_map(ax, im, cs)
        if k == 0:                                             # the bar's major axis, start map only
            # subtle (user, 2026-12-17: "The bar ellipse is too ugly there. Make it fainter ... we only want to notice the audience that
            # this is the bar orientation"): a translucent grey band under the contours, a thin faint edge, a small grey italic label
            ax.add_patch(Ellipse((0, 0), 2 * BAR_A, 2 * BAR_B, fc="0.25", ec="none", alpha=0.13, zorder=2))
            ax.add_patch(Ellipse((0, 0), 2 * BAR_A, 2 * BAR_B, fill=False, ec="0.3", lw=0.8, alpha=0.55, zorder=2))
            ax.text(BAR_A - 0.35, 0.22, "bar", ha="right", va="bottom", fontsize=9.5, style="italic", color="0.25", zorder=7)
        ax.set_title(ttl, fontsize=11.5, color=col, pad=5, linespacing=1.15)
        if k == 0:
            ax.set_ylabel(r"$y_\mathrm{bar}$ [kpc]")
        else:
            ax.tick_params(labelleft=False)
        ax.text(0.04, 0.96, f"({'abcd'[k]})", transform=ax.transAxes, ha="left", va="top", fontsize=12.5, fontweight="bold", color=INK,
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.75))
    # arrow between the start map and the evolved maps
    xa0, xa1, ya = (left + side + 0.07) / W, (left + side + arrow_gap - 0.07) / W, (y_map + 0.5 * side) / H
    fig.add_artist(plt.matplotlib.patches.FancyArrowPatch((xa0, ya), (xa1, ya), transform=fig.transFigure, arrowstyle="-|>",
                                                          mutation_scale=16, lw=1.6, color=INK_2))
    fig.text(0.5 * (xa0 + xa1), ya + 0.03, "1 Gyr", ha="center", va="bottom", fontsize=10.5, color=INK_2)
    xr = xs[-1] + side + 0.12
    cax = fig.add_axes([xr / W, y_map / H, cbw / W, side / H])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label(r"$\langle v_R \rangle$ [km s$^{-1}$]")
    cb.add_lines(CONTOUR_LEVELS, [CMAP_DIV(0.0) if v < 0 else CMAP_DIV(1.0) for v in CONTOUR_LEVELS], CONTOUR_WIDTHS)
    ax = fig.add_axes([left / W, y_strip / H, (xs[-1] + side - left) / W, h_strip / H])
    for case, lab, col in CASES:
        a = np.abs(qz[case]) / np.abs(qz[case][0])
        ax.plot(t, a, color=col, lw=2.2, label=lab)
    ax.axhline(1, color=INK_MUTED, lw=0.8, ls=":")
    ax.set_xlim(0, 1)
    ax.set_ylim(0.3, 1.12)
    ax.set_xlabel("time [Gyr]")
    ax.set_ylabel("quadrupole\nstrength / $t = 0$")
    ax.legend(loc="lower center", frameon=False, fontsize=10.5, ncol=3, handlelength=1.6, columnspacing=1.2, borderaxespad=0.3)
    ax.text(0.995, 0.95, "(e)", transform=ax.transAxes, ha="right", va="top", fontsize=12.5, fontweight="bold", color=INK)
    out = savefig(fig, FIG_COMPACT)
    fig.savefig(out.with_suffix(".pdf"))
    print(f"saved {out.with_suffix('.pdf').name}")


def strength_panel(ax, qz, t, tag):
    for case, lab, col in CASES:
        a = np.abs(qz[case]) / np.abs(qz[case][0])
        ax.plot(t, a, color=col, lw=2.2, label=lab)
    ax.axhline(1, color=INK_MUTED, lw=0.8, ls=":")
    ax.set_xlim(0, 1)
    ax.set_ylim(0.3, 1.12)
    ax.set_xlabel("time [Gyr]")
    ax.set_ylabel("quadrupole\nstrength / $t = 0$")
    ax.legend(loc="lower center", frameon=False, fontsize=10.5, ncol=3, handlelength=1.6, columnspacing=1.2, borderaxespad=0.3)
    ax.text(0.995, 0.95, tag, transform=ax.transAxes, ha="right", va="top", fontsize=12.5, fontweight="bold", color=INK)


def plot_tree(edges, maps, qz, t):
    """The t = 0 map alone, centred on the top row; three arrows down to the t = 1 Gyr maps: wrong pattern speed (left), true potential
    (centre), wrong bar strength (right); the quadrupole strength against time below (user, 2026-12-11)."""
    from matplotlib.patches import FancyArrowPatch
    set_style()
    W, H = 8.9, 9.3
    fig = plt.figure(figsize=(W, H))
    left, side, gap, cbw = 0.78, 2.25, 0.16, 0.14
    y_strip, h_strip = 0.62, 1.42
    y_row2 = y_strip + h_strip + 0.80
    y_top = y_row2 + side + 1.35
    xs = [left + k * (side + gap) for k in range(3)]
    order = [("pattern_speed", 1), ("truth", 0), ("bar_strength", 2)]          # left, centre, right; CASES index for label and colour
    x_top = xs[1]
    ax0 = fig.add_axes([x_top / W, y_top / H, side / W, side / H])
    ax0.pcolormesh(edges, edges, maps["truth"][0], cmap=CMAP_DIV, vmin=-VLIM, vmax=VLIM, rasterized=True)
    contours(ax0, edges, maps["truth"][0])
    style_map(ax0, edges)
    ax0.set_ylabel(r"$y_\mathrm{bar}$ [kpc]")
    ax0.set_title("start ($t = 0$)", fontsize=12, color=INK, pad=5)
    ax0.text(0.04, 0.96, "(a)", transform=ax0.transAxes, ha="left", va="top", fontsize=12.5, fontweight="bold", color=INK,
             bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.75))
    for k, (case, ci) in enumerate(order):
        _, lab, col = CASES[ci]
        ax = fig.add_axes([xs[k] / W, y_row2 / H, side / W, side / H])
        im = ax.pcolormesh(edges, edges, maps[case][1], cmap=CMAP_DIV, vmin=-VLIM, vmax=VLIM, rasterized=True)
        contours(ax, edges, maps[case][1])
        style_map(ax, edges)
        ax.set_title(lab, fontsize=11.5, color=col, pad=5)
        if k == 0:
            ax.set_ylabel(r"$y_\mathrm{bar}$ [kpc]")
        else:
            ax.tick_params(labelleft=False)
        ax.text(0.04, 0.96, f"({'bcd'[k]})", transform=ax.transAxes, ha="left", va="top", fontsize=12.5, fontweight="bold", color=INK,
                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.75))
        # arrow from below the start map's x label to above this map's title
        x_start = x_top + side * (0.5 + 0.28 * (k - 1))
        x_end = xs[k] + 0.5 * side
        fig.add_artist(FancyArrowPatch((x_start / W, (y_top - 0.62) / H), (x_end / W, (y_row2 + side + 0.36) / H), transform=fig.transFigure,
                                       arrowstyle="-|>", mutation_scale=17, lw=1.8, color=col, shrinkA=0, shrinkB=0))
    fig.text((x_top + 0.5 * side + 0.08) / W, (y_top - 0.62 - 0.5 * (y_top - 0.62 - y_row2 - side - 0.36)) / H, "1 Gyr", ha="left",
             va="center", fontsize=11, color=INK_2)
    cax = fig.add_axes([(xs[-1] + side + 0.12) / W, y_row2 / H, cbw / W, side / H])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label(r"$\langle v_R \rangle$ [km s$^{-1}$]")
    cb.add_lines(CONTOUR_LEVELS, [CMAP_DIV(0.0) if v < 0 else CMAP_DIV(1.0) for v in CONTOUR_LEVELS], CONTOUR_WIDTHS)
    strength_panel(fig.add_axes([left / W, y_strip / H, (xs[-1] + side - left) / W, h_strip / H]), qz, t, "(e)")
    out = savefig(fig, FIG_TREE)
    fig.savefig(out.with_suffix(".pdf"))
    print(f"saved {out.with_suffix('.pdf').name}")


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--layout", choices=["grid", "compact", "tree"], default="grid",
                    help="grid: 3 x 2 maps (first version); compact: the t = 0 map once, then the three t = 1 Gyr maps in a row")
    args = ap.parse_args()
    edges, maps, qcheck = maps_and_quadrupoles()
    if args.layout in ("compact", "tree"):
        qz_ = np.load(ANIM_DIR / "quadrupole_vs_time_pool.npz")
        (plot_compact if args.layout == "compact" else plot_tree)(edges, maps, qz_, qz_["t_myr"] / 1000)
        return
    qz = np.load(ANIM_DIR / "quadrupole_vs_time_pool.npz")
    t = qz["t_myr"] / 1000
    for case, lab, _ in CASES:
        a = np.abs(qz[case]) / np.abs(qz[case][0])
        print(f"{case}: {qcheck[case][2]:,} stars; quadrupole at 1 Gyr / start {a[-1]:.2f} (recomputed from the maps' stars "
              f"{qcheck[case][0]:.2f}, turned {qcheck[case][1]:+.1f} deg); min over 0-1 Gyr {a.min():.2f} at {t[np.argmin(a)]:.3f} Gyr; "
              f"mean over 0.25-1 Gyr {a[t >= 0.25].mean():.2f}")

    set_style()
    W, H = 8.6, 8.4
    fig = plt.figure(figsize=(W, H))
    left, gapx, side, cbw = 0.80, 0.12, 2.25, 0.16
    bot_strip, h_strip, gap_mid, gapy = 0.62, 1.75, 0.80, 0.12
    y_row1 = bot_strip + h_strip + gap_mid
    rows_y = [y_row1 + side + gapy, y_row1]                   # t = 0 on top, t = 1 Gyr below
    for i, (case, lab, col) in enumerate(CASES):
        for r, (k, tlab) in enumerate(SNAPS):
            x0 = left + i * (side + gapx)
            ax = fig.add_axes([x0 / W, rows_y[r] / H, side / W, side / H])
            im = ax.pcolormesh(edges, edges, maps[case][r], cmap=CMAP_DIV, vmin=-VLIM, vmax=VLIM, rasterized=True)
            ax.axhline(0, color=INK, lw=0.8, ls=":", alpha=0.7)
            lim = RMAX * 1.02
            ax.set_xlim(-lim, lim)
            ax.set_ylim(-lim, lim)
            ax.set_aspect("equal")
            ax.set_xticks([-5, 0, 5])
            ax.set_yticks([-5, 0, 5])
            if r == 0:
                ax.set_title(lab, fontsize=11.5, color=col, pad=6)
                ax.tick_params(labelbottom=False)
            else:
                ax.set_xlabel(r"$x_\mathrm{bar}$ [kpc]")
            if i == 0:
                ax.set_ylabel(r"$y_\mathrm{bar}$ [kpc]")
                ax.text(-0.42, 0.5, tlab, transform=ax.transAxes, rotation=90, ha="center", va="center", fontsize=13)
            else:
                ax.tick_params(labelleft=False)
            ax.text(0.04, 0.96, f"({'abcdef'[r * 3 + i]})", transform=ax.transAxes, ha="left", va="top", fontsize=12.5, fontweight="bold",
                    color=INK, bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.75))
    xr = left + 3 * side + 2 * gapx + 0.12
    cax = fig.add_axes([xr / W, y_row1 / H, cbw / W, (2 * side + gapy) / H])
    cb = fig.colorbar(im, cax=cax)
    cb.set_label(r"$\langle v_R \rangle$ [km s$^{-1}$]")

    ax = fig.add_axes([left / W, bot_strip / H, (3 * side + 2 * gapx) / W, h_strip / H])
    for case, lab, col in CASES:
        a = np.abs(qz[case]) / np.abs(qz[case][0])
        ax.plot(t, a, color=col, lw=2.2, label=lab)
    ax.axhline(1, color=INK_MUTED, lw=0.8, ls=":")
    ax.set_xlim(0, 1)
    ax.set_ylim(0.3, 1.12)                                     # room below the curves (minimum 0.46) for the legend
    ax.set_xlabel("time [Gyr]")
    ax.set_ylabel("quadrupole\nstrength / $t = 0$")
    ax.legend(loc="lower center", frameon=False, fontsize=10.5, ncol=3, handlelength=1.6, columnspacing=1.0, borderaxespad=0.3)
    ax.text(0.99, 0.95, "(g)", transform=ax.transAxes, ha="right", va="top", fontsize=12.5, fontweight="bold", color=INK)
    out = savefig(fig, FIG)
    fig.savefig(out.with_suffix(".pdf"))
    print(f"saved {out.with_suffix('.pdf').name}")


if __name__ == "__main__":
    main()
