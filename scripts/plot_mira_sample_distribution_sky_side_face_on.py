"""Paper figure: where the selected Mira variables are in the Milky Way (user, 2026-12-11: "with the selected Mira variables, we show three
panel for the Mira distribution in the Milky Way. Two elongated panels on the left, shows the l,b and x,z view, and the right panel shows the
xy view").

Stars (user, 2026-12-11: "Include those that doesn't have RV"): every selected O-rich Mira with a PL distance, RV or not
(make_mira_selection_positions_with_and_without_rv.py: in_galactic_5d_sample, same cuts as the 6D sample: outside the LMC aperture, not a GC
member, d < 30 kpc; distances identical to the catalogue's for the 6D stars). First version: the Galactic 6D sample only (49,373).
Face-on panel +-10 kpc (user; first version +-15).
Frame (catalogue): Sun at x = -8.122 kpc, y towards l = 90 deg, z towards the NGP (as the kinematic maps).
Panels: (a) sky, l from 180 to -180 deg, |b| <= 60 deg, stars per deg^2 of sky (pixel solid angle with cos b); (b) side view x-z, x +-15,
  z +-5 kpc; (c) face-on x-y, +-15 kpc; (b) and (c) in stars per kpc^2 (projected). Log colour scales, house density colormap (CMAP_SEQ_W).
  Stars outside a panel's range are counted and printed (not drawn).
Sample (2026-12-16): with the DR4-readmitted Mira candidates (YSO cut by the DR4 classifier), 67,053 + 6,287 = 73,340 stars.
Figure: figures/paper/dr4_mira_sample_distribution_sky_side_and_face_on_views.{png,pdf}
Run: python scripts/plot_mira_sample_distribution_sky_side_face_on.py
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

import matplotlib.patheffects as pe

from common import DATA_DIR, ACCENT, INK, CMAP_SEQ_W, set_style, savefig
from scipy.ndimage import gaussian_filter

from plot_dr4_mira_bar_kinematic_maps_publication import contrast_shade

GC_COLOUR = "#ffcc1a"

# the NEW sample (user, 2026-12-16: "Update the density and kinematic map plots with our new sample"): the positions file + the DR4-readmitted
# Mira candidates with the same cuts (make_dr4_mira_samples_plus_dr4_readmitted.py); before: ..._relation.csv (make_mira_selection_positions_
# with_and_without_rv.py), 67,053 stars in the figure
CAT = DATA_DIR / "gaia_dr4_orich_mira_selection_positions_with_and_without_rv_lmc_wesenheit0686_relation_plus_dr4_readmitted.csv"
R0 = 8.122
LB, XLIM, ZLIM, XY_LIM = 60.0, 15.0, 5.0, 10.0          # face-on panel +-10 kpc (user, 2026-12-11; first version +-15)
DL, DX = 2.0, 0.25                                            # pixel: 2 deg on the sky, 0.25 kpc in space
FIG = "paper/dr4_mira_sample_distribution_sky_side_and_face_on_views"


DRAW_CONTOURS = False                                       # removed (user, 2026-12-11: "looks worse than the one without contour, remove it")
N_CONTOUR, CONTOUR_SMOOTH_PIX, CONTOUR_LOW_PCT = 5, 1.5, 50   # first try: 1.0 px from the 40th percentile (outer contours broke up)                     # contours (user, 2026-12-11: "Add some contour to the 2d histogram")


def density_mesh(ax, fig, x, y, ex, ey, area, label, cax_rect):
    """Log density; the colour bar is an inset in an empty corner of the panel (cax_rect in axes fractions). Contours of the log density,
    smoothed by CONTOUR_SMOOTH_PIX pixels (linear density, empty pixels = 0), at N_CONTOUR log-spaced levels from a percentile of the non-empty
    pixels (CONTOUR_LOW_PCT) to just below the peak, each in the colour map's colour at its level shifted in lightness (contrast_shade), also marked on the
    colour bar."""
    h = np.histogram2d(x, y, bins=[ex, ey])[0] / area
    norm = LogNorm(vmin=np.nanmin(h[h > 0]), vmax=h.max())
    im = ax.pcolormesh(ex, ey, np.where(h > 0, h, np.nan).T, cmap=CMAP_SEQ_W, norm=norm, rasterized=True, shading="flat")
    cax = ax.inset_axes(cax_rect)
    cb = fig.colorbar(im, cax=cax, orientation="horizontal")
    cb.set_label(label, fontsize=10, labelpad=1)
    cb.ax.tick_params(labelsize=9, pad=1)
    # smooth the LINEAR density with empty pixels as zero, then take the log: continuous contours (smoothing the log with empty pixels left
    # blank broke the outer contours into dashes at every empty pixel)
    if not DRAW_CONTOURS:
        return h
    hs = gaussian_filter(h, CONTOUR_SMOOTH_PIX)
    logh = np.log10(np.where(hs > 0, hs, np.nan))
    pos = h[h > 0]
    lv = np.linspace(np.log10(np.percentile(pos, CONTOUR_LOW_PCT)), np.log10(h.max()) - 0.25, N_CONTOUR)
    cols = [contrast_shade(CMAP_SEQ_W(norm(10 ** v))) for v in lv]
    xc, yc = 0.5 * (ex[1:] + ex[:-1]), 0.5 * (ey[1:] + ey[:-1])
    cs = ax.contour(xc, yc, logh.T, levels=lv, colors=cols, linewidths=1.0, linestyles="solid", negative_linestyles="solid", zorder=3)
    cb.add_lines(10 ** lv, cols, [1.2] * len(lv))               # the contour levels marked on the colour bar
    print(f"  contours ({label}): " + ", ".join(f"{10 ** v:.3g}" for v in lv))
    return h


def main():
    c = pd.read_csv(CAT, usecols=["l", "b", "x", "y", "z", "d_kpc", "logp", "rv_status", "selection", "tmass_quality_ac", "in_galactic_6d_sample",
                                  "in_galactic_5d_sample", "in_distribution_figure_sample"], low_memory=False)
    # every selected Mira with a distance, RV or not, any measured 2MASS quality, plus the unclassified-XP stars passing Zhang+24's O-rich cuts
    # (user, 2026-12-11: "as complete as Fig 2 in Zhang et al. 2024"); earlier: in_galactic_5d_sample (61,453), first: the 6D sample (49,373)
    g = c[c["in_distribution_figure_sample"].astype(bool)]
    l = np.where(g["l"] > 180, g["l"] - 360, g["l"]).astype(float)
    b, x, y, z = (g[k].to_numpy(float) for k in ["b", "x", "y", "z"])
    six = g["in_galactic_6d_sample"].astype(bool).to_numpy()
    print(f"selection {g['selection'].value_counts().to_dict()}; 2MASS A-C {int(g['tmass_quality_ac'].sum()):,}")
    e04 = np.linspace(-10, 10, 51)
    h04 = np.histogram2d(x, y, bins=[e04, e04])[0]
    print(f"empty 0.4 kpc cells in +-10 kpc (Zhang+24's grid; their figure 3.1%): {100 * np.mean(h04 == 0):.1f}%")
    print(f"{CAT.name}: figure sample {len(g):,} Miras ({six.sum():,} in the 6D analysis sample; RV status "
          + ", ".join(f"{k} {v:,}" for k, v in g["rv_status"].value_counts().items()) + f"); log P <= 2.6: {(g['logp'] <= 2.6).sum():,}; "
          f"d median {g['d_kpc'].median():.1f} kpc, 5-95% {g['d_kpc'].quantile(0.05):.1f}-{g['d_kpc'].quantile(0.95):.1f}")
    d = g["d_kpc"].to_numpy()
    print("  share WITHOUT a reliable RV (not in the 6D sample) by region:")
    regs = [("all", np.ones(len(g), bool)), ("d < 3 kpc", d < 3), ("d 3-6", (d >= 3) & (d < 6)), ("d 6-10", (d >= 6) & (d < 10)),
            ("d 10-15", (d >= 10) & (d < 15)), ("d >= 15", d >= 15), ("|b| < 2 deg", np.abs(b) < 2), ("|b| >= 5 deg", np.abs(b) >= 5),
            ("far-side plane: 1 < x < 8, |z| < 0.25", (x > 1) & (x < 8) & (np.abs(z) < 0.25)),
            ("near-side plane: -8 < x < -1, |z| < 0.25", (x > -8) & (x < -1) & (np.abs(z) < 0.25))]
    for lab, m in regs:
        print(f"    {lab}: {m.sum():,} stars, {(m & six).sum():,} with a reliable RV; without: {np.mean(~six[m]):.2f}")
    print(f"  outside the panels: |b| > {LB:g}: {(np.abs(b) > LB).sum()}; x-z panel: {((np.abs(x) > XLIM) | (np.abs(z) > ZLIM)).sum()}; "
          f"x-y panel (+-{XY_LIM:g}): {((np.abs(x) > XY_LIM) | (np.abs(y) > XY_LIM)).sum()}")
    print(f"  |b| < 5 deg: {np.mean(np.abs(b) < 5):.2f}; |l| < 30 deg: {np.mean(np.abs(l) < 30):.2f}; R < 5 kpc: {np.mean(np.hypot(x, y) < 5):.2f}; "
          f"|z| < 1 kpc: {np.mean(np.abs(z) < 1):.2f}")

    set_style()
    # explicit placement in inches: two 3:1 panels on the left, a square on the right as tall as the left stack
    W, H = 11.4, 4.95
    wl, hl, gap, bot, left = 5.7, 1.9, 0.62, 0.52, 0.62
    side = 2 * hl + gap
    xr = left + wl + 0.78
    fig = plt.figure(figsize=(W, H))
    a2 = fig.add_axes([left / W, bot / H, wl / W, hl / H])
    a1 = fig.add_axes([left / W, (bot + hl + gap) / H, wl / W, hl / H])
    a3 = fig.add_axes([xr / W, bot / H, side / W, side / H])
    cb_corner = [0.70, 0.86, 0.27, 0.05]                      # upper right of the 3:1 panels: |b| > 35 deg, |z| > 3.2 kpc are nearly empty

    el, eb = np.arange(-180, 180 + 1e-9, DL), np.arange(-LB, LB + 1e-9, DL)
    sa = DL * DL * np.cos(np.radians(0.5 * (eb[1:] + eb[:-1])))[None, :]
    density_mesh(a1, fig, l, b, el, eb, sa, r"stars deg$^{-2}$", cb_corner)
    a1.set_xlim(180, -180)
    a1.set_ylim(-LB, LB)
    a1.set_aspect("equal")
    a1.set_xticks([180, 120, 60, 0, -60, -120, -180], ["180", "120", "60", "0", "300", "240", "180"])
    a1.set_yticks([-60, -30, 0, 30, 60], ["", "$-30$", "0", "30", "60"])    # blank -60: it touched the l = 180 label
    a1.set_xlabel(r"$\ell$ [deg]")
    a1.set_ylabel(r"$b$ [deg]")

    ex, ez = np.arange(-XLIM, XLIM + 1e-9, DX), np.arange(-ZLIM, ZLIM + 1e-9, DX)
    density_mesh(a2, fig, x, z, ex, ez, DX * DX, r"stars kpc$^{-2}$", cb_corner)
    a2.set_xlim(-XLIM, XLIM)
    a2.set_ylim(-ZLIM, ZLIM)
    a2.set_aspect("equal")
    a2.set_xlabel(r"$x$ [kpc]")
    a2.set_ylabel(r"$z$ [kpc]")

    exy = np.arange(-XY_LIM, XY_LIM + 1e-9, DX)
    density_mesh(a3, fig, x, y, exy, exy, DX * DX, r"stars kpc$^{-2}$", [0.56, 0.915, 0.40, 0.03])
    a3.set_xlim(-XY_LIM, XY_LIM)
    a3.set_ylim(-XY_LIM, XY_LIM)
    a3.set_aspect("equal")
    a3.set_xlabel(r"$x$ [kpc]")
    a3.set_ylabel(r"$y$ [kpc]")

    for ax, zs in [(a2, 0.0208), (a3, 0.0)]:
        ax.plot(-R0, zs, marker="*", ms=12, mfc=ACCENT, mec=INK, mew=0.6, ls="none", zorder=5)
        ax.plot(0, 0, marker="+", ms=10, mew=1.8, color=GC_COLOUR, ls="none", zorder=6,       # gold with a dark outline (user: "make the
                path_effects=[pe.withStroke(linewidth=3.4, foreground=INK)])                    # central + more obvious coloured"; then
                                                                                                # "make the + sign smaller": 15 -> 10 pt)
    a2.set_xticks([-15, -10, -5, 0, 5, 10, 15])
    a3.set_xticks([-10, -5, 0, 5, 10])
    a3.set_yticks([-10, -5, 0, 5, 10], ["", "$-5$", "0", "5", "10"])   # blank -10: it touched the x label
    for ax, tag in [(a1, "(a)"), (a2, "(b)"), (a3, "(c)")]:
        ax.text(0.02 if ax is not a3 else 0.04, 0.95 if ax is not a3 else 0.97, tag, transform=ax.transAxes, ha="left", va="top", fontsize=13,
                fontweight="bold", color=INK, bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.7))
    out = savefig(fig, FIG)
    fig.savefig(out.with_suffix(".pdf"))
    print(f"saved {out.with_suffix('.pdf').name}")


if __name__ == "__main__":
    main()
