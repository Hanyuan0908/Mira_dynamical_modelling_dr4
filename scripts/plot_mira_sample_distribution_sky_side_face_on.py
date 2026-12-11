"""Paper figure: where the selected Mira variables are in the Milky Way (user, 2026-12-11: "with the selected Mira variables, we show three
panel for the Mira distribution in the Milky Way. Two elongated panels on the left, shows the l,b and x,z view, and the right panel shows the
xy view").

Stars: the Galactic 6D sample of the final catalogue (in_galactic_6d_sample: distance and proper motion, outside the LMC aperture, not a
globular-cluster member, d < 30 kpc), the sample of the kinematic maps.
Frame (catalogue): Sun at x = -8.122 kpc, y towards l = 90 deg, z towards the NGP (as the kinematic maps).
Panels: (a) sky, l from 180 to -180 deg, |b| <= 60 deg, stars per deg^2 of sky (pixel solid angle with cos b); (b) side view x-z, x +-15,
  z +-5 kpc; (c) face-on x-y, +-15 kpc; (b) and (c) in stars per kpc^2 (projected). Log colour scales, house density colormap (CMAP_SEQ_W).
  Stars outside a panel's range are counted and printed (not drawn).
Figure: figures/paper/dr4_mira_sample_distribution_sky_side_and_face_on_views.{png,pdf}
Run: python scripts/plot_mira_sample_distribution_sky_side_face_on.py
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

from common import DATA_DIR, ACCENT, INK, CMAP_SEQ_W, set_style, savefig

CAT = DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation.csv"
R0 = 8.122
LB, XLIM, ZLIM = 60.0, 15.0, 5.0
DL, DX = 2.0, 0.25                                            # pixel: 2 deg on the sky, 0.25 kpc in space
FIG = "paper/dr4_mira_sample_distribution_sky_side_and_face_on_views"


def density_mesh(ax, fig, x, y, ex, ey, area, label, cax_rect):
    """Log density; the colour bar is an inset in an empty corner of the panel (cax_rect in axes fractions)."""
    h = np.histogram2d(x, y, bins=[ex, ey])[0] / area
    im = ax.pcolormesh(ex, ey, np.where(h > 0, h, np.nan).T, cmap=CMAP_SEQ_W, norm=LogNorm(vmin=np.nanmin(h[h > 0]), vmax=h.max()),
                       rasterized=True, shading="flat")
    cax = ax.inset_axes(cax_rect)
    cb = fig.colorbar(im, cax=cax, orientation="horizontal")
    cb.set_label(label, fontsize=10, labelpad=1)
    cb.ax.tick_params(labelsize=9, pad=1)
    return h


def main():
    c = pd.read_csv(CAT, usecols=["l", "b", "x", "y", "z", "d_kpc", "logp", "in_galactic_6d_sample"], low_memory=False)
    g = c[c["in_galactic_6d_sample"].astype(bool)]
    l = np.where(g["l"] > 180, g["l"] - 360, g["l"]).astype(float)
    b, x, y, z = (g[k].to_numpy(float) for k in ["b", "x", "y", "z"])
    print(f"{CAT.name}: Galactic 6D sample {len(g):,} Miras (log P <= 2.6: {(g['logp'] <= 2.6).sum():,}); d median {g['d_kpc'].median():.1f} kpc, "
          f"5-95% {g['d_kpc'].quantile(0.05):.1f}-{g['d_kpc'].quantile(0.95):.1f}")
    print(f"  outside the panels: |b| > {LB:g}: {(np.abs(b) > LB).sum()}; x-z panel: {((np.abs(x) > XLIM) | (np.abs(z) > ZLIM)).sum()}; "
          f"x-y panel: {((np.abs(x) > XLIM) | (np.abs(y) > XLIM)).sum()}")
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

    density_mesh(a3, fig, x, y, ex, ex, DX * DX, r"stars kpc$^{-2}$", [0.56, 0.915, 0.40, 0.03])   # upper right: x > 2, y > 11 nearly empty
    a3.set_xlim(-XLIM, XLIM)
    a3.set_ylim(-XLIM, XLIM)
    a3.set_aspect("equal")
    a3.set_xlabel(r"$x$ [kpc]")
    a3.set_ylabel(r"$y$ [kpc]")

    for ax, zs in [(a2, 0.0208), (a3, 0.0)]:
        ax.plot(-R0, zs, marker="*", ms=12, mfc=ACCENT, mec=INK, mew=0.6, ls="none", zorder=5)
        ax.plot(0, 0, marker="+", ms=10, mew=1.6, color=INK, ls="none", zorder=5)
    for ax in (a2, a3):
        ax.set_xticks([-15, -10, -5, 0, 5, 10, 15])
    a3.set_yticks([-15, -10, -5, 0, 5, 10, 15], ["", "$-10$", "$-5$", "0", "5", "10", "15"])   # blank -15: it touched the x label
    for ax, tag in [(a1, "(a)"), (a2, "(b)"), (a3, "(c)")]:
        ax.text(0.02 if ax is not a3 else 0.04, 0.95 if ax is not a3 else 0.97, tag, transform=ax.transAxes, ha="left", va="top", fontsize=13,
                fontweight="bold", color=INK, bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.7))
    out = savefig(fig, FIG)
    fig.savefig(out.with_suffix(".pdf"))
    print(f"saved {out.with_suffix('.pdf').name}")


if __name__ == "__main__":
    main()
