"""Gaia DR4 LPV catalogue: the period - apparent G magnitude plane of the LPVs in the LMC region.

The DR4 `vari_long_period_variable` table has no positions (astrometry is still to be fetched), so
sky positions come from `source_id`: source_id // 2**35 is the HEALPix level-12 NESTED pixel
(~0.86 arcmin), and its centre is used as the position. The LMC region is a circle of radius
`--radius` (default 8 deg) around (RA, Dec) = `--centre` (default 80.89, -69.76 deg).

Periods and magnitudes are those of the photometric Fourier model (only sources with
model_phot_num_frequencies > 0 have them):
  - model_phot_frequency[6] holds (f, 2f) pairs; the fundamentals are at indices 0, 2, 4, ordered by
    the number of bands they were detected in, NOT by amplitude (catalogue README);
  - the "dominant" period is the fundamental with the largest G Fourier amplitude
    (model_g_amplitude at the same index);
  - G is model_g_mean_mag, the constant term of the G-band Fourier model (a mean magnitude).

Figure (figures/gaia_dr4_lpv/lmc_lpv_period_vs_apparent_G_magnitude.png):
  (a) sky map (gnomonic, square 0.1 deg pixels) of every DR4 LPV around the LMC, with the selection
      circle; (b) dominant period vs G, one point per star; (c) every fundamental period vs G (up to
      three per star).

Run: python scripts/plot_dr4_lpv_lmc_period_magnitude.py [--radius 8]
"""
import argparse
from pathlib import Path

import numpy as np
import healpy as hp
from scipy.ndimage import median_filter
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from astropy.io import fits

from common import CMAP_SEQ, ACCENT, INK_2, set_style, savefig

DR4_LPV_FILE = Path.home() / "Desktop/PhD_projects/spectroscopic_catalogues/GaiaDR4/gaiadr4_vari_long_period_variable.fits"
HEALPIX12_DIVISOR = 2 ** 35  # source_id // 2**35 = HEALPix level-12 nested index (Gaia documentation)


def healpix12_position(source_id):
    th, ph = hp.pix2ang(2 ** 12, source_id // HEALPIX12_DIVISOR, nest=True)
    return np.degrees(ph), 90.0 - np.degrees(th)


def gnomonic(ra, dec, ra0, dec0):
    """Tangent-plane coordinates (deg) about (ra0, dec0); xi grows to the East. Also returns the
    angular separation (deg)."""
    a, d, a0, d0 = map(np.radians, (ra, dec, ra0, dec0))
    cosc = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    xi = np.cos(d) * np.sin(a - a0) / cosc
    eta = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / cosc
    sep = np.degrees(np.arccos(np.clip(cosc, -1, 1)))
    return np.degrees(xi), np.degrees(eta), sep


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--catalogue", type=Path, default=DR4_LPV_FILE)
    ap.add_argument("--radius", type=float, default=8.0, help="LMC selection radius (deg)")
    ap.add_argument("--centre", type=float, nargs=2, default=(80.89, -69.76), help="RA Dec (deg)")
    ap.add_argument("--background-annulus", type=float, nargs=2, default=(12.0, 15.0),
                    help="annulus (deg) used to estimate the foreground density")
    args = ap.parse_args()
    ra0, dec0 = args.centre

    with fits.open(args.catalogue, memmap=True) as hdul:
        d = hdul[1].data
        n_all = len(d)
        ra, dec = healpix12_position(np.asarray(d["source_id"]))
        xi, eta, sep = gnomonic(ra, dec, ra0, dec0)
        near = np.flatnonzero(sep < 15.0)                    # for the sky panel
        sel = np.flatnonzero(sep < args.radius)
        bkg = np.flatnonzero((sep >= args.background_annulus[0]) & (sep < args.background_annulus[1]))
        cols = {}
        for c in ["model_phot_num_frequencies", "model_phot_frequency", "model_g_amplitude",
                  "model_g_mean_mag", "model_bp_mean_mag", "model_rp_mean_mag", "score_lpv",
                  "chemical_type"]:
            col = d[c]
            cols[c] = np.asarray(col[sel])
        nf_bkg = np.asarray(d["model_phot_num_frequencies"][bkg])
        f0_sky = np.asarray(d["model_phot_frequency"][:, 0])     # whole sky, for the stripe check

    print(f"catalogue rows: {n_all:,}")
    print(f"LPVs within {args.radius:g} deg of ({ra0}, {dec0}): {sel.size:,}")
    nf = cols["model_phot_num_frequencies"]
    has_model = nf > 0
    print("  model_phot_num_frequencies:", dict(zip(*np.unique(nf, return_counts=True))))
    print(f"  with a photometric model (period + model G): {has_model.sum():,}"
          f"; without: {(~has_model).sum():,}")
    sc = cols["score_lpv"]
    for s in np.unique(sc):
        print(f"  score_lpv {s}: {np.sum(sc == s):,} ({np.sum((sc == s) & has_model):,} with a model)")
    ct = cols["chemical_type"]
    print("  chemical_type (with a model):",
          {k or "unclassified": int(np.sum((ct == k) & has_model)) for k in np.unique(ct)})

    # foreground estimate from the annulus
    area = lambda r1, r2: 2 * np.pi * (np.cos(np.radians(r1)) - np.cos(np.radians(r2))) * (180 / np.pi) ** 2
    a_sel, a_bkg = area(0, args.radius), area(*args.background_annulus)
    for lab, n_b in [("all", bkg.size), ("with a model", int(np.sum(nf_bkg > 0)))]:
        dens = n_b / a_bkg
        print(f"  foreground ({lab}): {n_b} in the {args.background_annulus} deg annulus = {dens:.2f}/deg^2"
              f" -> ~{dens * a_sel:.0f} expected in the {a_sel:.0f} deg^2 circle")

    # periods: fundamentals at indices 0, 2, 4
    f = cols["model_phot_frequency"][has_model][:, 0::2]          # (n, 3)
    amp = cols["model_g_amplitude"][has_model][:, 0::2]
    g = cols["model_g_mean_mag"][has_model].astype(float)
    nfund = np.isfinite(f).sum(1)
    print("  fundamentals per modelled star:", dict(zip(*np.unique(nfund, return_counts=True))))
    harm = cols["model_phot_frequency"][has_model][:, 1::2]
    ok = np.isfinite(harm) & np.isfinite(f)
    print(f"  check harmonic/fundamental ratio: min {np.min(harm[ok] / f[ok]):.6f}, max {np.max(harm[ok] / f[ok]):.6f}")
    amp_masked = np.where(np.isfinite(f) & np.isfinite(amp), amp, -np.inf)
    idom = np.argmax(amp_masked, axis=1)
    no_amp = ~np.isfinite(amp_masked).any(1) | np.all(amp_masked == -np.inf, axis=1)
    idom[no_amp] = 0
    print(f"  stars with no finite G amplitude (dominant = index 0): {no_amp.sum()}")
    print(f"  dominant (largest G amplitude) fundamental is NOT index 0 for {np.sum(idom != 0):,}"
          f" of {has_model.sum():,} ({100 * np.mean(idom != 0):.1f}%)")
    p_dom = 1.0 / f[np.arange(len(f)), idom]
    p_all = (1.0 / f)[np.isfinite(f)]
    g_all = np.broadcast_to(g[:, None], f.shape)[np.isfinite(f)]
    print(f"  dominant P (d) percentiles 0/1/50/99/100: {np.round(np.nanpercentile(p_dom, [0, 1, 50, 99, 100]), 1)}")
    print(f"  G percentiles 0/1/50/99/100: {np.round(np.nanpercentile(g, [0, 1, 50, 99, 100]), 2)}")
    print(f"  points in panel (c): {p_all.size:,}")

    # narrow period stripes: 0.005-dex bins holding > 1.8x the running median (15 bins) of the counts
    def stripes(logp, label):
        e = np.arange(1.54, 2.4, 0.005)
        n, _ = np.histogram(logp, e)
        med = median_filter(n.astype(float), 15, mode="nearest")
        ratio = n / np.maximum(med, 1)
        k = np.flatnonzero(ratio > 1.8)
        print(f"  stripes, {label}: {len(k)} bins")
        for j in k:
            print(f"     P {10 ** e[j]:.1f}-{10 ** e[j + 1]:.1f} d: N {n[j]}, local median {med[j]:.0f}, ratio {ratio[j]:.1f}")
    stripes(np.log10(p_dom), "LMC, dominant period")
    stripes(np.log10(1.0 / f[:, 0]), "LMC, index-0 period")
    stripes(np.log10(1.0 / f0_sky[np.isfinite(f0_sky)]), "whole sky, index-0 period")
    a_dom = amp[np.arange(len(f)), idom]
    print(f"  median G amplitude (dominant fundamental), all modelled LMC stars: {np.median(a_dom):.3f} mag")
    for lo, hi in [(45, 48), (62, 64), (93, 99)]:
        m = (p_dom > lo) & (p_dom < hi)
        print(f"  P {lo}-{hi} d: N {m.sum()}, median G amplitude {np.median(a_dom[m]):.3f} mag")

    # faint long-period plume
    bp_rp = (cols["model_bp_mean_mag"] - cols["model_rp_mean_mag"])[has_model]
    ct_m = ct[has_model]
    lp = np.log10(p_dom)
    for lab, m in [("plume: 2.5 < logP < 2.8, G > 17.5", (lp > 2.5) & (lp < 2.8) & (g > 17.5)),
                   ("same periods, G < 17", (lp > 2.5) & (lp < 2.8) & (g < 17))]:
        print(f"  {lab}: N {m.sum()}, median BP-RP {np.nanmedian(bp_rp[m]):.2f}, median G amplitude "
              f"{np.median(a_dom[m]):.2f} mag, chemical_type "
              f"{ {k or 'unclassified': int(np.sum(ct_m[m] == k)) for k in np.unique(ct_m)} }")

    # ---------------- figure ----------------
    set_style()
    fig = plt.figure(figsize=(15.5, 5.2))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.15, 1.15], wspace=0.32)
    ax0 = fig.add_subplot(gs[0])
    ax1 = fig.add_subplot(gs[1])
    ax2 = fig.add_subplot(gs[2], sharey=ax1)

    # (a) sky
    e = np.arange(-15, 15.01, 0.1)
    h, _, _ = np.histogram2d(xi[near], eta[near], bins=[e, e])
    im = ax0.imshow(np.ma.masked_equal(h.T, 0), origin="lower", extent=[e[0], e[-1], e[0], e[-1]],
                    cmap=CMAP_SEQ, norm=LogNorm(vmin=1, vmax=h.max()), interpolation="nearest")
    t = np.linspace(0, 2 * np.pi, 400)
    ax0.plot(args.radius * np.cos(t), args.radius * np.sin(t), color=ACCENT, lw=1.5)
    ax0.set_xlim(15, -15)   # East to the left
    ax0.set_ylim(-15, 15)
    ax0.set_aspect("equal")
    ax0.set_xlabel(r"$\xi$ (deg, East to the left)")
    ax0.set_ylabel(r"$\eta$ (deg, North up)")
    ax0.set_title(f"(a) all DR4 LPVs around the LMC (0.1° pixels)\n"
                  f"{sel.size:,} inside r < {args.radius:g}° (orange)", loc="left")
    fig.colorbar(im, ax=ax0, fraction=0.046, pad=0.03, label="LPVs per pixel")

    xb = np.arange(1.5, 3.36, 0.01)
    yb = np.arange(9.0, 20.01, 0.05)

    def pm_panel(ax, p, mag, title):
        h, _, _ = np.histogram2d(np.log10(p), mag, bins=[xb, yb])
        im = ax.pcolormesh(xb, yb, np.ma.masked_equal(h.T, 0), cmap=CMAP_SEQ,
                           norm=LogNorm(vmin=1, vmax=h.max()), rasterized=True)
        ax.set_xlim(xb[0], xb[-1])
        ax.set_ylim(yb[-1], yb[0])
        ax.set_xlabel(r"$\log_{10}(P\,/\,\mathrm{d})$")
        ax.set_title(title, loc="left")
        n_out = np.sum((np.log10(p) < xb[0]) | (np.log10(p) > xb[-1]) | (mag < yb[0]) | (mag > yb[-1]))
        ax.text(0.02, 0.02, f"{n_out:,} points outside the plotted range", transform=ax.transAxes,
                fontsize=8, color=INK_2)
        top = ax.secondary_xaxis("top", functions=(lambda x: 10 ** x, lambda q: np.log10(np.clip(q, 1e-3, None))))
        top.set_xticks([50, 100, 200, 500, 1000, 2000])
        top.set_xticklabels(["50", "100", "200", "500", "1000", "2000"])
        top.set_xlabel("P (d)", fontsize=9)
        top.tick_params(direction="in")
        return im, n_out

    im1, n1 = pm_panel(ax1, p_dom, g, f"(b) dominant period (largest G amplitude), one per star\n"
                                      f"{has_model.sum():,} LPVs with a photometric model, r < {args.radius:g}°")
    ax1.set_ylabel(r"$G$ (model mean magnitude, mag)")
    fig.colorbar(im1, ax=ax1, fraction=0.046, pad=0.03, label="stars per bin (0.01 dex × 0.05 mag)")
    im2, n2 = pm_panel(ax2, p_all, g_all, f"(c) every fundamental period (up to 3 per star)\n"
                                          f"{p_all.size:,} periods of the same {has_model.sum():,} stars")
    fig.colorbar(im2, ax=ax2, fraction=0.046, pad=0.03, label="periods per bin (0.01 dex × 0.05 mag)")
    print(f"  outside plotted range: panel b {n1}, panel c {n2}")

    savefig(fig, "gaia_dr4_lpv/lmc_lpv_period_vs_apparent_G_magnitude")


if __name__ == "__main__":
    main()
