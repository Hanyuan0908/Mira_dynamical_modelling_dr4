"""Where the Miras sit in the Gaia colour-absolute magnitude diagram, with ordinary nearby stars behind them, for demonstration
(user, 2026-12-03).

  fetch  (1) a random sample of Gaia DR3 stars within 200 pc (parallax > 5 mas, parallax_over_error > 10, BP and RP flux S/N > 20,
             RUWE < 1.4, random_index < 6e7, i.e. about 44k stars, under the cap; runs with < 4e8 and < 1e8 hit the archive's 50,000-row cap and covered the sky unevenly), anonymous archive query -> data/gaia_dr3_nearby_stars_200pc_random_sample.csv;
         (2) the Schlegel, Finkbeiner & Davis (1998) dust maps (kbarbary/sfddata on GitHub) -> data/sfd_dust_maps/.
  plot   background: those stars, M_G = G + 5 log10(parallax/100) (no extinction within 200 pc), drawn as a 2D density.
         Miras: the adopted catalogue's Galactic Miras (in_galactic_6d_sample) at |b| > 10 deg (outside the plane's dust and
         the bulge), mean DR4 G and BP - RP, PL distance modulus dm (LMC W = Ks - 0.686 (J - Ks) relation), extinction from SFD with
         the Schlafly & Finkbeiner (2011) 0.86 rescaling and A_G / E(B-V) = 2.740, E(BP-RP) / E(B-V) = 1.339 (mean-star
         coefficients; for very red stars they are smaller, so the Miras' correction is if anything slightly too large).
         Miras coloured by log P.
Figure: figures/gaia_dr4_lpv/mira_location_in_gaia_colour_absolute_magnitude_diagram_with_nearby_stars.png
Run: python scripts/plot_mira_location_in_gaia_cmd.py fetch | plot
"""
import argparse
import subprocess

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, LinearSegmentedColormap

from common import DATA_DIR, INK_2, set_style, savefig

NEARBY = DATA_DIR / "gaia_dr3_nearby_stars_200pc_random_sample.csv"
SFD_DIR = DATA_DIR / "sfd_dust_maps"
CAT = DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation.csv"
QUERY = """
SELECT source_id, phot_g_mean_mag, bp_rp, parallax
FROM gaiadr3.gaia_source
WHERE parallax > 5 AND parallax_over_error > 10 AND phot_bp_mean_flux_over_error > 20 AND phot_rp_mean_flux_over_error > 20
  AND ruwe < 1.4 AND random_index < 60000000
"""
B_MIN = 10.0


def fetch():
    from astroquery.gaia import Gaia
    if not NEARBY.exists():
        job = Gaia.launch_job_async(QUERY, verbose=False)
        r = job.get_results().to_pandas()
        r.to_csv(NEARBY, index=False)
        print(f"nearby stars: {len(r):,} -> {NEARBY}")
    SFD_DIR.mkdir(exist_ok=True)
    for f in ["SFD_dust_4096_ngp.fits", "SFD_dust_4096_sgp.fits"]:
        if not (SFD_DIR / f).exists():
            subprocess.run(["curl", "-sSL", "-o", str(SFD_DIR / f), f"https://github.com/kbarbary/sfddata/raw/master/{f}"], check=True)
        print(f"{f}: {(SFD_DIR / f).stat().st_size / 1e6:.1f} MB")


def sfd_ebv(l, b):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from dustmaps.sfd import SFDQuery
    q = SFDQuery(map_dir=str(SFD_DIR))
    return q(SkyCoord(l=l * u.deg, b=b * u.deg, frame="galactic"))


def plot():
    n = pd.read_csv(NEARBY)
    n = n[np.isfinite(n["bp_rp"])]
    n["MG"] = n["phot_g_mean_mag"] + 5 * np.log10(n["parallax"] / 100)
    c = pd.read_csv(CAT, low_memory=False)
    m = c[c["in_galactic_6d_sample"] & (c["b"].abs() > B_MIN) & np.isfinite(c["bp_rp"]) & np.isfinite(c["phot_g_mean_mag"])].copy()
    ebv = 0.86 * sfd_ebv(m["l"].to_numpy(), m["b"].to_numpy())
    m["MG"] = m["phot_g_mean_mag"] - m["dm"] - 2.740 * ebv
    m["bp_rp0"] = m["bp_rp"] - 1.339 * ebv
    print(f"nearby stars: {len(n):,}; M_G 1/50/99% {np.percentile(n['MG'], [1, 50, 99]).round(2)}")
    print(f"Miras at |b| > {B_MIN:g}: {len(m):,}; E(B-V) (SF11) median {np.median(ebv):.3f}, 95% {np.percentile(ebv, 95):.3f}; "
          f"M_G 5/50/95% {np.percentile(m['MG'], [5, 50, 95]).round(2)}; (BP-RP)_0 5/50/95% {np.percentile(m['bp_rp0'], [5, 50, 95]).round(2)}")
    giants = n[(n["MG"] < 3) & (n["bp_rp"] > 0.9)]
    print(f"brightest nearby giants: M_G 1% {np.percentile(giants['MG'], 1):.2f}; reddest giants (M_G < 3) BP-RP 99% {np.percentile(giants['bp_rp'], 99):.2f}; "
          f"Miras brighter than the nearby giants' 1%: {100 * np.mean(m['MG'] < np.percentile(giants['MG'], 1)):.0f}%, "
          f"redder than their 99%: {100 * np.mean(m['bp_rp0'] > np.percentile(giants['bp_rp'], 99)):.0f}%")

    set_style()
    fig, ax = plt.subplots(figsize=(7.6, 8.2))
    grey = LinearSegmentedColormap.from_list("grey_seq", ["#e4e3df", "#8a8984", "#3a3937"])
    h = ax.hexbin(n["bp_rp"], n["MG"], gridsize=(170, 150), extent=(-0.6, 7.5, -5.5, 17), bins="log", cmap=grey, mincnt=1, linewidths=0,
                  rasterized=True)
    sc = ax.scatter(m["bp_rp0"], m["MG"], c=m["logp"], cmap="plasma", vmin=2.0, vmax=2.8, s=6, lw=0, alpha=0.85, rasterized=True)
    ax.set_xlim(-0.6, 7.5)
    ax.set_ylim(16.5, -5.5)
    ax.set_xlabel(r"$G_{BP} - G_{RP}$ (mag)")
    ax.set_ylabel(r"$M_G$ (mag)")
    ax.set_title("Mira variables in the Gaia HR diagram", fontsize=13, fontweight="bold", loc="left")
    cb = fig.colorbar(sc, ax=ax, fraction=0.046, pad=0.02, label="Mira log P (days)")
    ax.text(0.3, 11.8, f"stars within 200 pc\n(Gaia DR3, {len(n):,})", fontsize=9, color=INK_2)
    ax.text(4.6, -4.6, f"Miras (|b| > {B_MIN:g}°, {len(m):,})", fontsize=9, color=INK_2)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/mira_location_in_gaia_colour_absolute_magnitude_diagram_with_nearby_stars")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["fetch", "plot"])
    {"fetch": fetch, "plot": plot}[ap.parse_args().stage]()


if __name__ == "__main__":
    main()
