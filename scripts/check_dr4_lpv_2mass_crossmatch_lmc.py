"""Check the Gaia DR4 LPV x 2MASS cross-match (scripts/fetch_dr4_lpv_2mass.py) on the LMC, and show the period vs
J, H, Ks planes.

Reads the merged <catalogue dir>/gaiadr4_lpv_2mass_psc.fits if it exists, otherwise the finished chunk CSVs (nearest
DR3 neighbour kept per DR4 source, as in the merge). LMC region, positions and the dominant period are as in
plot_dr4_lpv_lmc_period_magnitude.py (HEALPix-12 position from source_id, r < 8 deg of (80.89, -69.76); dominant =
fundamental with the largest G amplitude).

Prints: match fractions (all LPVs, LPVs with a period), DR4->DR3 and Gaia->2MASS separations, ph_qual per band,
shared 2MASS sources. Figure figures/gaia_dr4_lpv/lmc_lpv_period_vs_2mass_J_H_Ks.png: dominant period vs J, H, Ks
(photometric quality A-C in that band), 2D histograms.

Run: python scripts/check_dr4_lpv_2mass_crossmatch_lmc.py
"""
import glob
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from astropy.io import fits
from astropy.table import Table

from common import CMAP_SEQ, INK_2, set_style, savefig
from plot_dr4_lpv_lmc_period_magnitude import DR4_LPV_FILE, healpix12_position, gnomonic
from fetch_dr4_lpv_2mass import MERGED, OUT_DIR, chunk_edges


def load_xmatch():
    if MERGED.exists():
        print(f"reading {MERGED}")
        return Table.read(MERGED).to_pandas(), True
    files = sorted(f[:-5] for f in glob.glob(str(OUT_DIR / "chunk_*.csv.done")))
    print(f"merged file not there yet: reading {len(files)} finished chunks")
    df = pd.concat([pd.read_csv(f, dtype={"ph_qual": str, "tmass_designation": str}) for f in files], ignore_index=True)
    df["n_dr3_neighbours_with_2mass"] = df.groupby("source_id")["dr3_source_id"].transform("size")
    df = df.sort_values(["source_id", "dr3_angular_distance_mas"]).drop_duplicates("source_id", keep="first")
    df["n_dr4_sharing_tmass"] = df.groupby("tmass_designation")["source_id"].transform("size")
    return df, False


def load_lmc_2mass(radius=8.0):
    """LMC LPVs (r < radius deg) joined to the 2MASS cross-match: one row per LPV, with has_model, model G, the dominant
    period and its G semi-amplitude amp_g_dom (largest model_g_amplitude among the fundamentals), model BP-RP,
    chemical_type ('' = unclassified), and the 2MASS columns
    (NaN where unmatched). Returns (DataFrame, LMC-complete flag)."""
    xm, complete = load_xmatch()
    # 19-digit ids: keep them integer (nullable) so the left join below cannot turn them into lossy float64
    xm["dr3_source_id"] = xm["dr3_source_id"].astype("Int64")
    if not complete:   # the LMC is complete once every chunk holding an LMC LPV is done
        _, _, _, n_lmc = chunk_edges()
        lmc_chunks = [k for k in range(len(n_lmc)) if n_lmc[k] > 0]
        complete = all((OUT_DIR / f"chunk_{k:02d}.csv.done").exists() for k in lmc_chunks)
        print(f"LMC chunks {lmc_chunks}: {'all done' if complete else 'not all done'}")
    for c in ["ph_qual", "tmass_designation"]:
        if xm[c].dtype == object:
            xm[c] = xm[c].map(lambda v: v.decode() if isinstance(v, bytes) else v)

    with fits.open(DR4_LPV_FILE, memmap=True) as h:
        d = h[1].data
        sid = np.asarray(d["source_id"])
        ra, dec = healpix12_position(sid)
        _, _, sep = gnomonic(ra, dec, 80.89, -69.76)
        sel = np.flatnonzero(sep < radius)
        nf = np.asarray(d["model_phot_num_frequencies"][sel])
        fr = np.asarray(d["model_phot_frequency"][sel])[:, 0::2]
        amp = np.asarray(d["model_g_amplitude"][sel])[:, 0::2]
        g = np.asarray(d["model_g_mean_mag"][sel]).astype(float)
        bp = np.asarray(d["model_bp_mean_mag"][sel]).astype(np.float64)
        rp = np.asarray(d["model_rp_mean_mag"][sel]).astype(np.float64)
        chem = np.asarray(d["chemical_type"][sel]).astype(str)
    lmc = pd.DataFrame({"source_id": sid[sel].astype(np.int64), "has_model": nf > 0, "g": g.astype(np.float64)})
    am = np.where(np.isfinite(fr) & np.isfinite(amp), amp, -np.inf)
    idom = np.argmax(am, axis=1)
    lmc["period"] = (1.0 / fr[np.arange(len(fr)), idom]).astype(np.float64)
    lmc["amp_g_dom"] = amp[np.arange(len(fr)), idom].astype(np.float64)
    lmc["model_bp_rp"] = bp - rp
    for j in range(3):   # every fundamental (indices 0, 2, 4 of the model arrays), in catalogue order
        lmc[f"p_fund{j}"] = (1.0 / fr[:, j]).astype(np.float64)
        lmc[f"amp_fund{j}"] = amp[:, j].astype(np.float64)
    lmc["chemical_type"] = chem
    return lmc.merge(xm, on="source_id", how="left"), complete


def main():
    m, complete = load_lmc_2mass()
    has = m["tmass_designation"].notna()
    print(f"LMC r < 8 deg: {len(m):,} LPVs; with a 2MASS best neighbour {has.sum():,} ({100 * has.mean():.1f}%)"
          f"{'' if complete else '  [LMC chunks not all fetched yet]'}")
    hm = m["has_model"]
    print(f"  with a period: {hm.sum():,}; of these with 2MASS {(has & hm).sum():,} ({100 * (has & hm).sum() / hm.sum():.1f}%)")
    print(f"  without a period: {(~hm).sum():,}; with 2MASS {(has & ~hm).sum():,} ({100 * (has & ~hm).sum() / (~hm).sum():.1f}%)")
    mm = m[has]
    print(f"  DR4->DR3 separation (mas) percentiles 50/90/99/max: "
          f"{np.round(np.percentile(mm['dr3_angular_distance_mas'], [50, 90, 99, 100]), 1)}")
    print(f"  DR3 probable_match true: {mm['dr3_probable_match'].astype(str).str.lower().eq('true').sum():,} of {len(mm):,}")
    print(f"  Gaia->2MASS separation (arcsec) percentiles 50/90/99/max: "
          f"{np.round(np.percentile(mm['tmass_angular_distance'], [50, 90, 99, 100]), 3)}")
    print(f"  PSC photometry present: {mm['ph_qual'].notna().sum():,}")
    print(f"  2MASS source shared by >1 DR4 LPV: {(mm['n_dr4_sharing_tmass'] > 1).sum():,}; "
          f">1 DR3 neighbour with a 2MASS match: {(mm['n_dr3_neighbours_with_2mass'] > 1).sum():,}")
    q = mm["ph_qual"].dropna()
    for i, b in enumerate("JHK"):
        vc = q.str[i].value_counts()
        print(f"  ph_qual {b}: " + ", ".join(f"{k} {vc.get(k, 0):,}" for k in "ABCDEFUX"))

    # figure: dominant period vs J, H, Ks (quality A-C in that band), stars with a period and 2MASS
    p = mm[mm["has_model"]]
    set_style()
    fig, axs = plt.subplots(1, 3, figsize=(15.5, 5.0), sharey=False)
    xb = np.arange(1.5, 3.36, 0.01)
    for i, (ax, col, lab) in enumerate(zip(axs, ["j_m", "h_m", "ks_m"], ["J", "H", r"K_\mathrm{s}"])):
        good = p["ph_qual"].fillna("XXX").str[i].isin(list("ABC")) & np.isfinite(p[col])
        x, y = np.log10(p.loc[good, "period"]), p.loc[good, col]
        yb = np.arange(8.0, 17.01, 0.04)
        hh, _, _ = np.histogram2d(x, y, bins=[xb, yb])
        im = ax.pcolormesh(xb, yb, np.ma.masked_equal(hh.T, 0), cmap=CMAP_SEQ, norm=LogNorm(vmin=1, vmax=hh.max()),
                           rasterized=True)
        ax.set_xlim(xb[0], xb[-1])
        ax.set_ylim(yb[-1], yb[0])
        ax.set_xlabel(r"$\log_{10}(P\,/\,\mathrm{d})$, dominant period")
        ax.set_ylabel(f"2MASS ${lab}$ (single epoch, mag)")
        n_out = int(np.sum((x < xb[0]) | (x > xb[-1]) | (y < yb[0]) | (y > yb[-1])))
        ax.set_title(f"({'abc'[i]}) LMC LPVs with a period and 2MASS ${lab}$ quality A–C\n"
                     f"N = {good.sum():,}  ({n_out:,} outside the plotted range)", loc="left")
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03, label="stars per bin (0.01 dex × 0.04 mag)")
        print(f"  panel {lab}: N {good.sum():,}, outside range {n_out}")
    fig.text(0.01, -0.02, f"r < 8° of (80.89°, −69.76°); 2MASS via gaiadr4.dr3_neighbourhood → "
             f"gaiadr3.tmass_psc_xsc_best_neighbour{'' if complete else ' (partial fetch)'}", fontsize=8, color=INK_2)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/lmc_lpv_period_vs_2mass_J_H_Ks")


if __name__ == "__main__":
    main()
