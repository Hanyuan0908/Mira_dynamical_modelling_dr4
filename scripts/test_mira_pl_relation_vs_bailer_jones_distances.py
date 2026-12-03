"""Verify the Mira PL distances against Bailer-Jones et al. (2021) Gaia EDR3 geometric distances (user, 2026-12-03).

Caveat, stated up front: the BJ geometric distances are not zero-point free. They are posteriors from EDR3 parallaxes AFTER the
Lindegren et al. (2021) zero-point correction (which is extrapolated for nu_eff < 1.24 um^-1, i.e. most Miras), with a
direction-dependent Galaxy-model prior that dominates when the parallax is weak. So only stars whose BJ distance is
parallax-dominated are compared, selected on the PREDICTED parallax/error (1/d_PL over the EDR3 parallax error) > 5 or > 10 and
RUWE < 1.4. (A cut on the observed parallax S/N or BJ posterior width is biased: kept for reference.)

  fetch    upload the final catalogue's source_ids (Gaia DR3 = EDR3 ids) to the Gaia archive (logged in from ~/.gaia_credentials,
           never printed) and join external.gaiaedr3_distance (r_med/lo/hi_geo, r_med/lo/hi_photogeo, flag) and gaiaedr3.gaia_source
           (parallax, parallax_error, ruwe, nu_eff_used_in_astrometry, pseudocolour, astrometric_params_solved, phot_g_mean_mag,
           ecl_lat). -> data/gaia_edr3_bailer_jones_distances_for_dr4_miras.csv
  compare  ln(d_PL / r_med_geo) by log P (and by distance) for the Sanders (2023) MW relation (adopted) and the LMC relation, with the
           selections above; same for the photogeometric distances. Galactic 6D sample of
           data/gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv.
Figure: figures/gaia_dr4_lpv/mira_pl_distance_vs_bailer_jones_edr3_by_period.png
Run: python scripts/test_mira_pl_relation_vs_bailer_jones_distances.py fetch | compare
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import DATA_DIR, ACCENT, INK_2, BLUE_RAMP, set_style, savefig

CAT = DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv"
OUT = DATA_DIR / "gaia_edr3_bailer_jones_distances_for_dr4_miras.csv"
CRED = Path.home() / ".gaia_credentials"
LMC_REL = dict(a=-7.53, b=-4.05, c=-6.99)
LP_EDGES = [1.9, 2.2, 2.3, 2.4, 2.45, 2.5, 2.55, 2.6, 2.7, 3.1]

QUERY = """
SELECT m.source_id, d.r_med_geo, d.r_lo_geo, d.r_hi_geo, d.r_med_photogeo, d.r_lo_photogeo, d.r_hi_photogeo, d.flag AS bj_flag,
  g.parallax AS edr3_parallax, g.parallax_error AS edr3_parallax_error, g.ruwe AS edr3_ruwe, g.nu_eff_used_in_astrometry AS edr3_nu_eff,
  g.pseudocolour AS edr3_pseudocolour, g.astrometric_params_solved AS edr3_params_solved, g.phot_g_mean_mag AS edr3_g, g.ecl_lat AS edr3_ecl_lat
FROM tap_upload.miras AS m
LEFT OUTER JOIN external.gaiaedr3_distance AS d ON d.source_id = m.source_id
LEFT OUTER JOIN gaiaedr3.gaia_source AS g ON g.source_id = m.source_id
"""


def fetch():
    from astropy.table import Table
    from astroquery.gaia import Gaia
    ids = pd.read_csv(CAT, usecols=["source_id"])["source_id"].astype(np.int64).unique()
    tmp = DATA_DIR / "tmp_mira_source_ids_upload.xml"
    Table({"source_id": ids}).write(tmp, format="votable", overwrite=True)
    Gaia.login(credentials_file=str(CRED))
    try:
        job = Gaia.launch_job_async(QUERY, upload_resource=str(tmp), upload_table_name="miras", verbose=False)
        r = job.get_results().to_pandas()
    finally:
        Gaia.logout()
        tmp.unlink(missing_ok=True)
    r.to_csv(OUT, index=False)
    print(f"uploaded {len(ids):,} ids; got {len(r):,} rows; with BJ geo {r['r_med_geo'].notna().sum():,}; with EDR3 parallax "
          f"{r['edr3_parallax'].notna().sum():,} -> {OUT}")


def mag(r, lp):
    return np.where(lp <= 2.6, r["a"] + r["b"] * (lp - 2.3), r["a"] + 0.3 * r["b"] + r["c"] * (lp - 2.6))


def compare():
    c = pd.read_csv(CAT, low_memory=False)
    c = c[c["in_galactic_6d_sample"]]
    b = pd.read_csv(OUT)
    s = c.merge(b, on="source_id", how="inner")
    s["d_lmc"] = 10 ** ((s["W_KJK"] - mag(LMC_REL, s["logp"])) / 5 - 2)
    s["r_geo"] = s["r_med_geo"] / 1000.0
    s["r_pgeo"] = s["r_med_photogeo"] / 1000.0
    s["frac_geo"] = (s["r_hi_geo"] - s["r_lo_geo"]) / (2 * s["r_med_geo"])
    s["poe"] = s["edr3_parallax"] / s["edr3_parallax_error"]
    print(f"Galactic 6D Miras with a BJ geometric distance: {s['r_geo'].notna().sum():,} of {len(s):,}; EDR3 nu_eff percentiles 5/50/95: "
          f"{np.nanpercentile(s['edr3_nu_eff'], [5, 50, 95]).round(3)} (L21 calibrated for 1.24-1.72)")
    # selection on the PREDICTED parallax/error (1/d_PL from the adopted MW relation over the EDR3 parallax error), not on the observed
    # parallax: a cut on the observed parallax S/N or the BJ posterior width keeps stars whose parallax scattered high (BJ distance too
    # small), which biases ln(d_PL / r_BJ) positive (first run: +0.07 at log P 2.05 rising to +0.95 at 2.65).
    s["poe_pred"] = (1 / s["d_kpc"]) / s["edr3_parallax_error"]
    sels = {"predicted poe > 5": (s["poe_pred"] > 5) & (s["edr3_ruwe"] < 1.4),
            "predicted poe > 10": (s["poe_pred"] > 10) & (s["edr3_ruwe"] < 1.4),
            "observed poe > 5, BJ frac < 0.15 (biased; first run)": (s["poe"] > 5) & (s["frac_geo"] < 0.15) & (s["edr3_ruwe"] < 1.4)}
    bins = pd.cut(s["logp"], LP_EDGES)
    res = {}
    for sl, m in sels.items():
        q = s[m]
        print(f"\n=== {sl}: N {len(q):,}; median r_geo {np.median(q['r_geo']):.2f} kpc (16-84% {np.percentile(q['r_geo'], [16, 84]).round(2)}); "
              f"median d_PL(MW) {np.median(q['d_kpc']):.2f}")
        for lab, col in [("MW relation (adopted)", "d_kpc"), ("LMC relation", "d_lmc")]:
            for ref, rc in [("geo", "r_geo"), ("photogeo", "r_pgeo")]:
                dl = np.log(q[col] / q[rc]).dropna()
                rows = []
                for bb, g in dl.groupby(bins[m].loc[dl.index], observed=True):
                    if len(g) >= 20:
                        rows.append((bb.mid, np.median(g), 1.2533 * 1.4826 * np.median(np.abs(g - np.median(g))) / np.sqrt(len(g)), len(g)))
                res[(sl, lab, ref)] = np.array(rows)
                print(f"  {lab} vs BJ {ref}: overall median ln(d_PL / r) {np.median(dl):+.3f} (robust sd {1.4826 * np.median(np.abs(dl - np.median(dl))):.3f}); "
                      "by log P: " + "; ".join(f"{r_[0]:.3f}: {r_[1]:+.3f} +- {r_[2]:.3f} [{int(r_[3])}]" for r_ in rows))
        dl = np.log(q["d_kpc"] / q["r_geo"])
        print("  MW relation vs BJ geo by BJ distance: " + "; ".join(
            f"{lo}-{hi} kpc: {np.median(dl[(q['r_geo'] >= lo) & (q['r_geo'] < hi)]):+.3f} [{int(((q['r_geo'] >= lo) & (q['r_geo'] < hi)).sum())}]"
            for lo, hi in [(0, 1), (1, 2), (2, 3), (3, 5)] if ((q['r_geo'] >= lo) & (q['r_geo'] < hi)).sum() >= 20))
        lo_p, hi_p = q["logp"] < 2.45, q["logp"] >= 2.45
        print(f"  short (log P < 2.45) median r_geo {np.median(q.loc[lo_p, 'r_geo']):.2f} kpc, long {np.median(q.loc[hi_p, 'r_geo']):.2f} kpc; "
              f"nu_eff short {np.nanmedian(q.loc[lo_p, 'edr3_nu_eff']):.3f}, long {np.nanmedian(q.loc[hi_p, 'edr3_nu_eff']):.3f}")

    set_style()
    fig, axs = plt.subplots(1, 3, figsize=(21, 5.8), sharey=True)
    for ax, sl in zip(axs, sels):
        for lab, col, mk in [("MW relation (adopted)", ACCENT, "o"), ("LMC relation", BLUE_RAMP[5], "s")]:
            for ref, ls in [("geo", "-"), ("photogeo", ":")]:
                r = res[(sl, lab, ref)]
                ax.errorbar(r[:, 0] + (0.005 if ref == "photogeo" else 0), r[:, 1], yerr=r[:, 2], color=col, marker=mk, ls=ls, capsize=2, ms=5,
                            label=f"{lab} vs BJ {ref}", mfc="white" if ref == "photogeo" else col)
        ax.axhline(0, color=INK_2, lw=0.6)
        ax.set_xlabel("log P (days)")
        ax.set_title(f"EDR3 {sl}, RUWE < 1.4 (N {int(sels[sl].sum()):,})", loc="left", fontsize=10)
        ax.legend(fontsize=7)
    axs[0].set_ylabel("median ln(d_PL / d_Bailer-Jones) (positive: PL too far)")
    fig.text(0.01, 0.0, "Bailer-Jones et al. (2021) distances: EDR3 parallaxes after the Lindegren+2021 zero-point correction (extrapolated for Miras' "
             "nu_eff < 1.24), with a Galaxy prior; only parallax-dominated stars are used.", fontsize=8, color=INK_2)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    savefig(fig, "gaia_dr4_lpv/mira_pl_distance_vs_bailer_jones_edr3_by_period")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["fetch", "compare"])
    a = ap.parse_args()
    {"fetch": fetch, "compare": compare}[a.stage]()


if __name__ == "__main__":
    main()
