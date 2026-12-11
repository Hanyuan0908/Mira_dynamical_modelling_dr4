"""Positions (5D: sky + PL distance) for EVERY selected O-rich Mira, with or without a radial velocity (user, 2026-12-11: "Include those that
doesn't have RV", for the sample-distribution figure; Zhang et al. 2024's x-y map used all 55,586 of their O-rich Miras, no RV needed).

Stars: the xp035 Mira targets with Sanders & Matsunaga (2023) XP class O (mira_lc data/dr4_prep/targets.csv, C_or_O == "O": 65,548), plus
the stars of the Galactic 6D sample that are not XP class O (51), so every analysed star is included.
Distances exactly as the final catalogue (make_final_mira_6d_catalogue.py, --relation lmc686): DR3 source_id -> DR4 LPV (2MASS cross-match,
nearest DR3 neighbour), period = DR4 dominant fundamental, else the RV release's period, else the DR3 period, W = Ks - 0.686 (J - Ks) with 2MASS J and Ks quality A-C,
M_W(log P) of REL["lmc686"], d = 10^(dm / 5 - 2). Positions with observe.to_galactocentric (same frame; velocities set to 0 and discarded).
Same spatial cuts as the Galactic 6D sample: not in the LMC aperture, not a globular-cluster member, d < 30 kpc -> in_galactic_5d_sample.
Flags: rv_status = reliable (release v2 flag 0) | unreliable (in the release, flag > 0) | not_measured (not in the release);
in_galactic_6d_sample (the analysis sample).
Output: data/gaia_dr4_orich_mira_selection_positions_with_and_without_rv_lmc_wesenheit0686_relation.csv
Run: python scripts/make_mira_selection_positions_with_and_without_rv.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

from common import DATA_DIR
from observe import to_galactocentric
from check_dr4_lpv_2mass_crossmatch_lmc import load_xmatch
from dr4_mira_6d_and_kinematic_maps_mira_lc_vlos import dr4_dominant_period
from make_final_mira_6d_catalogue import REL, mag, V2

TARGETS = Path.home() / "Library/CloudStorage/Dropbox/python_script/mira_lc/data/dr4_prep/targets.csv"
CAT6D = DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation.csv"
OUT = DATA_DIR / "gaia_dr4_orich_mira_selection_positions_with_and_without_rv_lmc_wesenheit0686_relation.csv"


def main():
    r = REL["lmc686"]
    t = pd.read_csv(TARGETS, usecols=["source_id", "ra", "dec", "l", "b", "period", "amplitude", "C_or_O", "lmc_aperture", "gc_cluster"],
                    low_memory=False)
    c6 = pd.read_csv(CAT6D, usecols=["source_id", "in_galactic_6d_sample", "d_kpc"], low_memory=False)
    six = set(c6.loc[c6["in_galactic_6d_sample"].astype(bool), "source_id"])
    s = t[(t["C_or_O"] == "O") | t["source_id"].isin(six)].copy()
    print(f"targets: {len(t):,}; XP class O {(t['C_or_O'] == 'O').sum():,}; + Galactic 6D stars not XP-O "
          f"{(s['C_or_O'] != 'O').sum():,} -> {len(s):,}")

    v = pd.read_csv(V2, usecols=["source_id", "flag", "period"])
    fl = v.set_index("source_id")["flag"]
    s["period_release"] = s["source_id"].map(v.set_index("source_id")["period"])
    s["rv_status"] = np.where(~s["source_id"].isin(fl.index), "not_measured",
                              np.where(s["source_id"].map(fl).eq(0), "reliable", "unreliable"))
    s["in_galactic_6d_sample"] = s["source_id"].isin(six)

    xm, _ = load_xmatch()
    xm = xm.dropna(subset=["dr3_source_id"]).copy()
    xm["dr3_source_id"] = xm["dr3_source_id"].astype(np.int64)
    xm["ph_qual"] = xm["ph_qual"].map(lambda q: q.decode() if isinstance(q, bytes) else q)
    xm = xm.sort_values("dr3_angular_distance_mas").drop_duplicates("dr3_source_id")
    xm["source_id_dr4"] = xm["source_id"].astype(np.int64).astype("Int64")
    s = s.merge(xm[["dr3_source_id", "source_id_dr4", "j_m", "j_msigcom", "ks_m", "ks_msigcom", "ph_qual"]].rename(columns={"dr3_source_id": "source_id"}),
                on="source_id", how="left")
    per = dr4_dominant_period(s["source_id_dr4"].dropna().astype(np.int64))
    per["source_id_dr4"] = per["source_id_dr4"].astype("Int64")
    s = s.merge(per, on="source_id_dr4", how="left")
    # as the catalogue: DR4 dominant fundamental, else the release's period (first version fell back to DR3 directly: 943 of the 6D stars
    # then had other periods than the catalogue), else the DR3 period (stars not in the release)
    s["period_used"] = np.where(np.isfinite(s["period_dr4"]), s["period_dr4"],
                                np.where(np.isfinite(s["period_release"]), s["period_release"], s["period"]))
    s["period_used_src"] = np.where(np.isfinite(s["period_dr4"]), "dr4_dominant", np.where(np.isfinite(s["period_release"]), "release", "dr3"))
    s["logp"] = np.log10(s["period_used"])
    q = s["ph_qual"].fillna("XXX").astype(str)
    jk_ok = (q.str[0].isin(list("ABC")) & q.str[2].isin(list("ABC")) & np.isfinite(s["j_m"]) & np.isfinite(s["ks_m"])).to_numpy()
    W = np.where(jk_ok, s["ks_m"] - r["e"] * (s["j_m"] - s["ks_m"]), np.nan)
    s["d_kpc"] = 10 ** ((W - mag(r, s["logp"].to_numpy())) / 5 - 2)
    has = np.isfinite(s["d_kpc"]).to_numpy()
    for col in ["x", "y", "z"]:
        s[col] = np.nan
    n = int(has.sum())
    x, y, z, _, _, _ = to_galactocentric(s.loc[has, "l"].to_numpy(), s.loc[has, "b"].to_numpy(), s.loc[has, "d_kpc"].to_numpy(),
                                         np.zeros(n), np.zeros(n), np.zeros(n))
    s.loc[has, ["x", "y", "z"]] = np.column_stack([x, y, z])
    lmc = s["lmc_aperture"].astype(str).str.lower().eq("true").to_numpy()
    gc = s["gc_cluster"].notna().to_numpy()
    s["in_galactic_5d_sample"] = has & ~lmc & ~gc & (s["d_kpc"] < 30).to_numpy()
    print(f"with a DR4 LPV id {s['source_id_dr4'].notna().sum():,}; DR4 period {np.isfinite(s['period_dr4']).sum():,}; 2MASS J, Ks A-C (distance) "
          f"{int(jk_ok.sum()):,}; LMC aperture {lmc.sum():,}; GC members {gc.sum():,}; Galactic 5D sample (d < 30 kpc) {int(s['in_galactic_5d_sample'].sum()):,}")
    g = s[s["in_galactic_5d_sample"]]
    print("Galactic 5D sample by RV status: " + ", ".join(f"{k} {v_:,}" for k, v_ in g["rv_status"].value_counts().items())
          + f"; in the Galactic 6D sample {int(g['in_galactic_6d_sample'].sum()):,} (of {len(six):,})")
    # check: the 6D stars' distances here equal the catalogue's
    chk = g[g["in_galactic_6d_sample"]].merge(c6[["source_id", "d_kpc"]], on="source_id", suffixes=("", "_cat"))
    rd = np.abs(chk["d_kpc"] - chk["d_kpc_cat"]) / chk["d_kpc_cat"]
    print(f"check, 6D stars: |d - d_catalogue| / d max {rd.max():.2e}, > 1e-6 for {(rd > 1e-6).sum()} ({len(chk):,} stars); "
          f"period source of the 5D sample: {g['period_used_src'].value_counts().to_dict()}")
    cols = ["source_id", "source_id_dr4", "ra", "dec", "l", "b", "C_or_O", "period_used", "period_used_src", "logp", "amplitude", "j_m", "ks_m", "ph_qual", "d_kpc",
            "x", "y", "z", "rv_status", "in_galactic_6d_sample", "in_galactic_5d_sample"]
    s[cols].to_csv(OUT, index=False)
    print(f"wrote {OUT} ({len(s):,} rows)")


if __name__ == "__main__":
    main()
