"""The two map inputs with the DR4-readmitted Mira candidates added (the "new sample": the Mira YSO cut by the Gaia DR4 classifier instead of
DR3 best_class_score > 0.8; data/gaia_dr4_mira_candidates_readmitted_by_dr4_classifier_README.md).

Asked by the user (2026-12-16): "Update the density and kinematic map plots with our new sample
data/gaia_dr4_mira_candidates_readmitted_by_dr4_classifier_README.md."
Every readmitted star is treated exactly as the catalogue treats its own stars:
  period_used = DR4 dominant fundamental, else the DR4 LPV velocity release's period, else DR3 (make_final_mira_6d_catalogue.py; the
    readmitted table skipped the release step; the stars affected are counted);
  W = Ks - 0.686 (J - Ks), M_W of REL["lmc686"], dm_err as the catalogue (2MASS A-C) -> the 6D catalogue rows;
  positions also for every MEASURED 2MASS J and Ks (A-F; never U / X), as make_mira_selection_positions_with_and_without_rv.py;
  lmc_aperture = 270 < l < 290, -42 < b < -22 and not parallax / error > 5 (mira_lc dr4_target_list.py; the release's flag where the star is
    in the release, the rule with DR4 parallaxes otherwise; agreement printed); gc = listed in mira_lc gc_mira_rv/gc_mira_reference.csv;
  6D with observe.to_galactocentric (the catalogue frame, R0 8.122) for reliable velocities (release flag 0);
  in_galactic_6d_sample = 6D & not LMC aperture & not GC & d < 30 kpc; in_galactic_5d_sample (A-C) and in_distribution_figure_sample (A-F)
    the same spatial cuts with or without a velocity.
Stars already in the files (DR3 or DR4 id) are dropped; the original rows are copied unchanged (asserted).
Out (data/, not in git):
  data/gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation_plus_dr4_readmitted.csv (catalogue + readmitted rows, dr4_readmitted)
  data/gaia_dr4_orich_mira_selection_positions_with_and_without_rv_lmc_wesenheit0686_relation_plus_dr4_readmitted.csv
Run: python make_dr4_mira_samples_plus_dr4_readmitted.py
"""
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

from check_rv_coverage_of_dr4_readmitted_mira_candidates import LPV_V2
from common import DATA_DIR
from make_final_mira_6d_catalogue import REL, mag, sigma_dm
from observe import to_galactocentric

READ = DATA_DIR / "gaia_dr4_mira_candidates_readmitted_by_dr4_classifier.csv"
CAT6D = DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation.csv"
POS = DATA_DIR / "gaia_dr4_orich_mira_selection_positions_with_and_without_rv_lmc_wesenheit0686_relation.csv"
GC = Path.home() / "Library/CloudStorage/Dropbox/python_script/mira_lc/data/gc_mira_rv/gc_mira_reference.csv"
SFX = "_plus_dr4_readmitted"
OUT6D = CAT6D.with_name(CAT6D.stem + SFX + ".csv")
OUTPOS = POS.with_name(POS.stem + SFX + ".csv")


def readmitted():
    r = pd.read_csv(READ, low_memory=False, dtype={"dr3_source_id": np.int64, "dr4_source_id": np.int64})
    rel = pd.read_csv(LPV_V2, usecols=["source_id", "period", "lmc_aperture"], low_memory=False)
    rel["source_id"] = rel["source_id"].astype(np.int64)
    r = r.merge(rel.rename(columns={"source_id": "dr4_source_id", "period": "period_release", "lmc_aperture": "lmc_release"}),
                on="dr4_source_id", how="left", validate="one_to_one")
    # period: as the catalogue
    p_new = np.where(np.isfinite(r.period_dr4_dominant), r.period_dr4_dominant,
                     np.where(np.isfinite(r.period_release), r.period_release, r.period_dr3))
    r["period_used_src"] = np.where(np.isfinite(r.period_dr4_dominant), "dr4_dominant", np.where(np.isfinite(r.period_release), "release", "dr3"))
    chg = ~np.isclose(p_new, r.period_used.values, rtol=1e-9, equal_nan=True)
    print(f"readmitted {len(r):,}: period source {pd.Series(r.period_used_src).value_counts().to_dict()}; period_used changed by the release "
          f"step for {int(chg.sum())} (of them with a reliable velocity: {int((chg & r.reliable_v0.astype(bool).values).sum())})")
    r["period_used"] = p_new
    r["logp"] = np.log10(r.period_used)
    rl = REL["lmc686"]
    q = r.ph_qual.fillna("XXX").astype(str)
    ac = (q.str[0].isin(list("ABC")) & q.str[2].isin(list("ABC")) & np.isfinite(r.j_m) & np.isfinite(r.ks_m)).values
    meas = (~q.str[0].isin(["U", "X"]) & ~q.str[2].isin(["U", "X"]) & np.isfinite(r.j_m) & np.isfinite(r.ks_m)).values
    W = np.where(meas, r.ks_m - rl["e"] * (r.j_m - r.ks_m), np.nan)
    dm_all = W - mag(rl, r.logp.values)
    r["tmass_quality_ac"] = ac
    r["d_kpc_all"] = 10 ** (dm_all / 5 - 2)                                    # A-F, positions only
    r["dm"] = np.where(ac, dm_all, np.nan)                                     # A-C, the catalogue's distances
    r["dm_err"] = np.where(ac, np.sqrt(sigma_dm(rl, r.logp.values) ** 2 + ((1 + rl["e"]) * r.ks_msigcom.fillna(0.03)) ** 2
                                       + (rl["e"] * r.j_msigcom.fillna(0.03)) ** 2), np.nan)
    r["d_kpc"] = 10 ** (r.dm / 5 - 2)
    r["d_err_kpc"] = r.d_kpc * np.log(10) / 5 * r.dm_err
    # LMC aperture and GC membership
    rule = (r.l.between(270, 290) & r.b.between(-42, -22) & ~(r.parallax / r.parallax_error > 5)).values
    inrel = r.lmc_release.notna().values
    relflag = r.lmc_release.astype(str).str.lower().eq("true").values
    print(f"LMC aperture: release flag for {inrel.sum():,} (rule with DR4 parallaxes agrees for {int((rule[inrel] == relflag[inrel]).sum()):,}); "
          f"rule for {(~inrel).sum():,}")
    r["lmc_aperture"] = np.where(inrel, relflag, rule)
    gcl = pd.read_csv(GC, usecols=["source_id", "cluster_name"])
    r["gc_cluster"] = r.dr3_source_id.map(gcl.set_index("source_id").cluster_name)
    print(f"LMC aperture {int(r.lmc_aperture.sum()):,}; GC members {int(r.gc_cluster.notna().sum())}")
    # 6D (reliable velocities, A-C distances)
    g = SkyCoord(ra=r.ra.values * u.deg, dec=r.dec.values * u.deg, pm_ra_cosdec=r.pmra.values * u.mas / u.yr,
                 pm_dec=r.pmdec.values * u.mas / u.yr).galactic
    r["pml"], r["pmb"] = g.pm_l_cosb.to_value(u.mas / u.yr), g.pm_b.to_value(u.mas / u.yr)
    has = (np.isfinite(r.d_kpc) & np.isfinite(r.pml) & r.reliable_v0.astype(bool) & np.isfinite(r.v0)).values
    for k in ["x", "y", "z", "vx", "vy", "vz", "R", "phi", "phi_deg", "vR", "vphi"]:
        r[k] = np.nan
    x, y, z, vx, vy, vz = to_galactocentric(r.l.values[has], r.b.values[has], r.d_kpc.values[has], r.pml.values[has], r.pmb.values[has],
                                            r.v0.values[has])
    R = np.hypot(x, y)
    r.loc[has, ["x", "y", "z", "vx", "vy", "vz", "R"]] = np.column_stack([x, y, z, vx, vy, vz, R])
    r.loc[has, "vR"] = (x * vx + y * vy) / R
    r.loc[has, "vphi"] = -(x * vy - y * vx) / R
    r.loc[has, "phi"] = np.arctan2(y, x)
    r.loc[has, "phi_deg"] = np.degrees(np.arctan2(y, x))
    gal = ~r.lmc_aperture.astype(bool).values & r.gc_cluster.isna().values
    r["has_6d"] = has
    r["in_galactic_6d_sample"] = has & gal & (r.d_kpc.values < 30)
    return r, gal


def main():
    r = pd.read_csv(READ, usecols=["dr3_source_id", "in_galactic_6d_sample", "x", "vR"], dtype={"dr3_source_id": np.int64})
    tab6 = r.set_index("dr3_source_id")
    r, gal = readmitted()
    t6 = tab6.reindex(r.dr3_source_id)
    d6 = r.in_galactic_6d_sample.values != t6.in_galactic_6d_sample.values.astype(bool)
    both = r.in_galactic_6d_sample.values & t6.in_galactic_6d_sample.values.astype(bool)
    print(f"in_galactic_6d_sample: here {int(r.in_galactic_6d_sample.sum()):,}, table {int(t6.in_galactic_6d_sample.sum()):,}, differ {int(d6.sum())}; "
          f"common stars max |x - table| {np.nanmax(np.abs(r.x.values[both] - t6.x.values[both])):.1e} kpc, "
          f"max |v_R - table| {np.nanmax(np.abs(r.vR.values[both] - t6.vR.values[both])):.1e} km/s")

    # 1. the 6D catalogue + readmitted rows
    c = pd.read_csv(CAT6D, low_memory=False)
    c_src, c_dr4 = set(c.source_id.astype(np.int64)), set(c.source_id_dr4.dropna().astype(np.int64))
    dup = r.dr3_source_id.isin(c_src).values | r.dr4_source_id.isin(c_dr4).values
    add = r[~dup].copy()
    print(f"6D catalogue {len(c):,} rows ({int(c.in_galactic_6d_sample.sum()):,} in the Galactic 6D sample); readmitted already in it "
          f"(DR3 or DR4 id): {int(dup.sum())} (of them in the readmitted 6D sample {int((dup & r.in_galactic_6d_sample.values).sum())})")
    m = {"dr3_source_id": "source_id", "dr4_source_id": "source_id_dr4", "period_dr3": "period", "amp_g_dom_dr4": "amp_g_dom",
         "period_dr4_dominant": "period_dr4"}                     # 'reliable' is the release's own column in both files
    add = add.rename(columns=m)
    assert add.columns.is_unique
    keep = [k for k in c.columns if k in add.columns]
    new = add[keep].copy()
    new["dr4_readmitted"] = True
    c["dr4_readmitted"] = False
    out6 = pd.concat([c, new], ignore_index=True)
    # original rows unchanged in value (concat with rows lacking some columns turns int / bool columns into float / object)
    pd.testing.assert_frame_equal(out6.iloc[:len(c)][c.columns].reset_index(drop=True), c, check_dtype=False)
    out6.to_csv(OUT6D, index=False)
    n6 = int(out6.in_galactic_6d_sample.astype(bool).sum())
    print(f"-> {OUT6D.name}: {len(out6):,} rows; Galactic 6D sample {int(c.in_galactic_6d_sample.sum()):,} + "
          f"{int(new.in_galactic_6d_sample.sum()):,} = {n6:,}; columns missing for the new rows (left empty): "
          f"{len([k for k in c.columns if k not in add.columns])}")

    # 2. the positions file (density figure) + readmitted rows
    p = pd.read_csv(POS, low_memory=False)
    p_src, p_dr4 = set(p.source_id.astype(np.int64)), set(p.source_id_dr4.dropna().astype(np.int64))
    dupp = r.dr3_source_id.isin(p_src).values | r.dr4_source_id.isin(p_dr4).values
    a = r[~dupp].copy()
    gal_a = gal[~dupp]
    hasp = np.isfinite(a.d_kpc_all).values
    for k in ["x", "y", "z"]:
        a[k] = np.nan
    n = int(hasp.sum())
    x, y, z, _, _, _ = to_galactocentric(a.l.values[hasp], a.b.values[hasp], a.d_kpc_all.values[hasp], np.zeros(n), np.zeros(n), np.zeros(n))
    a.loc[hasp, ["x", "y", "z"]] = np.column_stack([x, y, z])
    six = set(out6.loc[out6.in_galactic_6d_sample.astype(bool) & out6.dr4_readmitted, "source_id"].astype(np.int64))
    pa = pd.DataFrame({
        "source_id": a.dr3_source_id.values, "source_id_dr4": a.dr4_source_id.values, "ra": a.ra.values, "dec": a.dec.values,
        "l": a.l.values, "b": a.b.values, "C_or_O": np.where(a.xp_class.values == 0, "O", "?"), "selection": "dr4_readmitted",
        "period_used": a.period_used.values, "period_used_src": a.period_used_src.values, "logp": a.logp.values,
        "amplitude": a.amplitude_dr3.values, "j_m": a.j_m.values, "ks_m": a.ks_m.values, "ph_qual": a.ph_qual.values,
        "tmass_quality_ac": a.tmass_quality_ac.values, "d_kpc": a.d_kpc_all.values, "x": a.x.values, "y": a.y.values, "z": a.z.values,
        "rv_status": np.where(~a.in_lpv_vlos_release.astype(bool).values, "not_measured",
                              np.where(a.reliable_v0.astype(bool).values, "reliable", "unreliable")),
        "in_galactic_6d_sample": a.dr3_source_id.isin(six).values,
        "in_galactic_5d_sample": hasp & a.tmass_quality_ac.values & gal_a & (a.d_kpc_all.values < 30) & (a.xp_class.values == 0),
        "in_distribution_figure_sample": hasp & gal_a & (a.d_kpc_all.values < 30)})
    pa["dr4_readmitted"] = True
    p["dr4_readmitted"] = False
    outp = pd.concat([p, pa[[k for k in pa.columns if k in p.columns]]], ignore_index=True)
    pd.testing.assert_frame_equal(outp.iloc[:len(p)][p.columns].reset_index(drop=True), p, check_dtype=False)
    outp.to_csv(OUTPOS, index=False)
    print(f"positions file {len(p):,} rows; readmitted already in it {int(dupp.sum())}; added {len(pa):,}: with a distance {n:,} (2MASS A-C "
          f"{int((hasp & a.tmass_quality_ac.values).sum()):,}); distribution-figure sample {int(p.in_distribution_figure_sample.sum()):,} + "
          f"{int(pa.in_distribution_figure_sample.sum()):,} = {int(outp.in_distribution_figure_sample.astype(bool).sum()):,}; 5D "
          f"{int(p.in_galactic_5d_sample.sum()):,} + {int(pa.in_galactic_5d_sample.sum()):,}; 6D flag {int(outp.in_galactic_6d_sample.astype(bool).sum()):,}")
    print(f"-> {OUTPOS.name}")


if __name__ == "__main__":
    main()
