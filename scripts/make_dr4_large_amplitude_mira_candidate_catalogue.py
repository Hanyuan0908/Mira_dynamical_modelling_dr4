"""The Gaia DR4 Mira-candidate catalogue: every DR4 LPV with Delta G >= 0.3 mag (dominant-fundamental G semi-amplitude,
the Mira definition, user decision 2026-12-02), with 2MASS, the Gaia-2MASS O/C split, a ZS23 O-rich distance, DR4
astrometry and RV flags, and its overlap with the Mira samples in use:
  - the DR3 Mira catalogue (data/gaia_dr3_lpv_mira.csv), the parent of mira_lc's sample;
  - the mira_lc re-measured DR4 RV sample (snapshot dr4_mira_vlos_v0_<stamp>.csv; O-rich DR3 Miras with DR4 epoch RVS);
  - our 6D Mira table built from it (data/gaia_dr4_mira_6d_mira_lc_vlos_<stamp>.csv).

Selection and columns as select_galactic_field_orich_miras_gaia_2mass.py (load_large_amplitude, attach_2mass): positions
are DR4 astrometry where available, else HEALPix-12 centres; region = LMC (< 8 deg) / SMC (< 6 deg) / field (outside 12 deg
of the LMC and 6 deg of the SMC) / MC outskirts; Gaia-2MASS O-rich = Delta W < 0.8 with the Fourier-model BP, RP (the
field criterion; it fails in the plane, |b| < 3 deg); in_field_orich_candidates = in data/gaia_dr4_galactic_field_orich_mira_candidates.csv;
d_zs23_kpc = ZS23 O-rich W_KJK distance for every star with 2MASS J, Ks A-C (meaningful for O-rich Miras only).

Writes data/gaia_dr4_large_amplitude_mira_candidates_delta_g_0.3.csv.
Run: python scripts/make_dr4_large_amplitude_mira_candidate_catalogue.py [--vlos <snapshot csv>]
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from common import DATA_DIR, R0_KPC, Z_SUN_KPC
from select_galactic_field_orich_miras_gaia_2mass import (load_large_amplitude, attach_2mass, delta_w, read_dr4_columns, m_kjk_zs23,
                                                          FIELD_DW_MAX)
from dr4_mira_6d_and_kinematic_maps_mira_lc_vlos import VLOS_DEFAULT

OUT = DATA_DIR / "gaia_dr4_large_amplitude_mira_candidates_delta_g_0.3.csv"


def pct(a, b):
    return f"{a:,} ({100 * a / b:.1f}%)" if b else f"{a:,}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vlos", type=Path, default=VLOS_DEFAULT)
    a = ap.parse_args()
    stamp = a.vlos.stem.replace("dr4_mira_vlos_", "")

    df = load_large_amplitude(0.3)
    df, _, _ = attach_2mass(df)
    df["dr3_source_id"] = df["dr3_source_id"].astype("Int64")
    df["region"] = np.select([df["sep_lmc"] < 8, df["sep_smc"] < 6, (df["sep_lmc"] >= 12) & (df["sep_smc"] >= 6)],
                             ["LMC", "SMC", "field"], "MC_outskirts")
    df["dW"] = delta_w(df, df["model_bp"], df["model_rp"])
    df["gaia2mass_orich"] = df["jk_ok"] & np.isfinite(df["dW"]) & (df["dW"] < FIELD_DW_MAX)
    df["gaia2mass_class"] = np.where(~(df["jk_ok"] & np.isfinite(df["dW"])), "",
                                     np.where(df["dW"] < FIELD_DW_MAX, "O", np.where(df["dW"] > 1.7, "C_extreme", "C")))
    df["chemical_type"] = df["chemical_type"].str.strip()
    # ZS23 O-rich distance for everything with good 2MASS
    df["dm_zs23"] = np.where(df["jk_ok"], df["ks_m"] - 0.473 * (df["j_m"] - df["ks_m"]) - m_kjk_zs23(df["logp"]), np.nan)
    df["d_zs23_kpc"] = 10 ** (df["dm_zs23"] / 5 - 2)
    ids = df["source_id"].to_numpy(np.int64)
    ast = read_dr4_columns("gaiadr4_lpv_astrometry.fits", ids, ["ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "ruwe"])
    df = df.rename(columns={"ra": "ra_healpix", "dec": "dec_healpix"}).merge(ast, on="source_id", how="left")
    df["ra"] = np.where(np.isfinite(df["ra"]), df["ra"], df["ra_healpix"])
    df["dec"] = np.where(np.isfinite(df["dec"]), df["dec"], df["dec_healpix"])
    rv = read_dr4_columns("gaiadr4_lpv_rvs.fits", ids, ["radial_velocity_single", "radial_velocity_single_is_valid"])
    df = df.merge(rv, on="source_id", how="left")
    df["gaia_rv_valid"] = df["radial_velocity_single_is_valid"].astype(str).str.strip().str.lower().isin(["true", "1", "t"])
    lr, br = np.radians(df["l"]), np.radians(df["b"])
    df["x"] = df["d_zs23_kpc"] * np.cos(br) * np.cos(lr) - R0_KPC
    df["y"] = df["d_zs23_kpc"] * np.cos(br) * np.sin(lr)
    df["z"] = df["d_zs23_kpc"] * np.sin(br) + Z_SUN_KPC
    df["R"] = np.hypot(df["x"], df["y"])

    # membership flags
    cand = pd.read_csv(DATA_DIR / "gaia_dr4_galactic_field_orich_mira_candidates.csv", usecols=["source_id"])
    df["in_field_orich_candidates"] = df["source_id"].isin(cand["source_id"])
    dr3 = pd.read_csv(DATA_DIR / "gaia_dr3_lpv_mira.csv", usecols=["source_id"])["source_id"].astype(np.int64)
    v = pd.read_csv(a.vlos, usecols=["source_id", "reliable", "V0", "e_V0", "lmc_aperture", "gc_cluster", "C_or_O"])
    v["source_id"] = v["source_id"].astype(np.int64)
    six = pd.read_csv(DATA_DIR / f"gaia_dr4_mira_6d_mira_lc_vlos_{stamp}.csv", usecols=["source_id_dr4"])
    six_ids = set(six["source_id_dr4"].dropna().astype(np.int64))
    d3 = df["dr3_source_id"]
    df["in_dr3_mira_catalogue"] = d3.isin(set(dr3)).fillna(False).astype(bool)
    df["in_mira_lc_vlos"] = d3.isin(set(v["source_id"])).fillna(False).astype(bool)
    rel_ids = set(v.loc[v["reliable"] == True, "source_id"])
    df["mira_lc_vlos_reliable"] = d3.isin(rel_ids).fillna(False).astype(bool)
    df = df.merge(v[["source_id", "V0", "e_V0"]].rename(columns={"source_id": "dr3_source_id", "V0": "mira_lc_V0", "e_V0": "mira_lc_e_V0"})
                  .astype({"dr3_source_id": "Int64"}), on="dr3_source_id", how="left")
    df["in_mira_6d"] = df["source_id"].isin(six_ids)

    cols = ["source_id", "dr3_source_id", "ra", "dec", "l", "b", "region", "period", "logp", "amp_g_dom", "chemical_type", "model_bp", "model_rp",
            "j_m", "h_m", "ks_m", "ph_qual", "jk_ok", "dW", "gaia2mass_class", "gaia2mass_orich", "dm_zs23", "d_zs23_kpc", "x", "y", "z", "R",
            "parallax", "parallax_error", "pmra", "pmdec", "ruwe", "radial_velocity_single", "gaia_rv_valid", "in_field_orich_candidates",
            "in_dr3_mira_catalogue", "in_mira_lc_vlos", "mira_lc_vlos_reliable", "mira_lc_V0", "mira_lc_e_V0", "in_mira_6d"]
    cols = [c for c in cols if c in df.columns]
    df[cols].to_csv(OUT, index=False)
    print(f"wrote {OUT} ({len(df):,} rows, {len(cols)} columns)")

    # ---------------- numbers ----------------
    N = len(df)
    print(f"\nDR4 LPVs with Delta G >= 0.3: {N:,}; regions {dict(df['region'].value_counts())}")
    f = df[df["region"] == "field"]
    print(f"field: {len(f):,}; 2MASS J, Ks A-C: {pct(int(f['jk_ok'].sum()), len(f))}; Gaia-2MASS O {int((f['gaia2mass_class'] == 'O').sum()):,}, "
          f"C {int((f['gaia2mass_class'] == 'C').sum()):,}, extreme C {int((f['gaia2mass_class'] == 'C_extreme').sum()):,}; "
          f"DR4 chemical_type {dict(f['chemical_type'].replace('', 'unclassified').value_counts())}")
    print(f"  in the 69,080-star field O-rich table: {int(f['in_field_orich_candidates'].sum()):,}; with a DR4 proper motion "
          f"{int(np.isfinite(f['pmra']).sum()):,}; with a valid Gaia DR4 RV {int(f['gaia_rv_valid'].sum()):,}")
    print(f"  with a DR3 counterpart (via the 2MASS cross-match): {int(df['dr3_source_id'].notna().sum()):,} of {N:,}")

    nd3 = len(set(dr3))
    in4 = int(df["in_dr3_mira_catalogue"].sum())
    print(f"\nDR3 Mira catalogue ({nd3:,} stars): in DR4 Delta G >= 0.3: {pct(in4, nd3)}; of those field Gaia-2MASS O: "
          f"{int((df['in_dr3_mira_catalogue'] & df['gaia2mass_orich'] & (df['region'] == 'field')).sum()):,}")
    # why DR3 Miras are missing from the DR4 Delta G >= 0.3 list
    allmod = read_dr4_amp_for_dr3(set(dr3) - set(df["dr3_source_id"].dropna().astype(np.int64)))
    if allmod is not None:
        print("  DR3 Miras not in the DR4 list: " + ", ".join(f"{k} {v_:,}" for k, v_ in allmod.items()))

    nv, nvr = v["source_id"].nunique(), int((v["reliable"] == True).sum())
    for lab, msk, n in [("mira_lc V0 snapshot, all processed", df["in_mira_lc_vlos"], nv), ("mira_lc V0 reliable", df["mira_lc_vlos_reliable"], nvr),
                        ("our 6D Mira table", df["in_mira_6d"], len(six_ids))]:
        k = int(msk.sum())
        print(f"{lab} ({n:,}): in DR4 Delta G >= 0.3: {pct(k, n)}; of these field Gaia-2MASS O {int((msk & df['gaia2mass_orich'] & (df['region'] == 'field')).sum()):,}, "
              f"Gaia-2MASS C {int((msk & df['gaia2mass_class'].isin(['C', 'C_extreme'])).sum()):,}, DR4 chemical_type C "
              f"{int((msk & (df['chemical_type'] == 'C')).sum()):,}")
    # the other way: DR4 candidates not in the samples
    for lab, base in [("all DR4 Delta G >= 0.3", df), ("field", f), ("field Gaia-2MASS O", f[f["gaia2mass_orich"]]),
                      ("field, DR4 chemical_type O", f[f["chemical_type"] == "O"])]:
        nb = len(base)
        print(f"{lab} ({nb:,}): in the DR3 Mira catalogue {pct(int(base['in_dr3_mira_catalogue'].sum()), nb)}; in mira_lc V0 "
              f"{pct(int(base['in_mira_lc_vlos'].sum()), nb)}; reliable V0 {pct(int(base['mira_lc_vlos_reliable'].sum()), nb)}; in our 6D "
              f"{pct(int(base['in_mira_6d'].sum()), nb)}")
    new = f[~f["in_dr3_mira_catalogue"]]
    print(f"\nfield candidates NOT in the DR3 Mira catalogue: {len(new):,}; Gaia-2MASS class {dict(new['gaia2mass_class'].replace('', 'no 2MASS').value_counts())}; "
          f"DR4 chemical_type {dict(new['chemical_type'].replace('', 'unclassified').value_counts())}; |b| < 3: {int((new['b'].abs() < 3).sum()):,}; "
          f"G amplitude percentiles 16/50/84 {np.percentile(new['amp_g_dom'], [16, 50, 84]).round(2)} (in DR3 cat.: "
          f"{np.percentile(f.loc[f['in_dr3_mira_catalogue'], 'amp_g_dom'], [16, 50, 84]).round(2)}); log P median {new['logp'].median():.2f} "
          f"(in DR3 cat.: {f.loc[f['in_dr3_mira_catalogue'], 'logp'].median():.2f}); with a DR3 counterpart {int(new['dr3_source_id'].notna().sum()):,}")
    for lab, msk in [("|b| < 3", new["b"].abs() < 3), ("3 <= |b| < 10", (new["b"].abs() >= 3) & (new["b"].abs() < 10)), ("|b| >= 10", new["b"].abs() >= 10)]:
        print(f"  {lab}: {int(msk.sum()):,}")


def read_dr4_amp_for_dr3(dr3_missing):
    """For DR3 Miras absent from the DR4 Delta G >= 0.3 list: are they in the DR4 LPV catalogue at all, with a G model,
    and what is their Delta G? Uses the DR4-LPV x 2MASS cross-match (via DR3) for the DR3 -> DR4 mapping."""
    from check_dr4_lpv_2mass_crossmatch_lmc import load_xmatch
    from select_galactic_field_orich_miras_gaia_2mass import load_large_amplitude as lla
    xm, _ = load_xmatch()
    xm = xm.dropna(subset=["dr3_source_id"])
    xm = xm.assign(dr3_source_id=xm["dr3_source_id"].astype(np.int64))
    hit = xm[xm["dr3_source_id"].isin(dr3_missing)]
    out = {"not matched to any DR4 LPV (via the 2MASS cross-match)": len(dr3_missing) - hit["dr3_source_id"].nunique()}
    allamp = lla(0.0)
    m = allamp[allamp["source_id"].isin(hit["source_id"])]
    out["in DR4 LPV but no G model"] = hit["source_id"].nunique() - len(m)
    out["Delta G < 0.2"] = int((m["amp_g_dom"] < 0.2).sum())
    out["Delta G 0.2-0.3"] = int(((m["amp_g_dom"] >= 0.2) & (m["amp_g_dom"] < 0.3)).sum())
    out["Delta G >= 0.3 (matched to a different DR3 id)"] = int((m["amp_g_dom"] >= 0.3).sum())
    return out


if __name__ == "__main__":
    main()
