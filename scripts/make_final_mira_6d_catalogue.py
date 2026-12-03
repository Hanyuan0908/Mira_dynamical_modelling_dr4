"""The final Gaia DR4 Mira 6D catalogue: mira_lc's final line-of-sight velocity release (v2,
mira_lc/data/dr4_rv/release/dr4_mira_vlos_v2_final_20261203/dr4_mira_vlos_v2.csv) for every star with a reliable velocity
(flag == 0), with PL distances and Galactocentric Cartesian and cylindrical positions and velocities.

--relation lmc686 (DEFAULT; Decision (user) 2026-12-03, evening): our LMC calibration in W_JKs = Ks - 0.686 (J - Ks) (DR4 periods,
  Delta G >= 0.43, Sanders 2023 model; test_mira_pl_relation_wesenheit_0686.py): M = -7.783 - 4.126 (log P - 2.3) below log P 2.6,
  -7.783 + 0.3 (-4.126) - 6.874 (log P - 2.6) above; distance-modulus error = its LMC scatter sigma(P) = exp(-1.475) + 0.194 (log P - 2.3)
  below 2.6, + 0.877 per dex above, in quadrature with the 2MASS errors. It removes the long-period / circumstellar-dust distance bias
  (near/far v_R symmetric for log P < 2.6; PROGRESS 2026-12-03).
--relation mw: the earlier version (Sanders 2023 Milky Way W_KJK = Ks - 0.473 (J - Ks), -7.40 - 4.52 (log P - 2.3), -7.06 above 2.6;
  errors from Sanders' LMC W_KJK scatter, exp(-1.47) + 0.20 (log P - 2.3), + 0.89 per dex above).
Period = DR4 dominant fundamental (largest G amplitude), else the release's period. 2MASS J, Ks quality A-C via the DR4-LPV x 2MASS
cross-match. Astrometry: the release's DR4 positions and proper motions (checked against gaiadr4_lpv_astrometry.fits).
Frame: observe.to_galactocentric (AGAMA; R0 8.122 kpc, z_sun 20.8 pc, v_sun (12.9, 245.6, 7.78) km/s; astropy-default axes:
Sun at x = -R0, y towards l = 90 deg, z towards the NGP). Cylindrical: R = sqrt(x^2 + y^2), phi = atan2(y, x),
v_R = (x v_x + y v_y)/R, v_phi = -(x v_y - y v_x)/R (positive along Galactic rotation), z and v_z as Cartesian.
Writes data/gaia_dr4_mira_final_catalogue_v2_6d_<relation suffix>.csv and its column description (_README.md).
Run: python scripts/make_final_mira_6d_catalogue.py [--relation lmc686 | mw]
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u

from common import DATA_DIR
from observe import to_galactocentric
from check_dr4_lpv_2mass_crossmatch_lmc import load_xmatch
from select_galactic_field_orich_miras_gaia_2mass import read_dr4_columns
from dr4_mira_6d_and_kinematic_maps_mira_lc_vlos import dr4_dominant_period

V2 = Path.home() / "Library/CloudStorage/Dropbox/python_script/mira_lc/data/dr4_rv/release/dr4_mira_vlos_v2_final_20261203/dr4_mira_vlos_v2.csv"
REL = {
    "lmc686": dict(e=0.686, a=-7.783, b=-4.126, c=-6.874, lns=-1.475, msm=0.194, msp=0.877, suffix="lmc_wesenheit0686_relation",
                   label="our LMC calibration in W_JKs = Ks − 0.686 (J − Ks) (Gaia DR4 periods, ΔG ≥ 0.43, Sanders 2023 model, DM 18.477)",
                   err_label="its own LMC scatter, σ(P) = e^−1.475 + 0.194 (log P − 2.3) below log P 2.6, + 0.877 per dex above "
                             "(0.17 / 0.23 / 0.29 / 0.38 / 0.46 mag at log P 2.0 / 2.3 / 2.6 / 2.7 / 2.8)"),
    "mw": dict(e=0.473, a=-7.40, b=-4.52, c=-7.06, lns=-1.47, msm=0.20, msp=0.89, suffix="sanders2023_mw_relation",
               label="Sanders (2023) Milky Way O-rich relation in W_KJK = Ks − 0.473 (J − Ks)",
               err_label="Sanders' LMC W_KJK scatter, σ(P) = e^−1.47 + 0.20 (log P − 2.3) below log P 2.6, + 0.89 per dex above"),
}


def mag(r, lp):
    return np.where(lp <= 2.6, r["a"] + r["b"] * (lp - 2.3), r["a"] + 0.3 * r["b"] + r["c"] * (lp - 2.6))


def sigma_dm(r, lp):
    s0 = np.exp(r["lns"])
    return np.where(lp <= 2.6, s0 + r["msm"] * (lp - 2.3), s0 + 0.3 * r["msm"] + r["msp"] * (lp - 2.6))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--relation", choices=list(REL), default="lmc686")
    rel_name = ap.parse_args().relation
    r = REL[rel_name]
    out = DATA_DIR / f"gaia_dr4_mira_final_catalogue_v2_6d_{r['suffix']}.csv"
    v = pd.read_csv(V2)
    n0 = len(v)
    v = v[v["flag"] == 0].copy()
    print(f"release v2: {n0:,} rows; reliable (flag == 0): {len(v):,}; dropped flags {dict(pd.read_csv(V2, usecols=['flag'])['flag'].value_counts().drop(0, errors='ignore'))}")
    print(f"distance relation: {r['label']}")
    v["source_id"] = v["source_id"].astype(np.int64)
    xm, _ = load_xmatch()
    xm = xm.dropna(subset=["dr3_source_id"]).copy()
    xm["dr3_source_id"] = xm["dr3_source_id"].astype(np.int64)
    xm["ph_qual"] = xm["ph_qual"].map(lambda q: q.decode() if isinstance(q, bytes) else q)
    xm = xm.sort_values("dr3_angular_distance_mas").drop_duplicates("dr3_source_id")
    xm["source_id_dr4"] = xm["source_id"].astype(np.int64).astype("Int64")
    v = v.merge(xm[["dr3_source_id", "source_id_dr4", "j_m", "j_msigcom", "ks_m", "ks_msigcom", "ph_qual"]].rename(columns={"dr3_source_id": "source_id"}),
                on="source_id", how="left")
    per = dr4_dominant_period(v["source_id_dr4"].dropna().astype(np.int64))
    per["source_id_dr4"] = per["source_id_dr4"].astype("Int64")
    v = v.merge(per, on="source_id_dr4", how="left")
    v["period_used"] = np.where(np.isfinite(v["period_dr4"]), v["period_dr4"], v["period"])
    v["period_used_src"] = np.where(np.isfinite(v["period_dr4"]), "dr4_dominant", "release_" + v["period_src"].astype(str))
    v["logp"] = np.log10(v["period_used"])
    q = v["ph_qual"].fillna("XXX").astype(str)
    jk_ok = (q.str[0].isin(list("ABC")) & q.str[2].isin(list("ABC")) & np.isfinite(v["j_m"]) & np.isfinite(v["ks_m"])).to_numpy()
    jk = v["j_m"] - v["ks_m"]
    v["W_KJK"] = np.where(jk_ok, v["ks_m"] - 0.473 * jk, np.nan)
    v["W_JKs"] = np.where(jk_ok, v["ks_m"] - 0.686 * jk, np.nan)
    W = np.where(jk_ok, v["ks_m"] - r["e"] * jk, np.nan)
    v["M_W"] = mag(r, v["logp"].to_numpy())
    v["dm"] = W - v["M_W"]
    v["dm_err"] = np.sqrt(sigma_dm(r, v["logp"].to_numpy()) ** 2 + ((1 + r["e"]) * v["ks_msigcom"].fillna(0.03)) ** 2
                          + (r["e"] * v["j_msigcom"].fillna(0.03)) ** 2)
    v.loc[~jk_ok, "dm_err"] = np.nan
    v["d_kpc"] = 10 ** (v["dm"] / 5 - 2)
    v["d_err_kpc"] = v["d_kpc"] * np.log(10) / 5 * v["dm_err"]
    print(f"  with a DR4 LPV id / 2MASS row: {v['source_id_dr4'].notna().sum():,}; 2MASS J, Ks A-C (distance): {int(jk_ok.sum()):,}; "
          f"period from DR4 dominant: {(v['period_used_src'] == 'dr4_dominant').sum():,}")
    a = read_dr4_columns("gaiadr4_lpv_astrometry.fits", v["source_id_dr4"].dropna().astype(np.int64), ["pmra", "pmdec"]).rename(
        columns={"source_id": "source_id_dr4", "pmra": "pmra_chk", "pmdec": "pmdec_chk"})
    a["source_id_dr4"] = a["source_id_dr4"].astype("Int64")
    chk = v.merge(a, on="source_id_dr4", how="inner")
    print(f"  release DR4 proper motions vs gaiadr4_lpv_astrometry.fits ({len(chk):,} stars): max |d pmra| {np.nanmax(np.abs(chk['pmra'] - chk['pmra_chk'])):.2e}, "
          f"max |d pmdec| {np.nanmax(np.abs(chk['pmdec'] - chk['pmdec_chk'])):.2e} mas/yr")
    c = SkyCoord(ra=v["ra"].to_numpy() * u.deg, dec=v["dec"].to_numpy() * u.deg, pm_ra_cosdec=v["pmra"].to_numpy() * u.mas / u.yr,
                 pm_dec=v["pmdec"].to_numpy() * u.mas / u.yr).galactic
    v["pml"], v["pmb"] = c.pm_l_cosb.to_value(u.mas / u.yr), c.pm_b.to_value(u.mas / u.yr)
    has = np.isfinite(v["d_kpc"]).to_numpy() & np.isfinite(v["pml"]).to_numpy() & np.isfinite(v["v0"]).to_numpy()
    for col in ["x", "y", "z", "vx", "vy", "vz", "R", "phi", "phi_deg", "vR", "vphi"]:
        v[col] = np.nan
    x, y, z, vx, vy, vz = to_galactocentric(v.loc[has, "l"].to_numpy(), v.loc[has, "b"].to_numpy(), v.loc[has, "d_kpc"].to_numpy(),
                                            v.loc[has, "pml"].to_numpy(), v.loc[has, "pmb"].to_numpy(), v.loc[has, "v0"].to_numpy())
    R = np.hypot(x, y)
    phi = np.arctan2(y, x)
    v.loc[has, ["x", "y", "z", "vx", "vy", "vz"]] = np.column_stack([x, y, z, vx, vy, vz])
    v.loc[has, "R"], v.loc[has, "phi"], v.loc[has, "phi_deg"] = R, phi, np.degrees(phi)
    v.loc[has, "vR"] = (x * vx + y * vy) / R
    v.loc[has, "vphi"] = -(x * vy - y * vx) / R
    v["has_6d"] = has
    lmc = v["lmc_aperture"].astype(str).str.lower().eq("true").to_numpy()
    gc = v["gc_cluster"].notna().to_numpy()
    v["in_galactic_6d_sample"] = has & ~lmc & ~gc & (v["d_kpc"] < 30).to_numpy()
    v["logp_gt_2p6"] = (v["logp"] > 2.6).to_numpy()
    first = list(pd.read_csv(V2, nrows=0).columns)
    added = ["source_id_dr4", "j_m", "j_msigcom", "ks_m", "ks_msigcom", "ph_qual", "period_dr4", "amp_g_dom", "period_used", "period_used_src", "logp",
             "W_KJK", "W_JKs", "M_W", "dm", "dm_err", "d_kpc", "d_err_kpc", "pml", "pmb", "x", "y", "z", "vx", "vy", "vz", "R", "phi", "phi_deg", "vR", "vphi",
             "has_6d", "in_galactic_6d_sample", "logp_gt_2p6"]
    v = v[first + added]
    v.to_csv(out, index=False)
    g = v[v["in_galactic_6d_sample"]]
    gs = g[~g["logp_gt_2p6"]]
    print(f"wrote {out}: {len(v):,} rows (all reliable), {len(v.columns)} columns; has_6d {int(v['has_6d'].sum()):,}; in_galactic_6d_sample {len(g):,} "
          f"(excluded: LMC aperture {int(lmc.sum())}, GC {int(gc.sum())}, no distance {int((~v['has_6d']).sum()):,}, d >= 30 kpc "
          f"{int((v['has_6d'] & (v['d_kpc'] >= 30) & ~lmc & ~gc).sum())})")
    for lab, q_ in [("Galactic 6D sample", g), ("  of which log P <= 2.6", gs)]:
        print(f"  {lab}: all {len(q_):,}; |z| < 3 {int((q_['z'].abs() < 3).sum()):,}; |z| < 1 {int((q_['z'].abs() < 1).sum()):,}; R < 6 & |z| < 3 "
              f"{int(((q_['R'] < 6) & (q_['z'].abs() < 3)).sum()):,}; R < 6 & |z| < 1 {int(((q_['R'] < 6) & (q_['z'].abs() < 1)).sum()):,}; "
              f"median d_err/d {np.nanmedian(q_['d_err_kpc'] / q_['d_kpc']):.3f}")

    readme = f"""# Gaia DR4 Mira 6D catalogue (final): `{out.name}`

Made by `scripts/make_final_mira_6d_catalogue.py --relation {rel_name}` (mira_dynamics_dr4) from mira_lc's final velocity release
`dr4_mira_vlos_v2_final_20261203/dr4_mira_vlos_v2.csv`.

- **Rows:** all {len(v):,} stars with a reliable velocity (`flag == 0`); flagged stars are removed.
- **Galactic 6D sample:** `in_galactic_6d_sample` = has a distance and a proper motion, not in the LMC aperture, not a
  globular-cluster member, d < 30 kpc ({len(g):,} stars). This is the sample of the kinematic maps.
- **Long periods:** `logp_gt_2p6` flags log P > 2.6. With this relation the v_R butterfly is still near/far asymmetric there
  (far/near 1.67 ± 0.26). It is symmetric for log P < 2.6, where the Galactic 6D sample has {len(gs):,} stars.
- **Release columns:** the first {len(first)} columns are the release's, unchanged (see its README); `v0` is the systemic
  barycentric line-of-sight velocity (km/s).
- **Distance relation:** {r['label']}.

## Added columns

| column | unit | meaning |
|---|---|---|
| `source_id_dr4` | | Gaia DR4 LPV source_id (via the DR4-LPV × 2MASS cross-match; usually equal to `source_id`) |
| `j_m`, `j_msigcom`, `ks_m`, `ks_msigcom`, `ph_qual` | mag | 2MASS single-epoch J, Ks and quality flags |
| `period_dr4`, `amp_g_dom` | d, mag | DR4 dominant fundamental period and its G semi-amplitude |
| `period_used`, `period_used_src`, `logp` | d | period for the distance: DR4 dominant if available, else the release's |
| `W_KJK`, `W_JKs` | mag | Ks − 0.473 (J − Ks) and Ks − 0.686 (J − Ks) (2MASS quality A–C only); the distance uses Ks − {r['e']} (J − Ks) |
| `M_W` | mag | absolute Wesenheit from the relation: {r['a']} {r['b']:+} (log P − 2.3) below log P 2.6, {r['a'] + 0.3 * r['b']:.3f} {r['c']:+} (log P − 2.6) above |
| `dm`, `dm_err` | mag | distance modulus and its error: {r['err_label']}, ⊕ the 2MASS errors |
| `d_kpc`, `d_err_kpc` | kpc | heliocentric distance and its 1σ error |
| `pml`, `pmb` | mas/yr | proper motion in Galactic coordinates (μ_l cos b, μ_b) |
| `x`, `y`, `z` | kpc | Galactocentric Cartesian position: Sun at x = −8.122, y toward l = 90°, z toward the NGP (z☉ = 20.8 pc) |
| `vx`, `vy`, `vz` | km/s | Galactocentric Cartesian velocity (v☉ = (12.9, 245.6, 7.78) km/s) |
| `R`, `phi`, `phi_deg` | kpc, rad, deg | cylindrical radius and azimuth φ = atan2(y, x) (the Sun is at φ = 180°) |
| `vR`, `vphi` | km/s | cylindrical velocities: v_R = (x v_x + y v_y)/R; v_φ = −(x v_y − y v_x)/R, positive along Galactic rotation; v_z = `vz` |
| `has_6d`, `in_galactic_6d_sample`, `logp_gt_2p6` | | flags (above) |

## Caveats (PROGRESS.md, mira_dynamics_dr4, 2026-12-03)

- **Why this relation:** W_KJK (0.473) under-corrects the extra J − Ks reddening of long-period Miras (circumstellar dust),
  which places them too far. The 0.686 relation, calibrated in the LMC, removes that bias for log P < 2.6:
  - near/far v_R symmetric;
  - no bulge-peak trend with colour excess;
  - no period trend against Bailer-Jones EDR3 distances.
- **Remaining:** the global scale is about 3–4% shorter than Bailer-Jones (Lindegren zero point) and the N-body bulge
  expectation.
- **Velocities:** see the release README (zero point against period; faint stars about +1 to +2 km/s high).
"""
    rp = out.with_name(out.stem + "_README.md")
    rp.write_text(readme)
    print(f"wrote {rp}")


if __name__ == "__main__":
    main()
