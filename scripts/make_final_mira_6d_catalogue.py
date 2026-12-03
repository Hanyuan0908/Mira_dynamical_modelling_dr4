"""The final Gaia DR4 Mira 6D catalogue: mira_lc's final line-of-sight velocity release (v2,
mira_lc/data/dr4_rv/release/dr4_mira_vlos_v2_final_20261203/dr4_mira_vlos_v2.csv) for every star with a reliable velocity
(flag == 0), with the adopted distances (Sanders 2023 Milky Way O-rich W_KJK relation; Decision (user) 2026-12-03) and
Galactocentric Cartesian and cylindrical positions and velocities.

Distance: W_KJK = Ks - 0.473 (J - Ks) (2MASS J, Ks quality A-C via the DR4-LPV x 2MASS cross-match); M = -7.40 - 4.52 (log P - 2.3)
below log P 2.6, -7.40 + 0.3 (-4.52) - 7.06 (log P - 2.6) above; period = DR4 dominant fundamental (largest G amplitude), else the
release's period. Distance-modulus error: the LMC scatter of Sanders (2023), sigma(P) = exp(-1.47) + 0.20 (log P - 2.3) below
2.6, exp(-1.47) + 0.3 x 0.20 + 0.89 (log P - 2.6) above (single-epoch 2MASS), in quadrature with the 2MASS errors. Decision (user)
2026-12-03: the MW relation's own scatter (ln sigma_2.3 -1.90) is not used: it likely absorbed the Ks-amplitude (single-epoch)
scatter into the parallax error model.
Astrometry: the release's DR4 positions and proper motions (checked against gaiadr4_lpv_astrometry.fits).
Frame: observe.to_galactocentric (AGAMA; R0 8.122 kpc, z_sun 20.8 pc, v_sun (12.9, 245.6, 7.78) km/s; astropy-default axes:
Sun at x = -R0, y towards l = 90 deg, z towards the NGP). Cylindrical: R = sqrt(x^2 + y^2), phi = atan2(y, x),
v_R = (x v_x + y v_y)/R, v_phi = -(x v_y - y v_x)/R (positive along Galactic rotation), z and v_z as Cartesian.
Writes data/gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv and its column description
data/gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation_README.md.
Run: python scripts/make_final_mira_6d_catalogue.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u

from common import DATA_DIR
from observe import to_galactocentric
from check_dr4_lpv_2mass_crossmatch_lmc import load_xmatch
from select_galactic_field_orich_miras_gaia_2mass import read_dr4_columns
from dr4_mira_6d_and_kinematic_maps_mira_lc_vlos import dr4_dominant_period, m_kjk

V2 = Path.home() / "Library/CloudStorage/Dropbox/python_script/mira_lc/data/dr4_rv/release/dr4_mira_vlos_v2_final_20261203/dr4_mira_vlos_v2.csv"
OUT = DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv"
SIG_LMC = dict(lns=-1.47, msm=0.20, msp=0.89)       # Sanders (2023) LMC O-rich W_KJK scatter (our DR4 LMC fit, Delta G >= 0.43: -1.473, 0.21, 0.91)


def sigma_dm(lp):
    s0 = np.exp(SIG_LMC["lns"])
    return np.where(lp <= 2.6, s0 + SIG_LMC["msm"] * (lp - 2.3), s0 + 0.3 * SIG_LMC["msm"] + SIG_LMC["msp"] * (lp - 2.6))


def main():
    v = pd.read_csv(V2)
    n0 = len(v)
    v = v[v["flag"] == 0].copy()
    print(f"release v2: {n0:,} rows; reliable (flag == 0): {len(v):,}; dropped flags {dict(pd.read_csv(V2, usecols=['flag'])['flag'].value_counts().drop(0, errors='ignore'))}")
    v["source_id"] = v["source_id"].astype(np.int64)
    # DR4 id + 2MASS through the DR4-LPV x 2MASS cross-match (via DR3)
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
    jk_ok = q.str[0].isin(list("ABC")) & q.str[2].isin(list("ABC")) & np.isfinite(v["j_m"]) & np.isfinite(v["ks_m"])
    v["W_KJK"] = np.where(jk_ok, v["ks_m"] - 0.473 * (v["j_m"] - v["ks_m"]), np.nan)
    v["M_W_KJK"] = m_kjk(v["logp"], "mw")
    v["dm"] = v["W_KJK"] - v["M_W_KJK"]
    v["dm_err"] = np.sqrt(sigma_dm(v["logp"].to_numpy()) ** 2 + (1.473 * v["ks_msigcom"].fillna(0.03)) ** 2 + (0.473 * v["j_msigcom"].fillna(0.03)) ** 2)
    v.loc[~jk_ok, "dm_err"] = np.nan
    v["d_kpc"] = 10 ** (v["dm"] / 5 - 2)
    v["d_err_kpc"] = v["d_kpc"] * np.log(10) / 5 * v["dm_err"]
    print(f"  with a DR4 LPV id / 2MASS row: {v['source_id_dr4'].notna().sum():,}; 2MASS J, Ks A-C (distance): {int(jk_ok.sum()):,}; "
          f"period from DR4 dominant: {(v['period_used_src'] == 'dr4_dominant').sum():,}")
    # astrometry check against the LPV astrometry file
    a = read_dr4_columns("gaiadr4_lpv_astrometry.fits", v["source_id_dr4"].dropna().astype(np.int64), ["pmra", "pmdec"]).rename(
        columns={"source_id": "source_id_dr4", "pmra": "pmra_chk", "pmdec": "pmdec_chk"})
    a["source_id_dr4"] = a["source_id_dr4"].astype("Int64")
    chk = v.merge(a, on="source_id_dr4", how="inner")
    print(f"  release DR4 proper motions vs gaiadr4_lpv_astrometry.fits ({len(chk):,} stars): max |d pmra| {np.nanmax(np.abs(chk['pmra'] - chk['pmra_chk'])):.2e}, "
          f"max |d pmdec| {np.nanmax(np.abs(chk['pmdec'] - chk['pmdec_chk'])):.2e} mas/yr")
    # Galactocentric 6D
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
    lmc = v["lmc_aperture"].astype(str).str.lower().eq("true")
    gc = v["gc_cluster"].notna()
    v["in_galactic_6d_sample"] = has & ~lmc.to_numpy() & ~gc.to_numpy() & (v["d_kpc"] < 30).to_numpy()
    first = list(pd.read_csv(V2, nrows=0).columns)
    added = ["source_id_dr4", "j_m", "j_msigcom", "ks_m", "ks_msigcom", "ph_qual", "period_dr4", "amp_g_dom", "period_used", "period_used_src", "logp",
             "W_KJK", "M_W_KJK", "dm", "dm_err", "d_kpc", "d_err_kpc", "pml", "pmb", "x", "y", "z", "vx", "vy", "vz", "R", "phi", "phi_deg", "vR", "vphi",
             "has_6d", "in_galactic_6d_sample"]
    v = v[first + added]
    v.to_csv(OUT, index=False)
    g = v[v["in_galactic_6d_sample"]]
    print(f"wrote {OUT}: {len(v):,} rows (all reliable), {len(v.columns)} columns; has_6d {int(v['has_6d'].sum()):,}; in_galactic_6d_sample {len(g):,} "
          f"(excluded: LMC aperture {int((lmc & v['reliable']).sum())}, GC {int(gc.sum())}, no distance {int((~v['has_6d']).sum()):,}, d >= 30 kpc "
          f"{int((v['has_6d'] & (v['d_kpc'] >= 30) & ~lmc & ~gc).sum())})")
    print(f"  Galactic sample: |z| < 3 {int((g['z'].abs() < 3).sum()):,}; |z| < 1 {int((g['z'].abs() < 1).sum()):,}; R < 6 & |z| < 3 "
          f"{int(((g['R'] < 6) & (g['z'].abs() < 3)).sum()):,}; log P <= 2.6: {int((g['logp'] <= 2.6).sum()):,} (|z| < 3: "
          f"{int(((g['logp'] <= 2.6) & (g['z'].abs() < 3)).sum()):,}); median d_err/d {np.nanmedian(g['d_err_kpc'] / g['d_kpc']):.3f}")

    readme = f"""# Gaia DR4 Mira 6D catalogue (final): `{OUT.name}`

Made by `scripts/make_final_mira_6d_catalogue.py` (mira_dynamics_dr4) from mira_lc's final velocity release
`dr4_mira_vlos_v2_final_20261203/dr4_mira_vlos_v2.csv`.

- **Rows:** all {len(v):,} stars with a reliable velocity (`flag == 0`); flagged stars are removed.
- **Galactic 6D sample:** `in_galactic_6d_sample` = has a distance and a proper motion, not in the LMC aperture, not a
  globular-cluster member, d < 30 kpc ({len(g):,} stars). This is the sample of the kinematic maps.
- **Release columns:** the first {len(first)} columns are the release's, unchanged (see its README); `v0` is the systemic
  barycentric line-of-sight velocity (km/s).

## Added columns

| column | unit | meaning |
|---|---|---|
| `source_id_dr4` | | Gaia DR4 LPV source_id (via the DR4-LPV × 2MASS cross-match; usually equal to `source_id`) |
| `j_m`, `j_msigcom`, `ks_m`, `ks_msigcom`, `ph_qual` | mag | 2MASS single-epoch J, Ks and quality flags |
| `period_dr4`, `amp_g_dom` | d, mag | DR4 dominant fundamental period and its G semi-amplitude |
| `period_used`, `period_used_src`, `logp` | d | period for the distance: DR4 dominant if available, else the release's |
| `W_KJK` | mag | Ks − 0.473 (J − Ks) (2MASS quality A–C only) |
| `M_W_KJK` | mag | Sanders (2023) Milky Way O-rich relation: −7.40 − 4.52 (log P − 2.3) below log P 2.6, −8.756 − 7.06 (log P − 2.6) above |
| `dm`, `dm_err` | mag | distance modulus and its error: the LMC PL scatter of Sanders (2023), σ(P) = e^−1.47 + 0.20 (log P − 2.3) below log P 2.6, + 0.89 per dex above (0.17 / 0.23 / 0.29 / 0.38 / 0.47 mag at log P 2.0 / 2.3 / 2.6 / 2.7 / 2.8), ⊕ the 2MASS errors. The MW relation's own scatter is not used (Decision (user) 2026-12-03: it likely absorbed the single-epoch Ks amplitude scatter into the parallax error model) |
| `d_kpc`, `d_err_kpc` | kpc | heliocentric distance and its 1σ error |
| `pml`, `pmb` | mas/yr | proper motion in Galactic coordinates (μ_l cos b, μ_b) |
| `x`, `y`, `z` | kpc | Galactocentric Cartesian position: Sun at x = −8.122, y toward l = 90°, z toward the NGP (z☉ = 20.8 pc) |
| `vx`, `vy`, `vz` | km/s | Galactocentric Cartesian velocity (v☉ = (12.9, 245.6, 7.78) km/s) |
| `R`, `phi`, `phi_deg` | kpc, rad, deg | cylindrical radius and azimuth φ = atan2(y, x) (the Sun is at φ = 180°) |
| `vR`, `vphi` | km/s | cylindrical velocities: v_R = (x v_x + y v_y)/R; v_φ = −(x v_y − y v_x)/R, positive along Galactic rotation; v_z = `vz` |
| `has_6d`, `in_galactic_6d_sample` | | flags (above) |

## Caveats (PROGRESS.md, mira_dynamics_dr4, 2026-12-03)

- The relation is the adopted Sanders (2023) Milky Way one (Decision (user)).
- Parallax-free bulge tests put log P < 2.3 Miras 5–10% too close and log P > 2.6 Miras about 7–17% too far.
- The v_R butterfly is near/far symmetric for log P < 2.45 but not above.
- Velocities: see the release README (zero point vs period; faint stars about +1 to +2 km/s high).
"""
    rp = OUT.with_name(OUT.stem + "_README.md")
    rp.write_text(readme)
    print(f"wrote {rp}")


if __name__ == "__main__":
    main()
