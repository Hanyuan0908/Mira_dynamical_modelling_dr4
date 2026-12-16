"""Per-star table and a short README for the Mira candidates that a Gaia DR4 classifier YSO cut would ADD to our selection (user,
2026-12-16: "Write a small markdown for these newly added objects. These are all in our DR4 Mira candidate catalogue, right?").

The stars: 7,117 XP O-rich (Sanders & Matsunaga 2023) candidates with 2MASS J, Ks that pass every cut of our Mira selection except
DR3 best_class_score > 0.8, and pass the DR4 version max(prob_lpv, prob_m) > 0.8 (gaiadr4.vari_classifier_result, Ovr row, OvrCv for
training sources). Built from test_dr4_classifier_score_instead_of_dr3_best_class_score.py and check_rv_coverage_of_dr4_readmitted_mira_
candidates.py (same functions, so the numbers are those of PROGRESS 2026-12-16).

Per star: ids (DR3, DR4; int64), DR4 astrometry, region (LMC < 8 deg, SMC < 6 deg, field outside 12 / 6 deg, else MC_outskirts; as the
DR4 Mira candidate catalogue), DR3 period / amplitude / best_class_score, DR4 classifier scores, XP class, DR4 dominant period and G
semi-amplitude, 2MASS, membership of the DR4 Mira candidate catalogue (data/gaia_dr4_large_amplitude_mira_candidates_delta_g_0.3.csv)
and of the DR4 LPV velocity release v2, the velocity (v0, e_v0, flag), the distance with the adopted LMC W(0.686) relation, Galactocentric
6D for reliable velocities, and the sample flags of make_final_mira_6d_catalogue.py / the modelling input (dm_err < 0.4, R < 8, log P <= 2.6).

Usage: python make_dr4_readmitted_mira_candidates_table.py
Output: data/gaia_dr4_mira_candidates_readmitted_by_dr4_classifier.csv and ..._README.md (data/ is not in git; this script is)
"""
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u

import check_rv_coverage_of_dr4_readmitted_mira_candidates as C
from make_final_mira_6d_catalogue import REL, mag, sigma_dm
from dr4_mira_6d_and_kinematic_maps_mira_lc_vlos import dr4_dominant_period
from select_galactic_field_orich_miras_gaia_2mass import read_dr4_columns, LMC_CENTRE, SMC_CENTRE
from observe import to_galactocentric
from common import DATA_DIR

STEM = DATA_DIR / "gaia_dr4_mira_candidates_readmitted_by_dr4_classifier"
CAND = DATA_DIR / "gaia_dr4_large_amplitude_mira_candidates_delta_g_0.3.csv"


def sep_deg(ra, dec, c):
    return SkyCoord(ra * u.deg, dec * u.deg).separation(SkyCoord(c[0] * u.deg, c[1] * u.deg)).deg


def build():
    a = C.readmitted()
    a["dr4_source_id"] = a.dr4_id.astype(np.int64)
    ids = a.dr4_source_id.values
    ast = read_dr4_columns("gaiadr4_lpv_astrometry.fits", ids, ["ra", "dec", "parallax", "parallax_error", "pmra", "pmra_error",
                                                                  "pmdec", "pmdec_error", "ruwe"]).rename(columns={"source_id": "dr4_source_id"})
    per = dr4_dominant_period(ids).rename(columns={"source_id_dr4": "dr4_source_id", "period_dr4": "period_dr4_dominant",
                                                   "amp_g_dom": "amp_g_dom_dr4"})
    t = a[["dr3_source_id", "dr4_source_id", "period", "amplitude", "best_class_score", "xp_class", "classifier_name",
           "classifier_best_class_name", "classifier_best_class_prob", "prob_lpv", "prob_m", "prob_yso",
           "j_m", "j_msigcom", "ks_m", "ks_msigcom", "ph_qual"]].rename(
        columns={"period": "period_dr3", "amplitude": "amplitude_dr3", "best_class_score": "best_class_score_dr3",
                 "classifier_name": "dr4_classifier_row"})
    t = t.merge(ast, on="dr4_source_id", how="left").merge(per, on="dr4_source_id", how="left")
    assert len(t) == len(a) and t.dr4_source_id.dtype == np.int64
    c = SkyCoord(ra=t.ra.values * u.deg, dec=t.dec.values * u.deg).galactic
    t["l"], t["b"] = c.l.deg, c.b.deg
    sl, ss = sep_deg(t.ra.values, t.dec.values, LMC_CENTRE), sep_deg(t.ra.values, t.dec.values, SMC_CENTRE)
    t["region"] = np.select([sl < 8, ss < 6, (sl >= 12) & (ss >= 6)], ["LMC", "SMC", "field"], "MC_outskirts")
    cand = pd.read_csv(CAND, usecols=["source_id"], dtype={"source_id": np.int64})
    t["in_dr4_mira_candidate_catalogue"] = t.dr4_source_id.isin(cand.source_id)
    lpv = pd.read_csv(C.LPV_V2, low_memory=False, usecols=["source_id", "g_rvs", "v0", "e_v0", "flag", "reliable", "chem_rvs",
                                                          "lmc_aperture", "gc_cluster"])
    lpv["source_id"] = lpv.source_id.astype(np.int64)
    t = t.merge(lpv.rename(columns={"source_id": "dr4_source_id"}), on="dr4_source_id", how="left")
    t["in_lpv_vlos_release"] = t.flag.notna()
    t["reliable_v0"] = t.flag.eq(0)
    # distance: adopted LMC W(0.686) relation, DR4 dominant period (else DR3), exactly as make_final_mira_6d_catalogue.py
    r = REL["lmc686"]
    t["period_used"] = np.where(np.isfinite(t.period_dr4_dominant), t.period_dr4_dominant, t.period_dr3)
    lp = np.log10(t.period_used.values)
    q = t.ph_qual.fillna("XXX").astype(str)
    jk_ok = (q.str[0].isin(list("ABC")) & q.str[2].isin(list("ABC")) & np.isfinite(t.j_m) & np.isfinite(t.ks_m)).values
    W = np.where(jk_ok, t.ks_m - r["e"] * (t.j_m - t.ks_m), np.nan)
    t["dm"] = W - mag(r, lp)
    t["dm_err"] = np.where(jk_ok, np.sqrt(sigma_dm(r, lp) ** 2 + ((1 + r["e"]) * t.ks_msigcom.fillna(0.03)) ** 2
                                          + (r["e"] * t.j_msigcom.fillna(0.03)) ** 2), np.nan)
    t["d_kpc"] = 10 ** (t.dm / 5 - 2)
    g = SkyCoord(ra=t.ra.values * u.deg, dec=t.dec.values * u.deg, pm_ra_cosdec=t.pmra.values * u.mas / u.yr,
                 pm_dec=t.pmdec.values * u.mas / u.yr).galactic
    pml, pmb = g.pm_l_cosb.to_value(u.mas / u.yr), g.pm_b.to_value(u.mas / u.yr)
    has = np.isfinite(t.d_kpc.values) & np.isfinite(pml) & t.reliable_v0.values & np.isfinite(t.v0.values)
    for k in ["x", "y", "z", "vx", "vy", "vz", "R", "vR", "vphi"]:
        t[k] = np.nan
    x, y, z, vx, vy, vz = to_galactocentric(t.l.values[has], t.b.values[has], t.d_kpc.values[has], pml[has], pmb[has], t.v0.values[has])
    R = np.hypot(x, y)
    t.loc[has, ["x", "y", "z", "vx", "vy", "vz"]] = np.column_stack([x, y, z, vx, vy, vz])
    t.loc[has, "R"] = R
    t.loc[has, "vR"] = (x * vx + y * vy) / R
    t.loc[has, "vphi"] = -(x * vy - y * vx) / R
    lmc = t.lmc_aperture.astype(str).str.lower().eq("true").values
    gc = t.gc_cluster.notna().values
    t["in_galactic_6d_sample"] = has & ~lmc & ~gc & (t.d_kpc.values < 30)
    t["in_modelling_R8"] = t.in_galactic_6d_sample & (t.dm_err < 0.4) & (t.R < 8)
    t["in_modelling_R8_logp_le_2p6"] = t.in_modelling_R8 & (lp <= 2.6)
    return t.drop(columns=["lmc_aperture", "gc_cluster"])


def readme(t):
    n = len(t)
    inc, inl, rel = t.in_dr4_mira_candidate_catalogue, t.in_lpv_vlos_release, t.reliable_v0
    out_c = t[~inc]
    reg = t.region.value_counts()
    fld = t.region.eq("field")
    k = lambda m: f"{int(np.sum(m)):,}"
    return f"""# Mira candidates added by a Gaia DR4 YSO cut

`gaia_dr4_mira_candidates_readmitted_by_dr4_classifier.csv` lists {n:,} stars, one row each. They are the O-rich Mira candidates that
enter our selection if the young-stellar-object cut uses the Gaia DR4 classifier instead of Gaia DR3's. Made on 2026-12-16 by
`scripts/make_dr4_readmitted_mira_candidates_table.py` (mira_dynamics_dr4). Details and checks: PROGRESS.md, entries of 2026-12-16.

## Selection

They pass every cut of our Mira selection:
- the Gaia DR3 LPV catalogue, 80 < P < 1000 d, G semi-amplitude ≥ 0.35 mag;
- an O-rich class from the Gaia XP spectrum (Sanders & Matsunaga 2023);
- 2MASS J and Ks.

They differ from our catalogue only in the classifier cut:
- they **fail** Gaia DR3 `best_class_score > 0.8`, our current cut;
- they **pass** the DR4 version, max(`prob_lpv`, `prob_m`) > 0.8 in `gaiadr4.vari_classifier_result`. This uses the `Ovr` row, or the
  `OvrCv` row for training sources.

DR4 does not consider them young stellar objects:
- median `prob_lpv` {t.prob_lpv.median():.3f}, `prob_m` {t.prob_m.median():.3f}, `prob_yso` {t.prob_yso.median():.3f};
- `prob_yso` > 0.5 for {k(t.prob_yso > 0.5)}.

Their DR3 score sits just below the cut: median {t.best_class_score_dr3.median():.3f}.

Compared with our catalogue they have lower amplitudes (DR3 median {t.amplitude_dr3.median():.2f} mag, ours 1.03) and shorter periods
(median {t.period_dr3.median():.0f} d, ours 310 d). *Hypothesis, untested:* the DR3 cut removed mostly lower-amplitude Miras and
semi-regulars with uncertain DR3 light curves, not YSOs.

## Membership

**Not all are in our DR4 Mira candidate catalogue.** That catalogue is `gaia_dr4_large_amplitude_mira_candidates_delta_g_0.3.csv`,
the DR4 LPVs with dominant G semi-amplitude ΔG ≥ 0.3.
- {k(inc)} are in it.
- {k(~inc)} are not, because the DR4 light curves do not meet its definition:
  - {k(out_c.amp_g_dom_dr4 < 0.3)} have DR4 ΔG < 0.3 (median {out_c.amp_g_dom_dr4[out_c.amp_g_dom_dr4 < 0.3].median():.2f});
  - {k(out_c.amp_g_dom_dr4.isna())} have no DR4 light-curve model.
- None is in the DR3 Mira catalogue (`gaia_dr3_lpv_mira.csv`), which applied the DR3 score cut.

**Region:** field {reg.get('field', 0):,}, LMC {reg.get('LMC', 0):,}, SMC {reg.get('SMC', 0):,}, Magellanic outskirts
{reg.get('MC_outskirts', 0):,}. The Magellanic stars never enter the Galactic samples.

## Line-of-sight velocities

The velocities come from mira_lc's DR4 LPV velocity release v2 (`dr4_lpv_vlos_v2_20261204`). It uses the same O-rich pipeline as our
Mira catalogue.
- In the release: {k(inl)}.
- With a reliable velocity (`flag` = 0): **{k(rel)}**; {k(rel & fld)} of them in the field.
- Not in the release: {k(~inl)}, mostly the stars with DR4 ΔG ≤ 0.3, below the release's own amplitude cut.
- Reliability is as good as our catalogue's at G_RVS < 13 and 7–8 points lower at 13–14.5. None is reliable at G_RVS ≥ 14.5.

**What they would add,** with the same distances and cuts as our catalogue:

| sample | added | ours |
|---|---|---|
| Galactic 6D | {k(t.in_galactic_6d_sample)} | 49,373 |
| modelling, R < 8 kpc | {k(t.in_modelling_R8)} | 41,107 |
| modelling, R < 8 kpc and log P ≤ 2.6 | {k(t.in_modelling_R8_logp_le_2p6)} | 34,990 |

Their median distance error is {100 * np.nanmedian(np.log(10) / 5 * t.dm_err[t.in_galactic_6d_sample]):.1f}% (ours 12.3%).

## Columns

| column | meaning |
|---|---|
| `dr3_source_id`, `dr4_source_id` | Gaia ids (int64; read them as integers, never as floats) |
| `ra`, `dec`, `l`, `b`, `parallax`, `pmra`, `pmdec` (+ errors), `ruwe` | Gaia DR4 astrometry |
| `region` | LMC (< 8°), SMC (< 6°), field (outside 12° of the LMC and 6° of the SMC), MC_outskirts |
| `period_dr3`, `amplitude_dr3`, `best_class_score_dr3` | Gaia DR3 LPV period, G semi-amplitude, classifier score |
| `xp_class` | Sanders & Matsunaga (2023) XP class (0 = O-rich) |
| `dr4_classifier_row`, `classifier_best_class_name`, `classifier_best_class_prob`, `prob_lpv`, `prob_m`, `prob_yso` | Gaia DR4 classifier |
| `period_dr4_dominant`, `amp_g_dom_dr4` | DR4 fundamental period with the largest G semi-amplitude, and that semi-amplitude |
| `j_m`, `ks_m` (+ `msigcom`), `ph_qual` | 2MASS, via the DR4 → DR3 neighbour cross-match |
| `in_dr4_mira_candidate_catalogue`, `in_lpv_vlos_release` | membership |
| `g_rvs`, `v0`, `e_v0`, `flag`, `reliable_v0`, `chem_rvs` | velocity release: systemic velocity, accuracy, flags, chemistry from the RVS spectrum |
| `period_used`, `dm`, `dm_err`, `d_kpc` | distance from our LMC W = Ks − 0.686 (J − Ks) relation (2MASS A–C only) |
| `x` … `vphi`, `R` | Galactocentric 6D (reliable velocities only; R0 8.122 kpc, the catalogue frame) |
| `in_galactic_6d_sample`, `in_modelling_R8`, `in_modelling_R8_logp_le_2p6` | the sample flags of our catalogue and modelling input |
"""


def main():
    t = build()
    t.to_csv(STEM.with_suffix(".csv"), index=False)
    md = readme(t)
    (STEM.parent / (STEM.name + "_README.md")).write_text(md)
    print(f"wrote {STEM.name}.csv ({len(t):,} rows, {t.shape[1]} columns) and _README.md\n")
    print(md)


if __name__ == "__main__":
    main()
