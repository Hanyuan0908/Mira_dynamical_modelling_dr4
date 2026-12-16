"""Do we have line-of-sight velocities for the Mira candidates that a DR4-classifier YSO cut would readmit? (user, 2026-12-16: "Check if
we have the RV measured for these ~7100 new targets?")

The stars: the 7,117 XP O-rich candidates with 2MASS J, Ks that fail the DR3 cut (best_class_score <= 0.8) but pass the DR4 one
(max(prob_lpv, prob_m) > 0.8), from test_dr4_classifier_score_instead_of_dr3_best_class_score.py.

Checked, per star (ids are int64 throughout; DR4 id = the nearest DR4 counterpart used in that test):
  1. our Mira velocity release v2 (mira_lc dr4_mira_vlos_v2_final_20261203; the RV targets, so they should not be there);
  2. mira_lc's DR4 LPV velocity release v2 (dr4_lpv_vlos_v2_20261204: every DR4 LPV with dominant G semi-amplitude > 0.3 and DR4 epoch
     RVS spectra on disk; same O-rich pipeline, identical V0 for 47,659 of 49,747 common reliable stars): presence, flag bits
     (1 no velocity, 2 weak/unstable peak, 4 implausible, 8 G_RVS >= 14.5, 16 template conflict), G_RVS, spectral chemistry;
  3. why the others are missing: no DR4 counterpart, no DR4 G model, DR4 amp_g_dom <= 0.3, no DR4 epoch RVS, G_RVS;
  4. Gaia DR4's own published radial_velocity_single (valid) for comparison only (it fails on Miras: maser test 2026-12-11, 44.8% of
     valid values off by > 20 km/s);
  5. for the reliable ones: distance with the adopted LMC W(0.686) relation exactly as make_final_mira_6d_catalogue.py (2MASS A-C, DR4
     dominant period), 6D, and how many would enter the Galactic 6D sample and the modelling sample (dm_err < 0.4, R < 8, log P <= 2.6).
Reliability by G_RVS is compared with our current catalogue (Mira release v2, its targets).

Usage: python check_rv_coverage_of_dr4_readmitted_mira_candidates.py
Output: results/rv_coverage_of_dr4_readmitted_mira_candidates.{csv,txt}
"""
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
import astropy.units as u

import test_dr4_classifier_score_instead_of_dr3_best_class_score as T
from make_final_mira_6d_catalogue import REL, mag, sigma_dm, V2 as MIRA_V2
from dr4_mira_6d_and_kinematic_maps_mira_lc_vlos import dr4_dominant_period
from observe import to_galactocentric
from common import ROOT

LPV_V2 = MIRA_V2.parents[1] / "dr4_lpv_vlos_v2_20261204" / "dr4_lpv_vlos_v2.csv"
CAT = T.fx.CAT_DIR
OUT = ROOT / "results" / "rv_coverage_of_dr4_readmitted_mira_candidates"
def nat(x):
    """FITS columns are big-endian; pandas merges need native byte order."""
    x = np.asarray(x)
    return x.astype(x.dtype.newbyteorder("="))


GBINS = [(-np.inf, 11), (11, 12), (12, 13), (13, 14), (14, 14.5), (14.5, np.inf)]


def readmitted():
    d = T.dr3_candidates()
    d = d.merge(T.one_row_per_dr3(pd.read_csv(T.ARCHIVE_CSV, low_memory=False)), on="dr3_source_id", how="left")
    with fits.open(T.fx.MERGED, memmap=True) as h:
        t = h[1].data
        m2 = pd.DataFrame({"dr3_source_id": np.asarray(t["dr3_source_id"]).astype(np.int64),
                           "dr3_ang": np.asarray(t["dr3_angular_distance_mas"], float),
                           "j_m": np.asarray(t["j_m"], float), "j_msigcom": np.asarray(t["j_msigcom"], float),
                           "ks_m": np.asarray(t["ks_m"], float), "ks_msigcom": np.asarray(t["ks_msigcom"], float),
                           "ph_qual": [q.decode() if isinstance(q, bytes) else str(q) for q in t["ph_qual"]]})
    m2 = m2.sort_values("dr3_ang").drop_duplicates("dr3_source_id").drop(columns="dr3_ang")
    d = d.merge(m2, on="dr3_source_id", how="left")
    sel = ((d.best_class_score <= 0.8) & (np.fmax(d.prob_lpv, d.prob_m) > 0.8) & (d.xp_class == 0)
           & np.isfinite(d.j_m) & np.isfinite(d.ks_m))
    a = d[sel].copy()
    assert str(a.source_id.dtype) == "Int64", a.source_id.dtype   # never float: 19-digit ids lose precision
    a["dr4_id"] = a.source_id                                    # nearest DR4 counterpart
    return a


def gbin_table(g, rel):
    rows = []
    for lo, hi in GBINS:
        m = (g >= lo) & (g < hi)
        rows.append((lo, hi, int(m.sum()), float(rel[m].mean()) if m.any() else np.nan))
    return rows


def main():
    a = readmitted()
    n = len(a)
    L = [f"readmitted XP O-rich candidates with 2MASS J, Ks: {n:,}  (DR4 counterpart: {int(a.dr4_id.notna().sum()):,})"]

    mira = pd.read_csv(MIRA_V2, usecols=["source_id", "flag"])
    in_mira = a.dr3_source_id.isin(mira.source_id) | a.dr4_id.isin(mira.source_id)
    L.append(f"1. in our Mira velocity release v2 (the RV targets): {int(in_mira.sum()):,}")

    lpv = pd.read_csv(LPV_V2, low_memory=False)
    lpv["source_id"] = lpv.source_id.astype(np.int64)
    a = a.merge(lpv.rename(columns={"source_id": "dr4_id_lpv"}), left_on="dr4_id", right_on="dr4_id_lpv", how="left",
                suffixes=("", "_lpv"))
    inl = a.dr4_id_lpv.notna()
    rel = inl & a.flag.eq(0)
    L.append(f"2. in the DR4 LPV velocity release v2: {int(inl.sum()):,}; reliable (flag 0): {int(rel.sum()):,}; "
             f"a velocity at all (v0 finite): {int(np.isfinite(a.v0).sum()):,}")
    fl = a.loc[inl, "flag"].astype(int)
    L.append("   flag bits among the {:,} in the release: ".format(int(inl.sum())) + ", ".join(
        f"bit {b} ({name}) {int(((fl & b) > 0).sum()):,}" for b, name in
        [(1, "no velocity"), (2, "weak/unstable peak"), (4, "implausible"), (8, "G_RVS >= 14.5"), (16, "template conflict")]))
    L.append("   spectral chemistry chem_rvs: " + ", ".join(f"{k} {v:,}" for k, v in a.loc[inl, "chem_rvs"].fillna("none").value_counts().items())
             + "; template set: " + ", ".join(f"{k} {v:,}" for k, v in a.loc[inl, "template_set"].fillna("none").value_counts().items()))
    L.append(f"   below_mira_amp (DR4 dominant dG < 0.45): {int(a.loc[inl, 'below_mira_amp'].astype(str).str.lower().eq('true').sum()):,}")
    # reliability by G_RVS against our catalogue's targets
    full = pd.read_csv(MIRA_V2, usecols=["g_rvs", "flag"])
    L.append("   reliable fraction by G_RVS, readmitted vs our Mira release (its targets):")
    for (lo, hi, nn, f), (_, _, nm, fm) in zip(gbin_table(a.loc[inl, "g_rvs"].values, a.loc[inl, "flag"].eq(0).values),
                                               gbin_table(full.g_rvs.values, full.flag.eq(0).values)):
        L.append(f"     G_RVS {lo:>5} - {hi:<5}: readmitted {nn:5,} stars, {100 * f:5.1f}% reliable | ours {nm:6,} stars, {100 * fm:5.1f}% reliable")

    # 3. why missing
    miss = a[~inl]
    per = dr4_dominant_period(miss.dr4_id.dropna().astype(np.int64))
    per["source_id_dr4"] = per.source_id_dr4.astype("Int64")
    per = per.rename(columns={"amp_g_dom": "amp_dr4", "period_dr4": "period_dr4_model"})
    miss = miss.merge(per, left_on="dr4_id", right_on="source_id_dr4", how="left")
    with fits.open(CAT / "gaiadr4_lpv_photometry_flags.fits", memmap=True) as h:
        sid = np.asarray(h[1].data["source_id"]).astype(np.int64)
        w = np.flatnonzero(np.isin(sid, miss.dr4_id.dropna().astype(np.int64).values))
        fl4 = pd.DataFrame({"dr4_id": pd.array(sid[w], dtype="Int64"), "has_epoch_rvs": nat(h[1].data["has_epoch_rvs"][w]).astype(bool),
                            "has_rvs": nat(h[1].data["has_rvs"][w]).astype(bool)})
    with fits.open(CAT / "gaiadr4_lpv_rvs.fits", memmap=True) as h:
        sid = np.asarray(h[1].data["source_id"]).astype(np.int64)
        w = np.flatnonzero(np.isin(sid, a.dr4_id.dropna().astype(np.int64).values))
        rv4 = pd.DataFrame({"dr4_id": pd.array(sid[w], dtype="Int64"),
                            "grvs4": np.asarray(h[1].data["external_apparent_grvs"][w], float),
                            "rv_gaia": np.asarray(h[1].data["radial_velocity_single"][w], float),
                            "rv_gaia_valid": nat(h[1].data["radial_velocity_single_is_valid"][w]).astype(bool)})
    miss = miss.merge(fl4, on="dr4_id", how="left").merge(rv4, on="dr4_id", how="left")
    no_id = miss.dr4_id.isna()
    no_model = ~no_id & ~np.isfinite(miss.amp_dr4)
    low_amp = ~no_id & np.isfinite(miss.amp_dr4) & (miss.amp_dr4 <= 0.3)
    no_ep = ~no_id & ~no_model & ~low_amp & ~miss.has_epoch_rvs.fillna(False).astype(bool)
    rest = ~(no_id | no_model | low_amp | no_ep)
    L.append(f"3. not in the LPV release: {len(miss):,}. Reasons, first that applies: no DR4 counterpart {int(no_id.sum()):,}; "
             f"no DR4 G model (no period) {int(no_model.sum()):,}; DR4 amp_g_dom <= 0.3 {int(low_amp.sum()):,}; "
             f"no DR4 epoch RVS {int(no_ep.sum()):,}; other {int(rest.sum()):,}")
    if rest.any():
        g = miss.loc[rest, "grvs4"]
        L.append(f"   'other': external_apparent_grvs median {np.nanmedian(g):.2f}; >= 14.5: {int((g >= 14.5).sum()):,}; "
                 f">= 14.0: {int((g >= 14.0).sum()):,}; NaN {int(g.isna().sum()):,}")
    if low_amp.any():
        L.append(f"   DR4 amp_g_dom of the low-amplitude ones: median {miss.loc[low_amp, 'amp_dr4'].median():.2f} "
                 f"(DR3 amplitude median {miss.loc[low_amp, 'amplitude'].median():.2f})")

    # 4. Gaia's own RVs, all 7,117
    a = a.merge(rv4, on="dr4_id", how="left")
    L.append(f"4. Gaia DR4 radial_velocity_single valid: {int(a.rv_gaia_valid.fillna(False).astype(bool).sum()):,} of {n:,} "
             f"(not used: on masers 44.8% of valid values are > 20 km/s off; ours 1.3%)")

    # 5. what the reliable ones would add to the 6D and modelling samples
    r = REL["lmc686"]
    g = a[rel.values].copy()
    q = g.ph_qual.fillna("XXX").astype(str)
    jk_ok = (q.str[0].isin(list("ABC")) & q.str[2].isin(list("ABC"))).to_numpy()
    # the release's DR4 dominant period (period_lpv after the merge); `period` is the DR3 one from readmitted(), which the first
    # run of 2026-12-16 used by mistake (6D 3,336 / R < 8 2,832 instead of 3,338 / 2,841)
    lp = np.log10(g.period_lpv.astype(float).to_numpy())
    W = np.where(jk_ok, g.ks_m - r["e"] * (g.j_m - g.ks_m), np.nan)
    dm = W - mag(r, lp)
    dm_err = np.sqrt(sigma_dm(r, lp) ** 2 + ((1 + r["e"]) * g.ks_msigcom.fillna(0.03)) ** 2 + (r["e"] * g.j_msigcom.fillna(0.03)) ** 2)
    dk = 10 ** (dm / 5 - 2)
    c = SkyCoord(ra=g.ra.to_numpy() * u.deg, dec=g.dec.to_numpy() * u.deg, pm_ra_cosdec=g.pmra.to_numpy() * u.mas / u.yr,
                 pm_dec=g.pmdec.to_numpy() * u.mas / u.yr).galactic
    has = np.isfinite(dk) & np.isfinite(c.pm_b.value) & np.isfinite(g.v0.to_numpy())
    x, y, z, vx, vy, vz = (np.full(len(g), np.nan) for _ in range(6))
    x[has], y[has], z[has], vx[has], vy[has], vz[has] = to_galactocentric(
        g.l.to_numpy()[has], g.b.to_numpy()[has], dk[has], c.pm_l_cosb.to_value(u.mas / u.yr)[has], c.pm_b.to_value(u.mas / u.yr)[has],
        g.v0.to_numpy()[has])
    R = np.hypot(x, y)
    lmc = g.lmc_aperture.astype(str).str.lower().eq("true").to_numpy()
    gc = g.gc_cluster.notna().to_numpy()
    in6d = has & ~lmc & ~gc & (dk < 30)
    model = in6d & (dm_err < 0.4) & (R < 8)
    model26 = model & (lp <= 2.6)
    L.append(f"5. reliable readmitted stars: {len(g):,}; 2MASS A-C (distance): {int(jk_ok.sum()):,}; Galactic 6D: {int(in6d.sum()):,} "
             f"(ours 49,373, +{100 * in6d.sum() / 49373:.1f}%); modelling R < 8: {int(model.sum()):,} (ours 41,107, "
             f"+{100 * model.sum() / 41107:.1f}%); R < 8 and log P <= 2.6: {int(model26.sum()):,} (ours 34,990, "
             f"+{100 * model26.sum() / 34990:.1f}%)")
    L.append(f"   their median d_err/d {np.nanmedian(np.log(10) / 5 * dm_err[in6d]) * 100:.1f}% (ours 12.3%); "
             f"R < 5 among the modelling ones: {int((model26 & (R < 5)).sum()):,}")
    pd.DataFrame({"dr3_source_id": a.dr3_source_id.values, "dr4_source_id": a.dr4_id.values,
                  "in_lpv_release": inl.values, "reliable_v0": rel.values}).to_csv(OUT.with_suffix(".csv"), index=False)
    txt = "\n".join(L)
    OUT.with_suffix(".txt").write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
