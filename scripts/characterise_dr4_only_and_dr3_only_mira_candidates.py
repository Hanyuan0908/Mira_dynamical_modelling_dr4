"""Who are the stars on which the DR3-based Mira candidate list and the pure-DR4 selection disagree
(compare_dr3_based_and_pure_dr4_mira_selection.py)? For the user's final-catalogue request (2026-12-17).

Groups (same definitions and int64 matching as that script):
  DR4-only  pass 80 < P < 1000 d and A >= 0.35 mag with the DR4 dominant-fundamental values but are not in the DR3-based list;
  DR3-only  in the DR3-based list (95,921) but fail the same cuts with DR4 values, or have no DR4 LPV row.
Reported per group:
  sky: LMC (within 10 deg of (80.89, -69.76)), SMC (within 6 deg of (13.19, -72.83)), inner Galaxy (|l| < 30, |b| < 10), rest; rough
  apertures, for orientation only;
  G (phot_g_mean_mag), epoch RVS available (has_epoch_rvs);
  velocity release v3 (dr4_vlos_v3.csv, keyed by DR4 source_id): measured, reliable (flag == 0);
  DR4 RP-spectra chemistry (chemical_type);
  for DR3-only: how many are in the analysis samples (Galactic 6D 52,690; modelled 37,447).
  Also the amplitude definitions: DR3 `amplitude` vs DR4 dominant-term model_g_amplitude and half the DR4 trimmed G range
  (vari_summary trimmed_range_mag_g_fov / 2) for the stars in both lists.
Usage: python characterise_dr4_only_and_dr3_only_mira_candidates.py
Output: results/characterise_dr4_only_and_dr3_only_mira_candidates.txt
"""
import h5py
import numpy as np
import pandas as pd
from astropy.io import fits

import test_dr4_classifier_score_instead_of_dr3_best_class_score as T
import fetch_dr4_lpv_2mass as fx
from common import ROOT, DATA_DIR

OUT = ROOT / "results" / "characterise_dr4_only_and_dr3_only_mira_candidates.txt"
V3 = ROOT.parent / "mira_lc/data/dr4_rv/release/dr4_vlos_v3_20261217/dr4_vlos_v3.csv"
CAT = DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation_plus_dr4_readmitted.csv"
MOD = ROOT / "mock/gaia_dr4_mira_lmcw0686_observed_R8_plus_dr4_readmitted.hdf5"
MASK = ROOT / "results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8_plus_dr4_readmitted__logp_le_2p6.npy"


def read_cols(fname, ids, cols):
    with fits.open(fx.CAT_DIR / fname, memmap=True) as h:
        d = h[1].data
        sid = np.asarray(d["source_id"]).astype(np.int64)
        w = np.flatnonzero(np.isin(sid, np.asarray(ids, np.int64)))
        out = {"sid4": sid[w]}
        for c in cols:
            a = np.asarray(d[c][w])
            out[c] = a.astype(a.dtype.newbyteorder("=")) if a.dtype.byteorder == ">" else a
    return pd.DataFrame(out)


def sep(ra, dec, ra0, dec0):
    r, d, r0, d0 = map(np.radians, (ra, dec, ra0, dec0))
    return np.degrees(np.arccos(np.clip(np.sin(d) * np.sin(d0) + np.cos(d) * np.cos(d0) * np.cos(r - r0), -1, 1)))


def describe(lab, g, v3, L):
    n = len(g)
    lmc = sep(g.ra, g.dec, 80.89, -69.76) < 10
    smc = sep(g.ra, g.dec, 13.19, -72.83) < 6
    lw = ((g.l + 180) % 360) - 180
    inner = (np.abs(lw) < 30) & (np.abs(g.b) < 10) & ~lmc & ~smc
    L.append(f"{lab}: {n:,} stars")
    L.append(f"  sky: LMC {int(lmc.sum()):,}; SMC {int(smc.sum()):,}; inner Galaxy (|l|<30, |b|<10) {int(inner.sum()):,}; rest "
             f"{int((~lmc & ~smc & ~inner).sum()):,}")
    G = g.phot_g_mean_mag
    L.append(f"  G: median {np.nanmedian(G):.2f}; G < 16 {int((G < 16).sum()):,}; 16-18 {int(((G >= 16) & (G < 18)).sum()):,}; >= 18 "
             f"{int((G >= 18).sum()):,}; has_epoch_rvs {int(g.has_epoch_rvs.fillna(False).astype(bool).sum()):,}")
    vv = g.merge(v3, on="sid4", how="inner")
    L.append(f"  in velocity release v3: {len(vv):,}; reliable {int(vv.flag.eq(0).sum()):,} (of which inner Galaxy "
             f"{int((vv.flag.eq(0) & vv.sid4.isin(set(g.sid4[inner].tolist()))).sum()):,}); in_mira_sample {int(vv.in_mira_sample.astype(str).str.lower().eq('true').sum()):,}")
    ct = g.chemical_type.astype(str).str.strip().replace({"": "unclassified", "nan": "unclassified", "None": "unclassified"})
    L.append("  DR4 RP chemistry: " + ", ".join(f"{k} {v:,}" for k, v in ct.value_counts().items()))
    return vv


def main():
    L = []
    # rebuild the two lists exactly as compare_dr3_based_and_pure_dr4_mira_selection.py
    with fits.open(fx.LPV_FILE, memmap=True) as h:
        d = h[1].data
        sid = np.asarray(d["source_id"]).astype(np.int64)
        nf = np.asarray(d["model_phot_num_frequencies"])
        fr = np.asarray(d["model_phot_frequency"])[:, 0::2].astype(np.float64)
        amp = np.asarray(d["model_g_amplitude"])[:, 0::2].astype(np.float64)
        chem = np.asarray(d["chemical_type"]).astype(str)
    am = np.where(np.isfinite(fr) & np.isfinite(amp), amp, -np.inf)
    i = np.argmax(am, axis=1)
    rr = np.arange(len(sid))
    has = (nf > 0) & np.isfinite(am[rr, i])
    dr4 = pd.DataFrame({"sid4": sid, "P4": np.where(has, 1 / fr[rr, i], np.nan), "A4": np.where(has, am[rr, i], np.nan),
                        "chemical_type": chem})
    del fr, amp, am
    sel4 = dr4[(dr4.P4 > 80) & (dr4.P4 < 1000) & (dr4.A4 >= 0.35)]
    with fits.open(fx.MERGED, memmap=True) as h:
        t = h[1].data
        m = pd.DataFrame({"sid4": np.asarray(t["source_id"]).astype(np.int64), "dr3_source_id": np.asarray(t["dr3_source_id"]),
                          "ang": np.asarray(t["dr3_angular_distance_mas"], float)})
    m = m[m.dr3_source_id > 0].copy()
    m["dr3_source_id"] = m.dr3_source_id.astype(np.int64)
    m = m.sort_values("ang").drop_duplicates("sid4").drop_duplicates("dr3_source_id")
    d3 = T.dr3_candidates()[["dr3_source_id", "period", "amplitude"]]
    d3m = d3.merge(m, on="dr3_source_id", how="inner").merge(dr4, on="sid4", how="inner")
    pass4 = (d3m.P4 > 80) & (d3m.P4 < 1000) & (d3m.A4 >= 0.35)
    dr3_only_ids3 = set(d3.dr3_source_id.tolist()) - set(d3m.dr3_source_id[pass4].tolist())
    s4m = sel4.merge(m, on="sid4", how="inner")
    in_list = s4m.dr3_source_id.isin(set(d3.dr3_source_id.tolist()))
    dr4_only_sid4 = (set(sel4.sid4.tolist()) - set(s4m.sid4.tolist())) | set(s4m.sid4[~in_list].tolist())
    L.append(f"DR4-only {len(dr4_only_sid4):,}; DR3-only {len(dr3_only_ids3):,} (as compare_dr3_based_and_pure_dr4_mira_selection.txt: 17,911 / 8,126)")

    v3 = pd.read_csv(V3, usecols=["source_id", "flag", "in_mira_sample", "v0"], dtype={"source_id": np.int64}).rename(columns={"source_id": "sid4"})
    assert v3.sid4.is_unique

    # DR4-only: DR4 properties
    ids = np.array(sorted(dr4_only_sid4), dtype=np.int64)
    a = read_cols("gaiadr4_lpv_astrometry.fits", ids, ["ra", "dec"])
    ph = read_cols("gaiadr4_lpv_photometry_flags.fits", ids, ["phot_g_mean_mag", "has_epoch_rvs"])
    g4 = a.merge(ph, on="sid4", how="inner").merge(dr4[["sid4", "chemical_type", "A4", "P4"]], on="sid4", how="inner")
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    c = SkyCoord(ra=g4.ra.values * u.deg, dec=g4.dec.values * u.deg).galactic
    g4["l"], g4["b"] = c.l.deg, c.b.deg
    describe("DR4-only (pass the DR4 cuts, not in the DR3-based list)", g4, v3, L)

    # DR3-only: map to DR4 where possible
    o = pd.DataFrame({"dr3_source_id": np.array(sorted(dr3_only_ids3), dtype=np.int64)})
    om = o.merge(m[["dr3_source_id", "sid4"]], on="dr3_source_id", how="inner")
    a = read_cols("gaiadr4_lpv_astrometry.fits", om.sid4.values, ["ra", "dec"])
    ph = read_cols("gaiadr4_lpv_photometry_flags.fits", om.sid4.values, ["phot_g_mean_mag", "has_epoch_rvs"])
    g3 = om.merge(a, on="sid4", how="inner").merge(ph, on="sid4", how="inner").merge(dr4[["sid4", "chemical_type"]], on="sid4", how="inner")
    c = SkyCoord(ra=g3.ra.values * u.deg, dec=g3.dec.values * u.deg).galactic
    g3["l"], g3["b"] = c.l.deg, c.b.deg
    L.append(f"DR3-only with a DR4 LPV row: {len(g3):,} (the other {len(o) - len(g3):,} have none)")
    describe("DR3-only (in our list, fail the cuts with DR4 values)", g3, v3, L)
    cat = pd.read_csv(CAT, usecols=["source_id", "in_galactic_6d_sample"], dtype={"source_id": np.int64})
    in6 = set(cat.source_id[cat.in_galactic_6d_sample.astype(str).str.lower().eq("true")].tolist())
    with h5py.File(MOD) as f:
        mod_ids = f["source_id"][:].astype(np.int64)
    modset = set(mod_ids[np.load(MASK)].tolist())
    L.append(f"  of the DR3-only stars: in the Galactic 6D sample {len(dr3_only_ids3 & in6):,} of {len(in6):,}; in the modelled sample "
             f"{len(dr3_only_ids3 & modset):,} of {len(modset):,}")

    # amplitude definitions for the stars in both lists
    both = d3m[pass4 | ~pass4][["dr3_source_id", "sid4", "amplitude", "A4"]]
    vs = read_cols("gaiadr4_lpv_vari_summary.fits", both.sid4.values, ["trimmed_range_mag_g_fov"])
    both = both.merge(vs, on="sid4", how="inner")
    half = both.trimmed_range_mag_g_fov / 2
    L.append(f"amplitudes, DR3-based stars with a DR4 row ({len(both):,}): median DR3 `amplitude` {both.amplitude.median():.3f}; DR4 dominant-term "
             f"model_g_amplitude {both.A4.median():.3f}; half the DR4 trimmed G range {half.median():.3f}; "
             f"median ratio DR4 term / DR3 {np.nanmedian(both.A4 / both.amplitude):.3f}, half range / DR3 {np.nanmedian(half / both.amplitude):.3f}")
    txt = "\n".join(L)
    OUT.write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
