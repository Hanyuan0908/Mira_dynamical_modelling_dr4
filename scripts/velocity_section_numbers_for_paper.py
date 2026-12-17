"""Numbers for the paper's Sect. 2.2 (line-of-sight velocities from Gaia DR4 epoch RVS spectra) for the NEW sample (the DR4-classifier
selection: catalogue + DR4-readmitted stars; user, 2026-12-17: "In section 2.2, we will describe how we get radial velocity for the Mira
variable sample we constructed in section 2.1 using the new epoch RVS spectrum in Gaia DR4 ... include only the necessary content").

Counted:
  1. the 72,515 XP O-rich candidates (Sect. 2.1, mira_selection_cutflow_dr3_score_vs_dr4_classifier.py): how many have DR4 epoch RVS
     spectra (all_source_flags has_epoch_rvs, through the nearest DR4 counterpart), how many were measured, how many are reliable in the
     catalogue the analysis uses (old stars: mira_lc Mira release v2; readmitted stars: mira_lc LPV release v2);
  2. stars of the catalogue outside the 72,515 (maser / globular-cluster Miras added to the RV targets as calibrators);
  3. the consistency of the two releases: the old stars' reliable velocities that the LPV release v2 would flag (bit 8: G_RVS >= 14.5;
     bit 16: ambiguous chemistry with templates disagreeing by > 10 km/s), and how many of them are in the 6D and modelling samples;
  4. G_RVS of the reliable stars.
Usage: python velocity_section_numbers_for_paper.py
Output: results/velocity_section_numbers_for_paper.txt
"""
import h5py
import numpy as np
import pandas as pd
from astropy.io import fits

import test_dr4_classifier_score_instead_of_dr3_best_class_score as T
from common import ROOT, DATA_DIR

REL = ROOT.parent / "mira_lc" / "data" / "dr4_rv" / "release"
MIRA_V2 = REL / "dr4_mira_vlos_v2_final_20261203" / "dr4_mira_vlos_v2.csv"
LPV_V2 = REL / "dr4_lpv_vlos_v2_20261204" / "dr4_lpv_vlos_v2.csv"
CAT = DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation_plus_dr4_readmitted.csv"
READM = DATA_DIR / "gaia_dr4_mira_candidates_readmitted_by_dr4_classifier.csv"
MOD = ROOT / "mock/gaia_dr4_mira_lmcw0686_observed_R8_plus_dr4_readmitted.hdf5"
MASK = ROOT / "results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8_plus_dr4_readmitted__logp_le_2p6.npy"
OUT = ROOT / "results" / "velocity_section_numbers_for_paper.txt"


def main():
    L = []
    # 1. the new XP O-rich set, as in the cut-flow script
    d = T.dr3_candidates()
    d = d.merge(T.one_row_per_dr3(pd.read_csv(T.ARCHIVE_CSV, low_memory=False)), on="dr3_source_id", how="left")
    dr4cut = (np.fmax(d.prob_lpv, d.prob_m) > 0.8).fillna(False).values
    x = pd.read_csv(T.LC / "mira_candidates_xp035.csv", usecols=["source_id", "C_or_O"])
    old_o = set(x.source_id[x.C_or_O == "O"])
    keep_old = set(d.dr3_source_id[dr4cut]) & old_o
    ra = pd.read_csv(READM, usecols=["dr3_source_id", "dr4_source_id", "in_lpv_vlos_release", "reliable_v0", "g_rvs"],
                     dtype={"dr3_source_id": np.int64, "dr4_source_id": np.int64})
    new_set = keep_old | set(ra.dr3_source_id)
    L.append(f"new XP O-rich set: {len(new_set):,} (old kept by the DR4 cut {len(keep_old):,} + readmitted {len(ra):,})")
    # DR4 ids: nearest DR4 LPV counterpart for the old ones (DR4 x 2MASS file), exact for the readmitted
    with fits.open(T.fx.MERGED, memmap=True) as h:
        t = h[1].data
        m2 = pd.DataFrame({"dr3_source_id": np.asarray(t["dr3_source_id"]).astype(np.int64),
                           "sid4": np.asarray(t["source_id"]).astype(np.int64),
                           "ang": np.asarray(t["dr3_angular_distance_mas"], float)})
    near = m2.sort_values("ang").drop_duplicates("dr3_source_id")[["dr3_source_id", "sid4"]]
    ids = pd.DataFrame({"dr3_source_id": np.array(sorted(new_set), dtype=np.int64)})
    ids = ids.merge(near, on="dr3_source_id", how="inner")
    ra_ids = ra[["dr3_source_id", "dr4_source_id"]].rename(columns={"dr4_source_id": "sid4"})
    ids = pd.concat([ids[~ids.dr3_source_id.isin(ra_ids.dr3_source_id)], ra_ids]).drop_duplicates("dr3_source_id")
    assert ids.sid4.dtype == np.int64
    with fits.open(T.fx.CAT_DIR / "gaiadr4_lpv_photometry_flags.fits", memmap=True) as h:
        sid = np.asarray(h[1].data["source_id"]).astype(np.int64)
        w = np.flatnonzero(np.isin(sid, ids.sid4.values))
        ep = pd.DataFrame({"sid4": sid[w], "has_epoch_rvs": np.asarray(h[1].data["has_epoch_rvs"][w]).astype(bool)})
    ids = ids.merge(ep, on="sid4", how="left")
    n_ep = int(ids.has_epoch_rvs.fillna(False).sum())
    L.append(f"  with a DR4 LPV counterpart {len(ids):,}; with DR4 epoch RVS spectra {n_ep:,} ({100 * n_ep / len(new_set):.1f}% of the set)")
    # measured / reliable in the catalogue the analysis uses
    cat = pd.read_csv(CAT, low_memory=False, usecols=["source_id", "flag", "g_rvs", "dr4_readmitted", "chem_dr3",
                                                      "maser_mira_like", "gc_cluster", "in_galactic_6d_sample"],
                      dtype={"source_id": np.int64})
    # the combined file stores source_id_dr4 in float notation (precision lost, 2026-12-17); exact DR4 ids come from the original
    # catalogue (old rows) and the readmitted table (new rows)
    orig = pd.read_csv(DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation.csv",
                       usecols=["source_id", "source_id_dr4"], dtype={"source_id": np.int64, "source_id_dr4": "Int64"})
    exact4 = pd.concat([orig, ra[["dr3_source_id", "dr4_source_id"]].rename(columns={"dr3_source_id": "source_id",
                                                                                     "dr4_source_id": "source_id_dr4"})])
    exact4 = exact4.drop_duplicates("source_id")
    exact4["source_id_dr4"] = exact4.source_id_dr4.astype("Int64")
    cat = cat.merge(exact4, on="source_id", how="left")
    assert str(cat.source_id_dr4.dtype) == "Int64"
    mira = pd.read_csv(MIRA_V2, usecols=["source_id", "flag", "g_rvs", "n_transits"])
    lpv = pd.read_csv(LPV_V2, low_memory=False, usecols=["source_id", "flag", "g_rvs", "n_transits", "template_set", "chem_rvs"])
    lpv["source_id"] = lpv.source_id.astype(np.int64)
    old_meas = mira[mira.source_id.isin(keep_old)]
    L.append(f"  old part ({len(keep_old):,}): measured in the Mira release {len(old_meas):,}, reliable {int(old_meas.flag.eq(0).sum()):,}")
    L.append(f"  readmitted part ({len(ra):,}): measured in the LPV release {int(ra.in_lpv_vlos_release.sum()):,}, reliable "
             f"{int(ra.reliable_v0.sum()):,}")
    cat_rel = cat[cat.flag.eq(0)]
    in_set = cat_rel.source_id.isin(new_set)
    # duplicates were dropped when the readmitted stars were appended (DR3 or DR4 id already present)
    L.append(f"  reliable catalogue rows in the set: {int(in_set.sum()):,}; outside it: {int((~in_set).sum()):,} "
             f"(maser-like {int(cat_rel[~in_set].maser_mira_like.astype(str).str.lower().eq('true').sum()):,}, GC "
             f"{int(cat_rel[~in_set].gc_cluster.notna().sum()):,}, DR3-score-only stars failing the DR4 cut "
             f"{int(cat_rel[~in_set].source_id.isin(set(d.dr3_source_id[~dr4cut])).sum()):,})")
    meas = pd.concat([old_meas[["n_transits"]], lpv[lpv.source_id.isin(ra.dr4_source_id)][["n_transits"]]])
    L.append(f"  transits per measured star of the set: median {meas.n_transits.median():.0f} (16-84% "
             f"{meas.n_transits.quantile(.16):.0f}-{meas.n_transits.quantile(.84):.0f}); total {int(meas.n_transits.sum()):,}")
    # 4. G_RVS of the reliable stars of the set
    g = cat_rel[in_set].g_rvs
    L.append("  reliable stars of the set by G_RVS: " + ", ".join(
        f"{lo}-{hi} {int(((g >= lo) & (g < hi)).sum()):,}" for lo, hi in [(0, 11), (11, 12), (12, 13), (13, 14), (14, 14.5), (14.5, 99)]))
    # 3. consistency: old reliable stars that the LPV release would flag
    o = cat_rel[~cat_rel.dr4_readmitted.astype(bool)].copy()
    lp2 = lpv.rename(columns={"source_id": "source_id_dr4", "flag": "flag_lpv", "g_rvs": "g_rvs_lpv", "n_transits": "nt_lpv"})
    lp2["source_id_dr4"] = lp2.source_id_dr4.astype("Int64")
    n0 = len(o)
    o = o.merge(lp2, on="source_id_dr4", how="left")
    assert len(o) == n0 == 52665, (len(o), n0)
    with h5py.File(MOD) as f:
        mod_ids = f["source_id"][:].astype(np.int64)
    mask = np.load(MASK)
    in6, inm = o.in_galactic_6d_sample.astype(bool), o.source_id.isin(mod_ids[mask])
    fl = o.flag_lpv
    for lab, s in [("in the LPV release", fl.notna()), ("LPV flag != 0", fl.notna() & fl.ne(0)),
                   ("  bit 8 (G_RVS >= 14.5)", fl.notna() & (fl.fillna(0).astype(int) & 8 > 0)),
                   ("  bit 16 (template conflict)", fl.notna() & (fl.fillna(0).astype(int) & 16 > 0)),
                   ("  bit 2/4/1 (measurement)", fl.notna() & (fl.fillna(0).astype(int) & 7 > 0)),
                   ("measured with carbon templates in the LPV release", o.template_set.eq("carbon")),
                   ("G_RVS >= 14.5 (Mira release value)", o.g_rvs >= 14.5)]:
        L.append(f"  old reliable stars ({len(o):,}) {lab}: {int(s.sum()):,}; in the 6D sample {int((s & in6).sum()):,}; "
                 f"in the modelled sample (R < 8, log P <= 2.6) {int((s & inm).sum()):,}")
    txt = "\n".join(L)
    OUT.write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
