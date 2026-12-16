"""Number of stars after each cut of the O-rich Mira selection, with the YSO cut by the Gaia DR3 score (as built) and by the Gaia DR4
classifier (the new sample: catalogue + DR4-readmitted stars), and the numbers Sect. 2.1 quotes for the new sample (user, 2026-12-16:
"Show me a table (not in the paper) of the number count change after each cut"; "just update the selection cut description and number
counts").

Selection steps (mira_lc zs23_mira_selection.py, VARIANT=xp035; periods and amplitudes are the DR3 catalogue's):
  Gaia DR3 LPV -> has period -> 80 < P < 1000 d -> amplitude >= 0.35 -> YSO cut -> 2MASS J & Ks -> XP class O / C / none.
  YSO cut: DR3 best_class_score > 0.8 | DR4 max(prob_lpv, prob_m) > 0.8 (gaiadr4.vari_classifier_result, Ovr; OvrCv for training sources;
  no DR4 counterpart -> fails).
  2MASS: the mira_lc 2MASS (Gaia DR3 best neighbour) for the stars kept by the DR3 cut, as in the built catalogue; the DR4 LPV x 2MASS
  file (same 2MASS chain via DR4 -> DR3 neighbours) for the DR3-rejected stars, whose mira_lc 2MASS was never fetched.
Catalogue and modelling steps: the built files (old) and their "_plus_dr4_readmitted" versions (new); in the new column the 15 catalogue
stars that fail the DR4 cut are removed (none of them is in the 6D or modelling samples).
Also printed for the text: the DR4 RP-spectrum chemistry of the new XP O-rich set, and the distance-error statistics of the new 6D sample.

Usage: python mira_selection_cutflow_dr3_score_vs_dr4_classifier.py
Output: results/mira_selection_cutflow_dr3_score_vs_dr4_classifier.{csv,txt}
"""
import h5py
import numpy as np
import pandas as pd
from astropy.io import fits

import test_dr4_classifier_score_instead_of_dr3_best_class_score as T
from common import ROOT, DATA_DIR

OUT = ROOT / "results" / "mira_selection_cutflow_dr3_score_vs_dr4_classifier"
CAT_OLD = DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation.csv"
CAT_NEW = DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation_plus_dr4_readmitted.csv"
MOD = {"old": (ROOT / "mock/gaia_dr4_mira_lmcw0686_observed_R8.hdf5",
               ROOT / "results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8__logp_le_2p6.npy"),
       "new": (ROOT / "mock/gaia_dr4_mira_lmcw0686_observed_R8_plus_dr4_readmitted.hdf5",
               ROOT / "results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8_plus_dr4_readmitted__logp_le_2p6.npy")}


def main():
    cf = pd.read_csv(T.LC / "cutflow_xp035.csv")
    top = {r.step: int(r.N) for r in cf.itertuples() if str(r.N).strip().isdigit()}
    d = T.dr3_candidates()
    d = d.merge(T.one_row_per_dr3(pd.read_csv(T.ARCHIVE_CSV, low_memory=False)), on="dr3_source_id", how="left")
    assert len(d) == 95921
    dr3 = (d.best_class_score > 0.8).values
    dr4 = (np.fmax(d.prob_lpv, d.prob_m) > 0.8).fillna(False).values
    tm = (pd.concat([pd.read_parquet(T.LC / f"tmass_phot_{t}.parquet") for t in ("zs23", "extra")]).drop_duplicates("source_id"))
    lc2m = d.dr3_source_id.isin(tm.source_id[tm.j_m.notna() & tm.ks_m.notna()]).values
    with fits.open(T.fx.MERGED, memmap=True) as h:
        t = h[1].data
        m2 = pd.DataFrame({"dr3_source_id": np.asarray(t["dr3_source_id"]).astype(np.int64),
                           "sid4": np.asarray(t["source_id"]).astype(np.int64),
                           "ang": np.asarray(t["dr3_angular_distance_mas"], float),
                           "ok": np.isfinite(np.asarray(t["j_m"], float)) & np.isfinite(np.asarray(t["ks_m"], float))})
    dr4file2m = d.dr3_source_id.isin(m2.dr3_source_id[m2.ok]).values
    tm_old = lc2m
    tm_new = np.where(dr3, lc2m, dr4file2m)           # mira_lc 2MASS where it was fetched (DR3-kept stars), DR4 file otherwise
    x = d.xp_class.values
    rows = [("Gaia DR3 LPV catalogue", top["Gaia DR3 LPV SOS"], top["Gaia DR3 LPV SOS"]),
            ("with a period", top["has period"], top["has period"]),
            ("80 < P < 1000 d", top["80 < P < 1000 d"], top["80 < P < 1000 d"]),
            ("G semi-amplitude >= 0.35 mag", len(d), len(d)),
            ("YSO cut (DR3 score / DR4 classifier)", int(dr3.sum()), int(dr4.sum())),
            ("2MASS J and Ks", int((dr3 & tm_old).sum()), int((dr4 & tm_new).sum()))]
    so, sn = dr3 & tm_old, dr4 & tm_new
    rows += [("  XP O-rich", int((so & (x == 0)).sum()), int((sn & (x == 0)).sum())),
             ("  XP C-rich", int((so & (x == 1)).sum()), int((sn & (x == 1)).sum())),
             ("  no XP class", int((so & (x == -1)).sum()), int((sn & (x == -1)).sum()))]
    assert rows[-3][1] == 65548, rows[-3]
    # catalogue and modelling samples
    co = pd.read_csv(CAT_OLD, usecols=["source_id", "dm_err", "in_galactic_6d_sample"], low_memory=False)
    cn = pd.read_csv(CAT_NEW, usecols=["source_id", "source_id_dr4", "flag", "dm_err", "d_kpc", "d_err_kpc", "logp",
                                       "in_galactic_6d_sample", "dr4_readmitted"], low_memory=False)
    fail4 = set(d.dr3_source_id[~dr4])
    cn = cn[~(cn.source_id.isin(fail4) & ~cn.dr4_readmitted.astype(bool))]
    rel_new = cn[cn.flag.eq(0)]
    g6 = rel_new[rel_new.in_galactic_6d_sample.astype(bool)]
    n_mod = {}
    for k, (f, msk) in MOD.items():
        with h5py.File(f) as h:
            n_mod[k] = (len(h["source_id"]), int(np.load(msk).sum()))
    rows += [("reliable systemic velocity (catalogue)", len(co), len(rel_new)),
             ("  with a distance (2MASS J, Ks quality A-C)", int(co.dm_err.notna().sum()), int(rel_new.dm_err.notna().sum())),
             ("  Galactic 6D sample", int(co.in_galactic_6d_sample.sum()), len(g6)),
             ("modelling input: R < 8 kpc, dm_err < 0.4", n_mod["old"][0], n_mod["new"][0]),
             ("  log P <= 2.6 (modelled)", n_mod["old"][1], n_mod["new"][1])]
    tab = pd.DataFrame(rows, columns=["step", "DR3 score (as built)", "DR4 classifier (new sample)"])
    tab["change"] = tab.iloc[:, 2] - tab.iloc[:, 1]
    tab.to_csv(OUT.with_suffix(".csv"), index=False)
    L = [tab.to_string(index=False), ""]
    # DR4 RP chemistry of the new XP O-rich set (old XP-O kept by the DR4 cut + readmitted)
    xo = d[sn & (x == 0)][["dr3_source_id", "source_id"]].copy()
    near = m2.sort_values("ang").drop_duplicates("dr3_source_id")          # nearest DR4 LPV per DR3 id, as the 2026-12-08 check
    with fits.open(T.fx.LPV_FILE, memmap=True) as h:
        lp = pd.DataFrame({"sid4": np.asarray(h[1].data["source_id"]).astype(np.int64),
                           "chem": np.asarray(h[1].data["chemical_type"]).astype(str)})
    # INNER merges on int64 only: a left merge leaves NaN, makes the 19-digit ids float and matches rounded ids to several stars
    cnt = xo[["dr3_source_id"]].merge(near[["dr3_source_id", "sid4"]], on="dr3_source_id", how="inner").merge(lp, on="sid4", how="inner")
    assert cnt.dr3_source_id.is_unique and cnt.sid4.dtype == np.int64
    ch = cnt.chem.str.strip().replace("", "unclassified").value_counts()
    L.append(f"new XP O-rich set {len(xo):,}: DR4 LPV counterpart (DR4 x 2MASS file route, as the 2026-12-08 check) {len(cnt):,} "
             f"({100 * len(cnt) / len(xo):.1f}%); chemical_type " + ", ".join(f"{k} {v:,} ({100 * v / len(cnt):.1f}%)" for k, v in ch.items()))
    # distance errors of the new 6D sample (text: median, P < 200 d, P > 500 d)
    fe = g6.d_err_kpc / g6.d_kpc
    P = 10 ** g6.logp
    fo = pd.read_csv(CAT_OLD, usecols=["d_kpc", "d_err_kpc", "logp", "in_galactic_6d_sample"], low_memory=False)
    fo = fo[fo.in_galactic_6d_sample.astype(bool)]
    for lab, f_, p_ in [("old 6D", fo.d_err_kpc / fo.d_kpc, 10 ** fo.logp), ("new 6D", fe, P)]:
        L.append(f"{lab}: median d_err/d {100 * f_.median():.1f}%; P < 200 d {100 * f_[p_ < 200].median():.1f}%; "
                 f"P > 500 d {100 * f_[p_ > 500].median():.1f}%")
    txt = "\n".join(L)
    OUT.with_suffix(".txt").write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
