"""Can the YSO cut of the Mira selection use the Gaia DR4 classifier instead of DR3's best_class_score > 0.8, without changing
our catalogue significantly? (user, 2026-12-16: "we still say we use DR3 classification score to remove YSO, but can you check if we
can switch that to DR4 without changing our catalogue significantly? What the classification score column called in DR4?")

DR3 cut (mira_lc/scripts/zs23_mira_selection.py, VARIANT=xp035): gaiadr3.vari_classifier_result.best_class_score > 0.8, applied after
80 < P < 1000 d and amplitude >= 0.35 (95,921 -> 82,978 stars).

DR4 table gaiadr4.vari_classifier_result (Chornay et al. 2026, DPACP-258, Sect. 7): one row per (source_id, classifier_name), with
classifier_name Ovr / OvrCv / Multiclass / MulticlassCv; classifier_best_class_name and classifier_best_class_prob (the DR3 best class
and its score, renamed; filled for Ovr and OvrCv only); used_in_training; prob_<class> for 48 classes (raw one-versus-rest scores, not
normalised). Mira (M) is a subtype of LPV. As the DR4 LPV catalogue does (Mowlavi et al. 2026, Sect. 2.1), the OvrCv row is used for
training sources and the Ovr row otherwise.

Candidate DR4 cuts, compared with the DR3 one on the same stars:
  best_lpv_m_0.8   classifier_best_class_name in (LPV, M) and classifier_best_class_prob > 0.8   (the literal DR3 analogue)
  max_lpv_m_0.8    max(prob_lpv, prob_m) > 0.8
  prob_lpv_0.8     prob_lpv > 0.8
  prob_yso_lt_0.5  prob_yso < 0.5   (a direct YSO veto)
Reported: how many of the 95,921 pass each; how many of our stars each would REMOVE (XP O-rich targets 65,548; final catalogue 52,665;
Galactic 6D 49,373; modelling R < 8 41,107; log P <= 2.6 34,990), and how many stars the DR3 cut removed that each would ADD BACK (with
an XP O-rich class and 2MASS J, Ks, i.e. stars that would enter the target list).

DR3 -> DR4 ids: the local DR4 LPV x 2MASS file (nearest DR3 neighbour < 200 mas per DR4 LPV); DR3 ids not found there are looked up in
gaiadr4.dr3_neighbourhood. The archive is queried as the logged-in user (fetch_dr4_lpv_2mass.session; credentials never printed).

Usage: python test_dr4_classifier_score_instead_of_dr3_best_class_score.py fetch     (~minutes; writes the csv below)
       python test_dr4_classifier_score_instead_of_dr3_best_class_score.py analyse
Output: data/gaia_dr4_vari_classifier_result_for_dr3_mira_candidates_amplitude_0p35.csv (archive rows),
        results/dr4_classifier_score_instead_of_dr3_best_class_score.{csv,txt}
"""
import io
import sys
import time

import h5py
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.table import Table

sys.argv, _argv = sys.argv[:1], sys.argv          # fetch_dr4_lpv_2mass parses nothing at import, but be safe
import fetch_dr4_lpv_2mass as fx
sys.argv = _argv
from common import ROOT

LC = ROOT.parent / "mira_lc" / "data" / "mira_sel"
ARCHIVE_CSV = ROOT / "data" / "gaia_dr4_vari_classifier_result_for_dr3_mira_candidates_amplitude_0p35.csv"
OUT = ROOT / "results" / "dr4_classifier_score_instead_of_dr3_best_class_score"
CATALOGUE = ROOT / "data" / "gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation.csv"
MODEL_FILE = ROOT / "mock" / "gaia_dr4_mira_lmcw0686_observed_R8.hdf5"
MODEL_MASK = ROOT / "results" / "dr4_mira_masks" / "gaia_dr4_mira_lmcw0686_observed_R8__logp_le_2p6.npy"
COLS = ("c.classifier_name, c.classifier_best_class_name, c.classifier_best_class_prob, c.used_in_training, "
        "c.prob_lpv, c.prob_m, c.prob_yso, c.prob_other")


def dr3_candidates():
    """The xp035 selection up to (not including) the score cut: 95,921 stars, with the DR3 score and XP class."""
    lpv = pd.read_parquet(LC / "vari_long_period_variable.parquet").merge(
        pd.read_parquet(LC / "vari_classifier_result_lpv.parquet"), on="source_id", how="left")
    P = 1 / lpv.frequency
    d = lpv[lpv.frequency.notna() & (P > 80) & (P < 1000) & (lpv.amplitude >= 0.35)].copy()
    d["period"] = 1 / d.frequency
    sm = fits.getdata(LC / "sm23" / "gaia_dr3_lpv_classifications.fits")
    sm = pd.DataFrame({c: np.asarray(sm[c]).astype(np.asarray(sm[c]).dtype.newbyteorder("=")) for c in
                       ("source_id", "is_cstar_highamp_xpspectrum", "is_cstar_xpspectrum")})
    d = d.merge(sm, on="source_id", how="left")
    hi, lo = d.is_cstar_highamp_xpspectrum.fillna(-1), d.is_cstar_xpspectrum.fillna(-1)
    d["xp_class"] = np.where(hi >= 0, hi, lo).astype(int)          # 0 O-rich, 1 C-rich, -1 no XP spectrum (as zs23_mira_selection.py)
    return d.rename(columns={"source_id": "dr3_source_id"})


def submit(s, query, upload=None):
    """Async archive job (with an optional uploaded VOTable 'ids'); returns the result as a DataFrame."""
    while True:
        data = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "PHASE": "run", "QUERY": query}
        files = None
        if upload is not None:
            buf = io.BytesIO()
            Table.from_pandas(upload).write(buf, format="votable")
            data["UPLOAD"] = "ids,param:ids"
            files = {"ids": ("ids.xml", buf.getvalue(), "application/x-votable+xml")}
        r = s.post(f"{fx.BASE}/tap/async", data=data, files=files, allow_redirects=False, timeout=300)
        loc = r.headers.get("Location")
        if not loc:
            raise RuntimeError(f"submit failed: HTTP {r.status_code}: {r.text[:300]!r}")
        print(f"  job {loc}", flush=True)
        while (phase := s.get(f"{loc}/phase", timeout=60).text.strip()) not in ("COMPLETED", "ERROR", "ABORTED"):
            time.sleep(fx.WAIT)
        if phase != "COMPLETED":
            raise RuntimeError(f"job {phase}: {s.get(f'{loc}/error', timeout=60).text[:400]!r}")
        res = s.get(f"{loc}/results/result", timeout=600)
        try:
            s.post(loc, data={"ACTION": "DELETE"}, timeout=60)
        except Exception:
            pass
        return pd.read_csv(io.StringIO(res.text))


def fetch():
    d = dr3_candidates()
    print(f"DR3 candidates before the score cut: {len(d):,} (cutflow_xp035: 95,921)")
    with fits.open(fx.MERGED, memmap=True) as h:
        t = h[1].data
        loc = pd.DataFrame({"source_id": np.asarray(t["source_id"]).astype(np.int64),
                            "dr3_source_id": np.asarray(t["dr3_source_id"]).astype(np.int64),
                            "angular_distance": np.asarray(t["dr3_angular_distance_mas"], dtype=float)})
    # INNER merge: a left merge leaves NaN for unmatched rows, turns source_id into float64 and rounds the 19-digit ids (the first
    # fetch of 2026-12-16 did exactly that: 72,115 of 111,550 uploaded DR4 ids were rounded and matched nothing, some matched the
    # wrong star). Ids must never pass through float.
    have = d[["dr3_source_id"]].merge(loc, on="dr3_source_id", how="inner")
    assert have.source_id.dtype == np.int64 and have.dr3_source_id.dtype == np.int64
    assert np.isin(have.source_id.values, loc.source_id.values).all()
    miss = d.loc[~d.dr3_source_id.isin(have.dr3_source_id), ["dr3_source_id"]].drop_duplicates()
    print(f"DR4 id from the local DR4 LPV x 2MASS file: {have.dr3_source_id.nunique():,}; to look up in dr3_neighbourhood: {len(miss):,}")
    s = fx.session()
    q1 = (f"SELECT u.source_id, {COLS} FROM TAP_UPLOAD.ids AS u LEFT OUTER JOIN gaiadr4.vari_classifier_result AS c "
          "ON c.source_id = u.source_id AND (c.classifier_name = 'Ovr' OR c.classifier_name = 'OvrCv')")
    a = submit(s, q1, have[["source_id"]].drop_duplicates())
    a = have.merge(a, on="source_id", how="left").assign(id_route="local_lpv_2mass")
    parts = [a]
    if len(miss):
        q2 = ("SELECT u.dr3_source_id, nb.source_id, nb.angular_distance, " + COLS + " FROM TAP_UPLOAD.ids AS u "
              "JOIN gaiadr4.dr3_neighbourhood AS nb ON nb.dr3_source_id = u.dr3_source_id "
              "LEFT OUTER JOIN gaiadr4.vari_classifier_result AS c ON c.source_id = nb.source_id "
              "AND (c.classifier_name = 'Ovr' OR c.classifier_name = 'OvrCv') WHERE nb.angular_distance < 200")
        b = submit(s, q2, miss).assign(id_route="dr3_neighbourhood")
        parts.append(b)
    out = pd.concat(parts, ignore_index=True)
    out.to_csv(ARCHIVE_CSV, index=False)
    print(f"wrote {len(out):,} rows -> {ARCHIVE_CSV.relative_to(ROOT)}")


def one_row_per_dr3(arch):
    """Nearest DR4 counterpart per DR3 id; its OvrCv row if it is a training source, else its Ovr row."""
    arch = arch.copy()
    arch["train"] = arch.used_in_training.astype(str).str.lower().eq("true")
    is_cv = arch.classifier_name.eq("OvrCv")
    trained = arch.groupby("source_id").train.transform("any")
    arch = arch[(is_cv & trained) | (arch.classifier_name.eq("Ovr") & ~trained) | arch.classifier_name.isna()]
    arch = arch.sort_values(["dr3_source_id", "angular_distance"]).drop_duplicates("dr3_source_id")
    # nullable Int64: a later LEFT merge onto all 95,921 DR3 ids (138 have no DR4 counterpart) would otherwise turn the 19-digit
    # DR4 ids into float64 and round them (it did, in the first RV-coverage run of 2026-12-16)
    arch["source_id"] = arch["source_id"].astype("Int64")
    return arch


def analyse():
    d = dr3_candidates()
    arch = one_row_per_dr3(pd.read_csv(ARCHIVE_CSV))
    d = d.merge(arch, on="dr3_source_id", how="left")
    x = pd.read_csv(LC / "mira_candidates_xp035.csv", usecols=["source_id", "C_or_O", "j_m", "ks_m"])
    # 2MASS from the DR4 LPV x 2MASS file (via DR3 neighbours): the mira_lc 2MASS files were fetched only for stars that PASSED the
    # DR3 score cut (0% coverage of the rejected ones), which made the first "added back, XP O-rich + 2MASS" count 0
    with fits.open(fx.MERGED, memmap=True) as h:
        t = h[1].data
        tm = pd.DataFrame({"dr3_source_id": np.asarray(t["dr3_source_id"]).astype(np.int64),
                           "ok": np.isfinite(np.asarray(t["j_m"], float)) & np.isfinite(np.asarray(t["ks_m"], float))})
    d["has_2mass"] = d.dr3_source_id.isin(tm.dr3_source_id[tm.ok])
    cat = pd.read_csv(CATALOGUE, usecols=["source_id", "in_galactic_6d_sample", "logp"])
    with h5py.File(MODEL_FILE) as f:
        mod_ids = f["source_id"][:].astype(np.int64)
    mask = np.load(MODEL_MASK)
    sets = {
        "XP O-rich targets": set(x.source_id[x.C_or_O == "O"]),
        "final catalogue (reliable RV)": set(cat.source_id),
        "Galactic 6D sample": set(cat.source_id[cat.in_galactic_6d_sample]),
        "modelling, R < 8": set(mod_ids),
        "modelling, R < 8, log P <= 2.6": set(mod_ids[mask]),
    }
    name = d.classifier_best_class_name.fillna("")
    cuts = {
        "DR3: best_class_score > 0.8": d.best_class_score > 0.8,
        "DR4: best class LPV or M, classifier_best_class_prob > 0.8": name.isin(["LPV", "M"]) & (d.classifier_best_class_prob > 0.8),
        "DR4: max(prob_lpv, prob_m) > 0.8": np.fmax(d.prob_lpv, d.prob_m) > 0.8,
        "DR4: prob_lpv > 0.8": d.prob_lpv > 0.8,
        "DR4: prob_yso < 0.5": d.prob_yso < 0.5,
    }
    lines = [f"DR3 candidates before the score cut (80 < P < 1000 d, amplitude >= 0.35): {len(d):,}",
             f"  with a DR4 counterpart and classifier row: {int(d.prob_lpv.notna().sum()):,}; route: "
             + ", ".join(f"{k} {v:,}" for k, v in d.id_route.value_counts().items()),
             f"  OvrCv (training) rows used: {int(d.classifier_name.eq('OvrCv').sum()):,}",
             f"  DR3 best_class_name: " + ", ".join(f"{k} {v:,}" for k, v in d.best_class_name.value_counts().items()),
             f"  DR4 classifier_best_class_name (top 8): " + ", ".join(f"{k or 'none'} {v:,}" for k, v in name.value_counts().head(8).items()),
             ""]
    dr3 = cuts["DR3: best_class_score > 0.8"]
    rows = []
    for cname, c in cuts.items():
        c = c.fillna(False).astype(bool)
        r = dict(cut=cname, pass_of_95921=int(c.sum()),
                 agree_with_dr3=float((c == dr3).mean()))
        for sname, ids in sets.items():
            inset = d.dr3_source_id.isin(ids)
            r[f"removed from {sname}"] = int((inset & ~c).sum())
            r[f"N {sname}"] = int(inset.sum())
        add = c & ~dr3
        r["added back (DR3 failed)"] = int(add.sum())
        r["added back, XP O-rich + 2MASS"] = int((add & (d.xp_class == 0) & d.has_2mass).sum())
        rows.append(r)
    t = pd.DataFrame(rows)
    t.to_csv(OUT.with_suffix(".csv"), index=False)
    for r in rows:
        lines.append(f"{r['cut']}: pass {r['pass_of_95921']:,} of {len(d):,}; same decision as DR3 for {100 * r['agree_with_dr3']:.1f}%")
        for sname in sets:
            n, k = r[f"N {sname}"], r[f"removed from {sname}"]
            lines.append(f"    removes {k:,} of {n:,} ({100 * k / max(n, 1):.2f}%) from the {sname}")
        lines.append(f"    adds back {r['added back (DR3 failed)']:,} that the DR3 cut removed, "
                     f"{r['added back, XP O-rich + 2MASS']:,} of them XP O-rich with 2MASS J, Ks")
    # what the DR3 cut removed, seen by the DR4 classifier
    rem = d[~dr3]
    lines += ["", f"The {len(rem):,} stars the DR3 cut removed, in DR4: best class "
              + ", ".join(f"{k or 'none'} {v:,}" for k, v in rem.classifier_best_class_name.fillna("").value_counts().head(8).items()),
              f"  median prob_lpv {rem.prob_lpv.median():.3f}, prob_m {rem.prob_m.median():.3f}, prob_yso {rem.prob_yso.median():.3f}; "
              f"prob_yso > 0.5: {int((rem.prob_yso > 0.5).sum()):,}",
              f"Kept by DR3: median prob_lpv {d[dr3].prob_lpv.median():.3f}, prob_m {d[dr3].prob_m.median():.3f}, "
              f"prob_yso {d[dr3].prob_yso.median():.3f}; prob_yso > 0.5: {int((d[dr3].prob_yso > 0.5).sum()):,}"]
    txt = "\n".join(lines)
    OUT.with_suffix(".txt").write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    {"fetch": fetch, "analyse": analyse}[sys.argv[1]]()
