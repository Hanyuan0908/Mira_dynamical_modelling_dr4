"""Does the Mira candidate list we use (period and amplitude cuts on the Gaia DR3 LPV table, then the DR4 classifier YSO cut) equal the
list that the paper's Sect. 2.1 describes, i.e. the same cuts applied to the Gaia DR4 LPV catalogue? Asked implicitly by the user
(2026-12-17), before building the final public Mira candidate catalogue: "contains everything that passes our Mira selection".

DR3-based list (as built; test_dr4_classifier_score_instead_of_dr3_best_class_score.dr3_candidates): DR3 vari_long_period_variable,
  80 < 1/frequency < 1000 d and amplitude >= 0.35 mag -> 95,921 stars (DR3 ids).
Pure-DR4 list: DR4 vari_long_period_variable (gaiadr4_vari_long_period_variable.fits), dominant fundamental period = the
  model_phot_frequency[0::2] entry with the largest model_g_amplitude (as dr4_dominant_period), 80 < P < 1000 d and that semi-amplitude
  >= 0.35 mag (DR4 ids). Stars without a DR4 Fourier model (no period) cannot pass.
Matching DR3 <-> DR4: dr3_source_id of the DR4 LPV x 2MASS file (nearest DR3 neighbour per DR4 source, gaiadr4_lpv_2mass_psc.fits),
  int64 throughout, inner merges.
Reported: overlap, stars only in one list, and why the DR3-only stars fail in DR4 (no DR4 LPV row / no DR4 model / period / amplitude).
YSO cut: the DR4 classifier probabilities are available only for the DR3-based list (ARCHIVE_CSV); the pure-DR4-only stars are counted
  before that cut.
Usage: python compare_dr3_based_and_pure_dr4_mira_selection.py
Output: results/compare_dr3_based_and_pure_dr4_mira_selection.txt
"""
import numpy as np
import pandas as pd
from astropy.io import fits

import test_dr4_classifier_score_instead_of_dr3_best_class_score as T
import fetch_dr4_lpv_2mass as fx
from common import ROOT

OUT = ROOT / "results" / "compare_dr3_based_and_pure_dr4_mira_selection.txt"


def main():
    L = []
    with fits.open(fx.LPV_FILE, memmap=True) as h:
        d = h[1].data
        sid = np.asarray(d["source_id"]).astype(np.int64)
        nf = np.asarray(d["model_phot_num_frequencies"])
        fr = np.asarray(d["model_phot_frequency"])[:, 0::2].astype(np.float64)
        amp = np.asarray(d["model_g_amplitude"])[:, 0::2].astype(np.float64)
    am = np.where(np.isfinite(fr) & np.isfinite(amp), amp, -np.inf)
    i = np.argmax(am, axis=1)
    rr = np.arange(len(sid))
    has = (nf > 0) & np.isfinite(am[rr, i])
    P4 = np.where(has, 1 / fr[rr, i], np.nan)
    A4 = np.where(has, am[rr, i], np.nan)
    del fr, amp, am
    dr4 = pd.DataFrame({"sid4": sid, "P4": P4, "A4": A4, "has_model": has})
    sel4 = dr4[(dr4.P4 > 80) & (dr4.P4 < 1000) & (dr4.A4 >= 0.35)]
    L.append(f"DR4 LPV catalogue {len(dr4):,}; with a Fourier model {int(has.sum()):,}; pure-DR4 selection (80 < P < 1000, A >= 0.35) {len(sel4):,}")

    with fits.open(fx.MERGED, memmap=True) as h:
        t = h[1].data
        m = pd.DataFrame({"sid4": np.asarray(t["source_id"]).astype(np.int64),
                          "dr3_source_id": np.asarray(t["dr3_source_id"]),
                          "ang": np.asarray(t["dr3_angular_distance_mas"], float)})
    m = m[m.dr3_source_id > 0].copy()
    m["dr3_source_id"] = m.dr3_source_id.astype(np.int64)
    # one DR3 id per DR4 source (nearest) and one DR4 source per DR3 id (nearest)
    m = m.sort_values("ang").drop_duplicates("sid4").drop_duplicates("dr3_source_id")
    assert m.sid4.dtype == np.int64 and m.dr3_source_id.dtype == np.int64

    d3 = T.dr3_candidates()[["dr3_source_id", "period", "amplitude"]]
    assert d3.dr3_source_id.is_unique and d3.dr3_source_id.dtype == np.int64
    L.append(f"DR3-based list (period + amplitude cuts on DR3): {len(d3):,}")
    # int64 inner merges only (a left merge turns unmatched ids into floats and rounds the 19-digit ids: the first run of this
    # script duplicated 722 rows that way)
    d3m = d3.merge(m, on="dr3_source_id", how="inner").merge(dr4, on="sid4", how="inner")
    assert d3m.dr3_source_id.is_unique and len(d3m) <= len(d3)
    in4 = pd.Series(True, index=d3m.index)
    L.append(f"  with a DR4 LPV counterpart: {len(d3m):,}; without: {len(d3) - len(d3m):,}")
    passes = in4 & (d3m.P4 > 80) & (d3m.P4 < 1000) & (d3m.A4 >= 0.35)
    L.append(f"  also pass the cuts with DR4 values: {int(passes.sum()):,} ({100 * passes.sum() / len(d3):.1f}% of the DR3-based list)")
    f = d3m[in4 & ~passes]
    nomodel = ~f.has_model.fillna(False).astype(bool)
    badP = ~nomodel & ~((f.P4 > 80) & (f.P4 < 1000))
    badA = ~nomodel & ~badP & (f.A4 < 0.35)
    L.append(f"  fail with DR4 values: {len(f):,} = no DR4 Fourier model {int(nomodel.sum()):,} + DR4 period outside 80-1000 d "
             f"{int(badP.sum()):,} + DR4 amplitude < 0.35 {int(badA.sum()):,}")
    ga = f[badA]
    L.append(f"    of the amplitude failures, DR4 amplitude 0.30-0.35: {int(((ga.A4 >= 0.30) & (ga.A4 < 0.35)).sum()):,}; "
             f"median DR3 amplitude {ga.amplitude.median():.3f}, median DR4 {ga.A4.median():.3f}")
    gp = f[badP]
    L.append(f"    of the period failures, DR4 P < 80: {int((gp.P4 < 80).sum()):,}; DR4 P > 1000: {int((gp.P4 >= 1000).sum()):,}; "
             f"|log P4 - log P3| > 0.25 (aliases / other periods): {int((np.abs(np.log10(gp.P4 / gp.period)) > 0.25).sum()):,}")

    # pure-DR4 stars that are not in the DR3-based list
    s4m = sel4.merge(m, on="sid4", how="inner")                    # pure-DR4 stars with a DR3 counterpart (int64)
    assert s4m.sid4.is_unique
    in3list = s4m.dr3_source_id.isin(set(d3.dr3_source_id.tolist()))
    n_no3 = len(sel4) - len(s4m)
    L.append(f"pure-DR4 selection {len(sel4):,}: in the DR3-based list {int(in3list.sum()):,}; NOT in it {int((~in3list).sum()) + n_no3:,}")
    extra = s4m[~in3list]
    L.append(f"  of these: with a DR3 counterpart {len(extra):,} (failed the DR3 cuts or not a DR3 LPV); no DR3 counterpart {n_no3:,}")
    extra_all_A4 = pd.concat([extra.A4, sel4[~sel4.sid4.isin(set(s4m.sid4.tolist()))].A4])
    # where they fail in DR3
    lpv3 = pd.read_parquet(T.LC / "vari_long_period_variable.parquet", columns=["source_id", "frequency", "amplitude"]).rename(
        columns={"source_id": "dr3_source_id"})
    lpv3["dr3_source_id"] = lpv3.dr3_source_id.astype(np.int64)
    e3 = extra.merge(lpv3, on="dr3_source_id", how="left")        # left on an int64 key that is never missing in `extra`
    assert len(e3) == len(extra)
    notlpv = e3.frequency.isna() & e3.amplitude.isna()
    P3 = 1 / e3.frequency
    L.append(f"  with a DR3 counterpart: not a DR3 LPV row {int(notlpv.sum()):,}; DR3 LPV without a period {int((~notlpv & e3.frequency.isna()).sum()):,}; "
             f"DR3 period outside 80-1000 {int((e3.frequency.notna() & ~((P3 > 80) & (P3 < 1000))).sum()):,}; DR3 amplitude < 0.35 "
             f"{int((e3.frequency.notna() & (P3 > 80) & (P3 < 1000) & (e3.amplitude < 0.35)).sum()):,}")
    L.append(f"  DR4 amplitude of the pure-DR4-only stars: median {extra_all_A4.median():.3f}; 0.35-0.40: "
             f"{int(((extra_all_A4 >= 0.35) & (extra_all_A4 < 0.40)).sum()):,}; >= 0.5: {int((extra_all_A4 >= 0.5).sum()):,}")
    txt = "\n".join(L)
    OUT.write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
