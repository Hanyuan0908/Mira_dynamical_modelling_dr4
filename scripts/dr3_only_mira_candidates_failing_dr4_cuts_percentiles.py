"""The 8,126 stars of our DR3-based Mira candidate list that fail the same cuts with DR4 values (compare_dr3_based_and_pure_dr4_mira_selection.py),
by reason, with the percentiles the user asked for (2026-12-17: "For those that falls below 0.35 in DR4, we decide on this one by looking
at what's their DR4 G-magnitude amplitude? Give me the 5-16-50-84-95 percentile, and what that in DR3").

Groups (int64 matching as in that script):
  amplitude  DR4 dominant-term G semi-amplitude (model_g_amplitude of the fundamental with the largest amplitude) < 0.35 mag;
  period     DR4 dominant fundamental period outside 80-1000 d;
  no model   in the DR4 LPV catalogue without a Fourier model (the paper falls back to DR3 / the epoch-photometry period);
  no row     no DR4 LPV catalogue row matched through the DR4 LPV x 2MASS DR3 neighbour column.
Per group: 5 / 16 / 50 / 84 / 95 percentiles of the DR4 and DR3 amplitude (and period for the period group), half the DR4 trimmed G range
(vari_summary trimmed_range_mag_g_fov / 2, an independent DR4 amplitude), the DR4 number of frequencies, and membership: YSO cut passed
(DR4 classifier, prob_lpv or prob_m > 0.8), XP O-rich, Galactic 6D sample, modelled sample (log P <= 2.6, R < 8, dm_err < 0.4).
For the no-row group, also whether v3 (dr4_vlos_v3.csv, which maps DR3 to DR4 ids through mira_lc's position map) knows a DR4 id.
Usage: python dr3_only_mira_candidates_failing_dr4_cuts_percentiles.py
Output: results/dr3_only_mira_candidates_failing_dr4_cuts_percentiles.txt
"""
import h5py
import numpy as np
import pandas as pd
from astropy.io import fits

import test_dr4_classifier_score_instead_of_dr3_best_class_score as T
import fetch_dr4_lpv_2mass as fx
from common import ROOT, DATA_DIR

OUT = ROOT / "results" / "dr3_only_mira_candidates_failing_dr4_cuts_percentiles.txt"
V3 = ROOT.parent / "mira_lc/data/dr4_rv/release/dr4_vlos_v3_20261217/dr4_vlos_v3.csv"
CAT = DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation_plus_dr4_readmitted.csv"
MOD = ROOT / "mock/gaia_dr4_mira_lmcw0686_observed_R8_plus_dr4_readmitted.hdf5"
MASK = ROOT / "results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8_plus_dr4_readmitted__logp_le_2p6.npy"
Q = [5, 16, 50, 84, 95]


def pct(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return " / ".join(f"{v:.3f}" for v in np.percentile(x, Q)) + f"  (n {len(x):,})" if len(x) else "none"


def main():
    L = [f"percentiles {Q}"]
    with fits.open(fx.LPV_FILE, memmap=True) as h:
        d = h[1].data
        sid = np.asarray(d["source_id"]).astype(np.int64)
        nf = np.asarray(d["model_phot_num_frequencies"]).astype(np.int64)          # native byte order (FITS is big-endian)
        fr = np.asarray(d["model_phot_frequency"])[:, 0::2].astype(np.float64)
        amp = np.asarray(d["model_g_amplitude"])[:, 0::2].astype(np.float64)
    am = np.where(np.isfinite(fr) & np.isfinite(amp), amp, -np.inf)
    i = np.argmax(am, axis=1)
    rr = np.arange(len(sid))
    has = (nf > 0) & np.isfinite(am[rr, i])
    dr4 = pd.DataFrame({"sid4": sid, "nf": nf, "P4": np.where(has, 1 / fr[rr, i], np.nan), "A4": np.where(has, am[rr, i], np.nan),
                        "has_model": has})
    del fr, amp, am
    with fits.open(fx.MERGED, memmap=True) as h:
        t = h[1].data
        m = pd.DataFrame({"sid4": np.asarray(t["source_id"]).astype(np.int64), "dr3_source_id": np.asarray(t["dr3_source_id"]),
                          "ang": np.asarray(t["dr3_angular_distance_mas"], float)})
    m = m[m.dr3_source_id > 0].copy()
    m["dr3_source_id"] = m.dr3_source_id.astype(np.int64)
    m = m.sort_values("ang").drop_duplicates("sid4").drop_duplicates("dr3_source_id")

    d3 = T.dr3_candidates()[["dr3_source_id", "period", "amplitude", "xp_class"]]
    d3m = d3.merge(m[["dr3_source_id", "sid4"]], on="dr3_source_id", how="inner").merge(dr4, on="sid4", how="inner")
    assert d3m.dr3_source_id.is_unique
    with fits.open(fx.CAT_DIR / "gaiadr4_lpv_vari_summary.fits", memmap=True) as h:
        s4 = np.asarray(h[1].data["source_id"]).astype(np.int64)
        w = np.flatnonzero(np.isin(s4, d3m.sid4.values))
        tr = np.asarray(h[1].data["trimmed_range_mag_g_fov"][w]).astype(np.float64)
    d3m = d3m.merge(pd.DataFrame({"sid4": s4[w], "half_range4": tr / 2}), on="sid4", how="left")
    assert d3m.dr3_source_id.is_unique

    # membership
    cls = T.one_row_per_dr3(pd.read_csv(T.ARCHIVE_CSV, low_memory=False))
    cls = cls[["dr3_source_id", "prob_lpv", "prob_m"]]
    yso_ok = set(cls.dr3_source_id[np.fmax(cls.prob_lpv, cls.prob_m) > 0.8].astype(np.int64).tolist())
    cat = pd.read_csv(CAT, usecols=["source_id", "in_galactic_6d_sample"], dtype={"source_id": np.int64})
    in6 = set(cat.source_id[cat.in_galactic_6d_sample.astype(str).str.lower().eq("true")].tolist())
    with h5py.File(MOD) as f:
        mod_ids = f["source_id"][:].astype(np.int64)
    modset = set(mod_ids[np.load(MASK)].tolist())
    L.append(f"modelled sample ids: {len(modset):,}; of them in the DR3-based list {len(modset & set(d3.dr3_source_id.tolist())):,}")

    groups = {
        "amplitude (DR4 A < 0.35)": d3m[d3m.has_model & (d3m.P4 > 80) & (d3m.P4 < 1000) & (d3m.A4 < 0.35)],
        "period (DR4 P outside 80-1000 d)": d3m[d3m.has_model & ~((d3m.P4 > 80) & (d3m.P4 < 1000))],
        "no DR4 Fourier model": d3m[~d3m.has_model],
    }
    for lab, g in groups.items():
        ids = set(g.dr3_source_id.tolist())
        L.append(f"\n{lab}: {len(g):,}; pass the YSO cut {len(ids & yso_ok):,}; XP O-rich {int((g.xp_class == 0).sum()):,}; "
                 f"Galactic 6D {len(ids & in6):,}; modelled {len(ids & modset):,}")
        if lab.startswith("no DR4"):
            L.append(f"  DR3 amplitude: {pct(g.amplitude)}; DR3 period: {pct(g.period)}; half DR4 trimmed G range: {pct(g.half_range4)}")
            continue
        L.append(f"  DR4 amplitude (dominant term): {pct(g.A4)}")
        L.append(f"  DR3 amplitude:                 {pct(g.amplitude)}")
        L.append(f"  half DR4 trimmed G range:      {pct(g.half_range4)}")
        L.append(f"  DR4 number of frequencies: " + ", ".join(f"{k}: {v:,}" for k, v in g.nf.value_counts().sort_index().items()))
        if lab.startswith("period"):
            L.append(f"  DR4 period: {pct(g.P4)}")
            L.append(f"  DR3 period: {pct(g.period)}")
            r = g.P4 / g.period
            L.append(f"  DR4 / DR3 period: {pct(r)}; within 10% {int((np.abs(np.log(r)) < 0.1).sum()):,}; near 1/2 {int((np.abs(r - 0.5) < 0.05).sum()):,}; "
                     f"near 2 {int((np.abs(r - 2) < 0.2).sum()):,}")
        if lab.startswith("amplitude"):
            for thr in (0.30, 0.25, 0.20):
                L.append(f"  DR4 amplitude >= {thr:.2f}: {int((g.A4 >= thr).sum()):,}; of these modelled {len(set(g.dr3_source_id[g.A4 >= thr].tolist()) & modset):,}")
    # reference: the stars in both lists
    both = d3m[d3m.has_model & (d3m.P4 > 80) & (d3m.P4 < 1000) & (d3m.A4 >= 0.35)]
    L.append(f"\nreference, stars passing with both DR3 and DR4 values ({len(both):,}):")
    L.append(f"  DR4 amplitude: {pct(both.A4)}")
    L.append(f"  DR3 amplitude: {pct(both.amplitude)}")

    # no DR4 LPV row
    noro = d3[~d3.dr3_source_id.isin(set(d3m.dr3_source_id.tolist()))]
    ids = set(noro.dr3_source_id.tolist())
    v3 = pd.read_csv(V3, usecols=["source_id", "dr3_source_id", "flag", "in_lpv_candidates"], dtype={"source_id": np.int64, "dr3_source_id": "Int64"})
    v3 = v3[v3.dr3_source_id.notna()].copy()
    v3["dr3_source_id"] = v3.dr3_source_id.astype(np.int64)
    j = noro.merge(v3, on="dr3_source_id", how="inner")
    in_lpv4 = j.source_id.isin(set(dr4.sid4.tolist()))
    L.append(f"\nno DR4 LPV row (via the 2MASS-file DR3 neighbour): {len(noro):,}; pass the YSO cut {len(ids & yso_ok):,}; XP O-rich "
             f"{int((noro.xp_class == 0).sum()):,}; Galactic 6D {len(ids & in6):,}; modelled {len(ids & modset):,}")
    L.append(f"  in v3 with a DR4 id: {len(j):,}; that DR4 id is a DR4 LPV row {int(in_lpv4.sum()):,}; reliable v3 velocity {int(j.flag.eq(0).sum()):,}")
    L.append(f"  DR3 amplitude: {pct(noro.amplitude)}; DR3 period: {pct(noro.period)}")
    txt = "\n".join(L)
    OUT.write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
