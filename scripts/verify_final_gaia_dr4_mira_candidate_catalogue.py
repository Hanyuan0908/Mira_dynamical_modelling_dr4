"""Independent checks of data/gaia_dr4_mira_candidate_catalogue_final.{fits,csv} (make_final_gaia_dr4_mira_candidate_catalogue.py), read
back from disk, before it goes to the user and to the agent that re-evaluates the results (user, 2026-12-17).

Checks:
  ids: int64, unique, FITS == CSV;
  selection: 80 < period < 1000, amplitude_g >= 0.35, yso_prob > 0.8 for every row;
  chemistry: no distance for chem_sm23 = C (or no SM23 class and Gaia chemical_type = C);
  velocities: v_los / e_v_los / v_los_flag equal release v3 by DR4 id; v_los_reliable == (v_los_flag == 0); 6D only for reliable;
  the period bug of 2026-12-17: the 103 previously modelled stars with DR4 periods < 80 d now use their DR3 period;
  consistency with the previous 6D catalogue (v2 + readmitted) for stars with the same period, 2MASS and velocity: dm, x, y, z, vR, vphi;
  sanity: v_phi of the Galactic 6D stars at 7 < R < 9 kpc, |z| < 1; the Sun's own R from the frame.
Usage: python verify_final_gaia_dr4_mira_candidate_catalogue.py
Output: results/verify_final_gaia_dr4_mira_candidate_catalogue.txt
"""
import numpy as np
import pandas as pd
from astropy.table import Table

from common import ROOT, DATA_DIR

F = DATA_DIR / "gaia_dr4_mira_candidate_catalogue_final"
V3 = ROOT.parent / "mira_lc/data/dr4_rv/release/dr4_vlos_v3_20261217/dr4_vlos_v3.csv"
OLD = DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation_plus_dr4_readmitted.csv"
OUT = ROOT / "results" / "verify_final_gaia_dr4_mira_candidate_catalogue.txt"


def main():
    L = []
    t = Table.read(F.with_suffix(".fits"))
    for col in t.colnames:                                          # FITS is big-endian; pandas hashing needs native order
        if t[col].dtype.byteorder == ">":
            t[col] = t[col].astype(t[col].dtype.newbyteorder("="))
    L.append(f"FITS: {len(t):,} rows, {len(t.colnames)} columns; source_id dtype {t['source_id'].dtype}, masked {int(np.ma.getmaskarray(t['source_id']).sum())}; "
             f"dr3_source_id masked {int(np.ma.getmaskarray(t['dr3_source_id']).sum())}")
    sc = [c for c in t.colnames if t[c].ndim == 1]
    c = t[sc].to_pandas()
    for col in c.columns:                                           # FITS text columns come back as bytes
        if c[col].dtype.kind in "OS":
            c[col] = c[col].map(lambda x: x.decode("utf-8").strip() if isinstance(x, bytes) else x)
    # nullable Int64 (a .where() on int64 would go through float64 and round the 19-digit ids)
    s4 = pd.Series(pd.arrays.IntegerArray(np.ma.filled(t["source_id"], 0).astype(np.int64), np.ma.getmaskarray(t["source_id"])))
    s3 = pd.Series(pd.arrays.IntegerArray(np.ma.filled(t["dr3_source_id"], 0).astype(np.int64), np.ma.getmaskarray(t["dr3_source_id"])))
    L.append(f"  unique: source_id {s4.dropna().is_unique}, dr3_source_id {s3.dropna().is_unique}")
    csv = pd.read_csv(F.with_suffix(".csv"), low_memory=False, dtype={"source_id": "Int64", "dr3_source_id": "Int64"})
    same = (csv.source_id.fillna(-1).astype(np.int64).values == np.ma.filled(t["source_id"], -1)).all() and \
           (csv.dr3_source_id.fillna(-1).astype(np.int64).values == np.ma.filled(t["dr3_source_id"], -1)).all()
    L.append(f"CSV: {len(csv):,} rows, {len(csv.columns)} columns; ids identical to the FITS row by row: {same}")
    sel = (c.period > 80) & (c.period < 1000) & (c.amplitude_g >= 0.35) & (c.yso_prob > 0.8)
    L.append(f"selection holds for every row: {bool(sel.all())} (violations {int((~sel).sum())})")
    L.append("values_source: " + ", ".join(f"{k} {v:,}" for k, v in c.values_source.value_counts().items()))
    L.append("chem_sm23: " + ", ".join(f"{k or 'none'} {v:,}" for k, v in c.chem_sm23.value_counts().items())
             + "; Gaia chemical_type: " + ", ".join(f"{k or 'unclassified'} {v:,}" for k, v in c.chemical_type.value_counts().items()))
    sm, gt = c.chem_sm23.fillna(""), c.chemical_type.fillna("").astype(str).str.strip()      # empty FITS strings read back as missing
    cr = sm.eq("C") | (sm.eq("") & gt.eq("C"))
    L.append(f"C-rich by SM23 {int(sm.eq('C').sum()):,}; no SM23 class but Gaia chemical_type C {int((sm.eq('') & gt.eq('C')).sum()):,}")
    L.append(f"distances of C-rich stars: {int(np.isfinite(c.d_kpc[cr]).sum())} (of {int(cr.sum()):,} C-rich)")
    L.append("distance_note: " + ", ".join(f"{k} {v:,}" for k, v in c.distance_note.value_counts().items()))

    v3 = pd.read_csv(V3, usecols=["source_id", "v0", "e_v0", "flag", "reliable"], dtype={"source_id": np.int64})
    j = pd.DataFrame({"source_id": s4.values, "v_los": c.v_los, "e_v_los": c.e_v_los, "f": c.v_los_flag, "r": c.v_los_reliable}).dropna(subset=["source_id"])
    j["source_id"] = j.source_id.astype(np.int64)
    j = j.merge(v3, on="source_id", how="inner")
    eqv = np.allclose(j.v_los, j.v0, equal_nan=True) and np.allclose(j.e_v_los, j.e_v0, equal_nan=True) and \
        np.array_equal(j.f.fillna(-9).values.astype(float), j.flag.fillna(-9).values.astype(float))
    L.append(f"velocities vs v3 ({len(j):,} stars): v0, e_v0, flag identical: {eqv}; v_los_reliable == (flag == 0): "
             f"{bool((j.r.astype(bool) == j.flag.eq(0)).all())}")
    has = c.has_6d.astype(bool)
    L.append(f"6D only with a reliable velocity: {bool((c.v_los_flag[has] == 0).all())}; has_6d {int(has.sum()):,}; "
             f"finite vphi {int(np.isfinite(c.vphi).sum()):,}; finite e_vphi {int(np.isfinite(c.e_vphi).sum()):,}")

    # the period bug
    o = pd.read_csv(OLD, usecols=["source_id", "period_used", "period_used_src", "dm", "x", "y", "z", "vR", "vphi", "v0", "j_m", "ks_m", "in_galactic_6d_sample"],
                    dtype={"source_id": np.int64}, low_memory=False)
    k = pd.DataFrame({"source_id": s3.values, "period_distance": c.period_distance, "period_distance_source": c.period_distance_source,
                      "values_source": c.values_source, "dm_new": c.dm, "x_n": c.x, "y_n": c.y, "z_n": c.z, "vR_n": c.vR, "vphi_n": c.vphi,
                      "v_n": c.v_los, "j_n": c.j_m, "k_n": c.ks_m}).dropna(subset=["source_id"])
    k["source_id"] = k.source_id.astype(np.int64)
    m = o.merge(k, on="source_id", how="inner")
    bug = m[(m.period_used < 80)]
    L.append(f"previous catalogue stars with period_used < 80 d: {len(bug):,}; now values_source " + ", ".join(f"{a} {b:,}" for a, b in bug.values_source.value_counts().items())
             + f"; new period_distance 5/50/95%: {np.round(np.nanpercentile(bug.period_distance, [5, 50, 95]), 1).tolist()}; "
             f"dm change median {np.nanmedian(bug.dm_new - bug.dm):+.2f} mag")
    same_in = (np.abs(np.log10(m.period_used / m.period_distance)) < 1e-6) & np.isclose(m.j_m, m.j_n) & np.isclose(m.ks_m, m.k_n) & np.isclose(m.v0, m.v_n)
    q = m[same_in & np.isfinite(m.dm) & np.isfinite(m.dm_new)]
    L.append(f"stars with the same period, 2MASS and velocity as the previous catalogue: {len(q):,}; max |d dm| {np.nanmax(np.abs(q.dm_new - q.dm)):.2e} mag")
    q6 = q[np.isfinite(q.x) & np.isfinite(q.x_n)]
    L.append(f"  of these with 6D in both: {len(q6):,}; max |d x|, |d y|, |d z| {np.nanmax(np.abs(q6.x_n - q6.x)):.1e}, {np.nanmax(np.abs(q6.y_n - q6.y)):.1e}, "
             f"{np.nanmax(np.abs(q6.z_n - q6.z)):.1e} kpc; max |d vR|, |d vphi| {np.nanmax(np.abs(q6.vR_n - q6.vR)):.1e}, {np.nanmax(np.abs(q6.vphi_n - q6.vphi)):.1e} km/s")
    L.append(f"  period changed (|dlog P| > 1e-6) for {int((np.abs(np.log10(m.period_used / m.period_distance)) > 1e-6).sum()):,} of {len(m):,} common stars; "
             f"velocity changed for {int((~np.isclose(m.v0, m.v_n) & np.isfinite(m.v0) & np.isfinite(m.v_n)).sum()):,}")

    g = c[c.in_galactic_6d_sample.astype(bool)]
    sol = g[(g.R > 7) & (g.R < 9) & (g.z.abs() < 1)]
    L.append(f"Galactic 6D sample {len(g):,}; modelling cuts (R < 8, e_dm < 0.4, logp <= 2.6) "
             f"{int(((g.R < 8) & (g.e_dm < 0.4) & (g.logp <= 2.6)).sum()):,}; v_phi at 7 < R < 9, |z| < 1 ({len(sol):,}): median {sol.vphi.median():.1f} km/s; "
             f"median e_vphi {g.e_vphi.median():.1f}, e_vR {g.e_vR.median():.1f} km/s, e_R {g.e_R.median():.2f} kpc")
    L.append("origin: " + ", ".join(f"{a} {b:,}" for a, b in c.origin.value_counts().items()))
    txt = "\n".join(L)
    OUT.write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
