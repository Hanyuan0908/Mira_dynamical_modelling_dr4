"""How many Miras enter the dynamical analysis under the final selection (user, 2026-12-17: "What are the number of stars that we use in
the final analysis NOW!"), and how this differs from the 37,447 modelled so far.

Same rules as make_final_gaia_dr4_mira_candidate_catalogue.py (imported): the merged DR4/DR3 selection (parent_sample, cached archive
neighbourhood query), the YSO cut, SM23 O-rich, release v3 reliable velocity (flag == 0), 2MASS J and Ks of quality A-C, our LMC
W_JKs relation with the period of that script (DR4 dominant / epoch-G Lomb-Scargle of v3 for stars without a DR4 model / DR3),
DR4 proper motions, origin MW, d < 30 kpc; then the modelling cuts R < 8 kpc, dm error < 0.4 mag, log P <= 2.6.
YSO probabilities: the new archive query (data/final_mira_catalogue_query_classifier.csv) if it exists; otherwise the earlier query of
the DR3-selected stars (T.ARCHIVE_CSV, by DR3 id). Stars with no probability in either are counted separately (not assumed to pass).
Usage: python count_analysis_sample_with_final_selection.py
Output: results/count_analysis_sample_with_final_selection.txt
"""
import h5py
import numpy as np
import pandas as pd
from astropy.io import fits

import make_final_gaia_dr4_mira_candidate_catalogue as B
import test_dr4_classifier_score_instead_of_dr3_best_class_score as T
import fetch_dr4_lpv_2mass as fx
from observe import to_galactocentric
from astropy.coordinates import SkyCoord
import astropy.units as u
from common import ROOT

OUT = ROOT / "results" / "count_analysis_sample_with_final_selection.txt"


def tk(vals, pos, fill=np.nan):
    """vals[pos], fill where pos < 0 (also safe for an empty vals)."""
    vals = np.asarray(vals)
    ext = np.append(vals.astype(object) if vals.dtype.kind not in "fiub" else vals.astype(float), fill)
    return ext[np.where(pos >= 0, pos, len(ext) - 1)]


def main():
    L = []
    par, d4, d3, mp = B.parent_sample(fetch_missing=False)
    L += B.LOG
    # SM23 class for every DR3 id
    with fits.open(B.SM23, memmap=True) as h:
        t = h[1].data
        sm = pd.DataFrame({"dr3": B.native(t["source_id"]).astype(np.int64), "hi": B.native(t["is_cstar_highamp_xpspectrum"]).astype(float),
                           "lo": B.native(t["is_cstar_xpspectrum"]).astype(float)})
    sm["xp"] = np.where(np.isfinite(sm.hi) & (sm.hi >= 0), sm.hi, np.where(np.isfinite(sm.lo) & (sm.lo >= 0), sm.lo, -1))
    par = par.merge(sm[["dr3", "xp"]].assign(dr3=sm.dr3.astype("Int64")), on="dr3", how="left")
    par["xp"] = par.xp.fillna(-1)
    L.append(f"merged sample: {len(par):,}; SM23 O-rich {int((par.xp == 0).sum()):,}, C-rich {int((par.xp == 1).sum()):,}, no class {int((par.xp == -1).sum()):,}")
    o = par[par.xp == 0].copy()

    # YSO
    if B.Q["classifier"].exists():
        c = pd.read_csv(B.Q["classifier"], low_memory=False)
        c["sid4"] = c.uid.astype(np.int64)
        c["train"] = c.used_in_training.astype(str).str.lower().eq("true")
        tr = c.groupby("sid4").train.transform("any")
        c = c[(c.classifier_name.eq("OvrCv") & tr) | (c.classifier_name.eq("Ovr") & ~tr)]
        c["yso"] = np.fmax(c.prob_lpv, c.prob_m)
        pos = B.positions(c.sid4.values, o.sid4)
        o["yso"] = tk(c.yso.values, pos, np.nan)
        src = "new archive query (all DR4 ids)"
    else:
        a = T.one_row_per_dr3(pd.read_csv(T.ARCHIVE_CSV, low_memory=False))
        a["yso"] = np.fmax(a.prob_lpv, a.prob_m)
        pos = B.positions(a.dr3_source_id.astype(np.int64).values, o.dr3)
        o["yso"] = tk(a.yso.values, pos, np.nan)
        src = "earlier query of the 95,921 DR3-selected stars (by DR3 id)"
    L.append(f"YSO probabilities from the {src}: SM23 O-rich {len(o):,}; pass {int((o.yso > 0.8).sum()):,}; fail "
             f"{int((o.yso <= 0.8).sum()):,}; NO PROBABILITY YET {int(o.yso.isna().sum()):,} (by values_source: "
             + ", ".join(f"{k} {v:,}" for k, v in o[o.yso.isna()].values_source.value_counts().items()) + ")")
    pending = o[o.yso.isna()].copy()
    o = o[o.yso > 0.8].copy()

    def attach_and_count(o, lab):
        n = len(o)
        sid = o.sid4
        # v3
        v3 = pd.read_csv(B.V3, usecols=["source_id", "v0", "e_v0", "flag", "period", "period_src", "gc_cluster"], dtype={"source_id": np.int64})
        vp = B.positions(v3.source_id.values, sid)
        g = lambda col: tk(v3[col].values, vp, np.nan) if v3[col].dtype.kind in "fi" else \
            np.where(vp >= 0, v3[col].astype(object).values[np.clip(vp, 0, None)], None)
        o["v0"], o["flag"], o["v3_period"] = g("v0"), g("flag"), g("period")
        o["v3_period_src"], o["gc"] = g("period_src"), g("gc_cluster")
        rel = o.flag == 0
        # 2MASS
        with fits.open(fx.MERGED, memmap=True) as h:
            t = h[1].data
            s4 = B.native(t["source_id"]).astype(np.int64)
            w = np.flatnonzero(np.isin(s4, sid.dropna().astype(np.int64).values))
            tm = pd.DataFrame({"sid4": s4[w], "j": B.native(t["j_m"][w]).astype(float), "k": B.native(t["ks_m"][w]).astype(float),
                               "ej": B.native(t["j_msigcom"][w]).astype(float), "ek": B.native(t["ks_msigcom"][w]).astype(float),
                               "q": B.native(t["ph_qual"][w]).astype(str)})
        tp = B.positions(tm.sid4.values, sid)
        for cc in ["j", "k", "ej", "ek"]:
            o[cc] = tk(tm[cc].values, tp, np.nan)
        o["q"] = tk(tm.q.values, tp, "")
        fb = pd.concat([pd.read_parquet(B.LC / "tmass_phot_zs23.parquet"), pd.read_parquet(B.LC / "tmass_phot_extra.parquet")]).drop_duplicates("source_id")
        fp = B.positions(fb.source_id.astype(np.int64).values, o.dr3)
        use = (tp < 0) & (fp >= 0)
        o.loc[use, "j"], o.loc[use, "k"] = fb.j_m.values[fp[use]], fb.ks_m.values[fp[use]]
        o.loc[use, "ej"], o.loc[use, "ek"], o.loc[use, "q"] = fb.j_msigcom.values[fp[use]], fb.ks_msigcom.values[fp[use]], fb.ph_qual.values[fp[use]]
        # period for the distance
        isdr4 = o.values_source.eq("DR4")
        o = o.merge(d4[["sid4", "P4"]].assign(sid4=d4.sid4.astype("Int64")), on="sid4", how="left")
        o = o.merge(d3[["dr3_source_id", "P3"]].rename(columns={"dr3_source_id": "dr3"}).assign(dr3=lambda x: x.dr3.astype("Int64")), on="dr3", how="left")
        ls = o.values_source.eq("DR3: no DR4 light-curve model").values & pd.Series(o.v3_period_src).astype(str).eq("ls_g").values & np.isfinite(o.v3_period.astype(float))
        P = np.where(isdr4.values, o.P4, np.where(ls, o.v3_period.astype(float), o.P3))
        lp = np.log10(P.astype(float))
        q = pd.Series(o.q).fillna("").astype(str)
        ok = (q.str.len() >= 3) & q.str[0].isin(list("ABC")) & q.str[2].isin(list("ABC")) & np.isfinite(o.j) & np.isfinite(o.k)
        W = np.where(ok, o.k - B.R["e"] * (o.j - o.k), np.nan)
        eW = np.hypot((1 + B.R["e"]) * o.ek.fillna(0.03), B.R["e"] * o.ej.fillna(0.03))
        dm = W - B.mag(B.R, lp)
        edm = np.hypot(B.sigma_dm(B.R, lp), eW)
        d = 10 ** (dm / 5 - 2)
        # astrometry
        with fits.open(fx.CAT_DIR / B.SIDE["astrometry"], memmap=True) as h:
            t = h[1].data
            s4 = B.native(t["source_id"]).astype(np.int64)
            w = np.flatnonzero(np.isin(s4, o.sid4.dropna().astype(np.int64).values))
            ast_ = pd.DataFrame({"sid4": s4[w], "ra": B.native(t["ra"][w]).astype(float), "dec": B.native(t["dec"][w]).astype(float),
                                 "pmra": B.native(t["pmra"][w]).astype(float), "pmdec": B.native(t["pmdec"][w]).astype(float)})
        ap = B.positions(ast_.sid4.values, o.sid4)
        for cc in ["ra", "dec", "pmra", "pmdec"]:
            o[cc] = tk(ast_[cc].values, ap, np.nan)
        has = np.isfinite(d) & np.isfinite(o.pmra) & (o.flag == 0).values & np.isfinite(o.v0.astype(float))
        Rg = np.full(len(o), np.nan)
        i6 = np.flatnonzero(has)
        if len(i6):
            cc = SkyCoord(ra=o.ra.values[i6] * u.deg, dec=o.dec.values[i6] * u.deg, pm_ra_cosdec=o.pmra.values[i6] * u.mas / u.yr,
                          pm_dec=o.pmdec.values[i6] * u.mas / u.yr).galactic
            x, y, z, *_ = to_galactocentric(cc.l.deg, cc.b.deg, d[i6], cc.pm_l_cosb.to_value(u.mas / u.yr), cc.pm_b.to_value(u.mas / u.yr),
                                            o.v0.values[i6].astype(float))
            Rg[i6] = np.hypot(x, y)
        # origin (as the builder)
        origin = np.full(len(o), "MW", dtype=object)
        for name, s in B.SYSTEMS.items():
            insky = B.sep(o.ra, o.dec, *s["c"]) < s["r"]
            pm_ok = np.hypot(o.pmra - s["pm"][0], o.pmdec - s["pm"][1]) < s["tol"]
            origin[insky & np.where(np.isfinite(dm), (dm > s["dm"][0]) & (dm < s["dm"][1]), pm_ok)] = name
        for name, (c0, r0) in B.OTHER_APERTURES.items():
            origin[B.sep(o.ra, o.dec, *c0) < r0] = "other"
        origin[(origin == "MW") & (d > 50)] = "other"
        origin[pd.Series(o.gc).notna().values & pd.Series(o.gc).astype(str).ne("nan").values & pd.Series(o.gc).astype(str).ne("None").values] = "GC"
        o["R"], o["d"], o["edm"], o["lp"], o["origin"], o["has6"] = Rg, d, edm, lp, origin, has
        gal = has & (origin == "MW") & (d < 30)
        mod = gal & (Rg < 8) & (edm < 0.4) & (lp <= 2.6)
        o["gal"], o["mod"] = gal, mod
        L.append(f"{lab}: {n:,} -> reliable v3 velocity {int(rel.sum()):,} -> distance (2MASS A-C) {int((rel & np.isfinite(d)).sum()):,} -> 6D "
                 f"{int(has.sum()):,} -> origin MW and d < 30 (Galactic 6D sample) {int(gal.sum()):,} -> R < 8 {int((gal & (Rg < 8)).sum()):,} -> "
                 f"dm error < 0.4 {int((gal & (Rg < 8) & (edm < 0.4)).sum()):,} -> log P <= 2.6 **{int(mod.sum()):,}**")
        L.append("  origin of the 6D stars: " + ", ".join(f"{k} {v:,}" for k, v in pd.Series(origin[has]).value_counts().items()))
        return o

    o = attach_and_count(o, "SM23 O-rich, YSO cut passed")
    if len(pending):
        pp = attach_and_count(pending, "SM23 O-rich, YSO probability not yet available (would add at most)")

    # against the previous modelling sample
    with h5py.File(B.MOD) as f:
        mod_ids = f["source_id"][:].astype(np.int64)
    prev = set(mod_ids[np.load(B.MASK)].tolist())
    o["prev"] = o.dr3.isin(list(prev)).fillna(False).astype(bool) | o.sid4.isin(list(prev)).fillna(False).astype(bool)
    new_mod = o[o["mod"]]
    L.append(f"\nnew modelling sample {len(new_mod):,}; previous 37,447: kept {int(new_mod.prev.sum()):,}; added {int((~new_mod.prev).sum()):,}; "
             f"previous ids found in the merged O-rich YSO-passing set {int(o.prev.sum()):,}")
    par_prev = par.dr3.isin(list(prev)).fillna(False).astype(bool) | par.sid4.isin(list(prev)).fillna(False).astype(bool)
    L.append(f"  previous ids in the merged selection (before YSO): {int(par_prev.sum()):,}; not in it: {37447 - int(par_prev.sum()):,} "
             "(dropped by the DR4 amplitude rule, or ids not matched)")
    lost = o[o.prev & ~o["mod"]]
    r = np.select([lost.flag.isna(), lost.flag != 0, ~np.isfinite(lost.d), lost.origin != "MW", lost.d >= 30, lost.R >= 8, lost.edm >= 0.4, lost.lp > 2.6],
                  ["no v3 velocity", "v3 velocity flagged", "no distance", "origin not MW", "d >= 30", "R >= 8 now", "dm error >= 0.4", "log P > 2.6 now"],
                  default="other")
    L.append("  previous stars in the O-rich YSO-passing set but not modelled now: " + ", ".join(f"{k} {v:,}" for k, v in pd.Series(r).value_counts().items()))
    add = new_mod[~new_mod.prev]
    L.append("  added stars by values_source: " + ", ".join(f"{k} {v:,}" for k, v in add.values_source.value_counts().items()))
    txt = "\n".join(L)
    OUT.write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
