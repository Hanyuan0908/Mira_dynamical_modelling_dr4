"""The final, value-added Gaia DR4 Mira candidate catalogue: every star that passes the Mira selection of the paper's Sect. 2.1, with all
Gaia columns, 2MASS, the Sanders & Matsunaga (2023) O/C class, an origin label, period-luminosity distances, the final line-of-sight
velocities (mira_lc release v3) and Galactocentric 6D coordinates.

Decisions (user, 2026-12-17):
  - "contains everything that passes our Mira selection": 80 < P < 1000 d, G semi-amplitude >= 0.35 mag, and the YSO cut
    max(prob_lpv, prob_m) > 0.8 in the Gaia DR4 variability classification (OvrCv row for training sources, Ovr otherwise).
  - "stick to DR4 period and amplitude": the DR4 dominant fundamental (the model_phot_frequency[0::2] term with the largest
    model_g_amplitude) and its amplitude decide wherever DR4 has a light-curve model with that period inside 80-1000 d. DR3 values
    (gaiadr3.vari_long_period_variable frequency, amplitude) are used where the star has no DR4 LPV row, no DR4 light-curve model, or a
    DR4 dominant period outside 80-1000 d (my suggestion of 2026-12-17, accepted: "as you suggested"; their DR4 dominant terms are
    long trends or short spurious periods, only 7 of 540 within 10% of the DR3 period). DR3-selected stars whose DR4 amplitude is
    < 0.35 are dropped.
  - "Run the query and apply the same selection for the entire sample": one archive query of gaiadr4.vari_classifier_result for every
    DR4 id of the merged sample.
  - "Stick to the final version of the RV and its flag": mira_lc/data/dr4_rv/release/dr4_vlos_v3_20261217/dr4_vlos_v3.csv.
  - "we record the C/O classification in Sanders paper, but leave the original Gaia column": chem_sm23 from the SM23 XP classification
    (is_cstar_highamp_xpspectrum, else is_cstar_xpspectrum; as zs23_mira_selection.py); Gaia DR4 chemical_type kept as published.
  - "We should keep all Gaia column, because this is a value-added catalogue": all columns of the DR4 LPV catalogue (array columns in the
    FITS file only), the DR4 astrometry, photometry + flags, vari_summary and Gaia RV side tables, the DR4 classifier row, and the DR3 LPV
    and classifier columns (prefix dr3_).
  - "Keep distance empty for C-rich": no distance if SM23 says C-rich, or (no SM23 class) the DR4 RP chemistry says C.
  - Stars only in DR4 have no SM23 class: "that's okay".

DR3 <-> DR4 ids (int64 throughout, inner merges, asserts): the DR4 LPV x 2MASS file's nearest DR3 neighbour, then mira_lc's position map
(data/dr4_prep/targets_dr3_to_dr4.csv), then release v3's dr3_source_id, then gaiadr4.dr3_neighbourhood (< 200 mas, nearest; archive).
Distances: our LMC relation in W_JKs = Ks - 0.686 (J - Ks) (make_final_mira_6d_catalogue.REL["lmc686"]), 2MASS J and Ks of quality A-C;
  dm error = sigma(P) (+) 2MASS errors; the period used is the DR4 dominant fundamental, else the epoch-G Lomb-Scargle period of release
  v3 (period_src ls_g, stars without a DR4 model), else the DR3 period.
6D (reliable velocity, flag == 0): observe.to_galactocentric (R0 8.122 kpc, z_sun 20.8 pc, v_sun (12.9, 245.6, 7.78) km/s), Sun at
  x = -R0; phi = atan2(y, x) in degrees (Sun at 180); v_phi positive along Galactic rotation. Uncertainties: half the 16-84% range of
  200 Monte Carlo draws of dm, (pmra, pmdec) with their correlation, and v_los.
Origin (defined here; documented in the README): GC (release v3 gc_cluster); LMC / SMC / Sgr (sky aperture AND distance modulus, or the
  proper motion when there is no distance); other (M31 and M33 apertures, or d > 50 kpc); MW (the rest).

Usage: python make_final_gaia_dr4_mira_candidate_catalogue.py fetch   (archive queries; cached in data/final_mira_catalogue_query_*.csv)
       python make_final_gaia_dr4_mira_candidate_catalogue.py build
Output: data/gaia_dr4_mira_candidate_catalogue_final.fits (master, all columns), .csv (no array columns), _README.md;
        results/gaia_dr4_mira_candidate_catalogue_final_summary.txt
"""
import argparse
import sys

import h5py
import numpy as np
import pandas as pd
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table, MaskedColumn, Column

import fetch_dr4_lpv_2mass as fx
import test_dr4_classifier_score_instead_of_dr3_best_class_score as T
from make_final_mira_6d_catalogue import REL, mag, sigma_dm
from observe import to_galactocentric
from common import ROOT, DATA_DIR

LC_ROOT = ROOT.parent / "mira_lc"
LC = LC_ROOT / "data" / "mira_sel"
V3 = LC_ROOT / "data/dr4_rv/release/dr4_vlos_v3_20261217/dr4_vlos_v3.csv"
TARGET_MAP = LC_ROOT / "data/dr4_prep/targets_dr3_to_dr4.csv"
SM23 = LC / "sm23" / "gaia_dr3_lpv_classifications.fits"
SIDE = {"astrometry": "gaiadr4_lpv_astrometry.fits", "photometry": "gaiadr4_lpv_photometry_flags.fits",
        "vari_summary": "gaiadr4_lpv_vari_summary.fits", "gaia_rv": "gaiadr4_lpv_rvs.fits"}
Q = {k: DATA_DIR / f"final_mira_catalogue_query_{k}.csv" for k in
     ("dr3_neighbourhood", "classifier", "astrometry_non_lpv", "photometry_non_lpv", "flags_non_lpv")}
OUT = DATA_DIR / "gaia_dr4_mira_candidate_catalogue_final"
SUMMARY = ROOT / "results" / "gaia_dr4_mira_candidate_catalogue_final_summary.txt"
MOD = ROOT / "mock/gaia_dr4_mira_lmcw0686_observed_R8_plus_dr4_readmitted.hdf5"
MASK = ROOT / "results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8_plus_dr4_readmitted__logp_le_2p6.npy"
PMIN, PMAX, AMIN, YSO = 80.0, 1000.0, 0.35, 0.8
R = REL["lmc686"]
# origin apertures: centre (ra, dec) [deg], radius [deg], distance-modulus window, proper motion (pmra, pmdec) [mas/yr] and tolerance
SYSTEMS = {"LMC": dict(c=(80.894, -69.756), r=12.0, dm=(17.7, 19.3), pm=(1.85, 0.23), tol=1.0),
           "SMC": dict(c=(13.187, -72.829), r=6.0, dm=(18.2, 19.8), pm=(0.80, -1.22), tol=0.8),
           "Sgr": dict(c=(283.764, -30.480), r=8.0, dm=(16.6, 17.6), pm=(-2.69, -1.35), tol=0.8)}
OTHER_APERTURES = {"M31": ((10.685, 41.269), 2.5), "M33": ((23.462, 30.660), 1.0)}
V3_DUPLICATES = {"source_id", "dr3_source_id", "ra", "dec", "l", "b", "parallax", "parallax_error", "pmra", "pmra_error", "pmdec",
                 "pmdec_error", "ruwe", "phot_g_mean_mag", "bp_rp"}
LOG = []


def say(s):
    print(s, flush=True)
    LOG.append(s)


def native(a):
    a = np.asarray(a)
    if a.dtype.byteorder == ">":
        a = a.astype(a.dtype.newbyteorder("="))
    if a.dtype.kind == "S":
        a = np.char.strip(a.astype(str))
    return a


def sep(ra, dec, ra0, dec0):
    r, d, r0, d0 = map(np.radians, (np.asarray(ra, float), np.asarray(dec, float), ra0, dec0))
    return np.degrees(np.arccos(np.clip(np.sin(d) * np.sin(d0) + np.cos(d) * np.cos(d0) * np.cos(r - r0), -1, 1)))


def place(cat, name, v, pos):
    """cat[name] = v[pos] (pos < 0: missing), keeping the type: float -> NaN, int -> Int64, bool -> boolean, text -> ''."""
    n = len(cat)
    m = pos >= 0
    idx = pos[m]
    v = np.asarray(v)
    k = v.dtype.kind
    if k in "fc":
        out = np.full(n, np.nan)
        out[m] = v[idx]
        cat[name] = out
    elif k in "iu":
        out = pd.Series(pd.NA, index=cat.index, dtype="Int64")
        out[m] = v[idx]
        cat[name] = out
    elif k == "b":
        out = pd.Series(pd.NA, index=cat.index, dtype="boolean")
        out[m] = v[idx]
        cat[name] = out
    else:
        out = np.full(n, "", dtype=object)
        vv = pd.Series(v[idx], dtype=object)
        out[m] = vv.where(vv.notna(), "").astype(str).values
        cat[name] = out


def positions(keys_from, cat_keys):
    """Row of keys_from for each catalogue key (nullable Int64 Series); -1 where missing."""
    return pd.Index(np.asarray(keys_from, np.int64)).get_indexer(cat_keys.fillna(-1).astype(np.int64).values)


# ------------------------------------------------------------------ inputs
def dr4_dominant():
    """Every DR4 LPV row: dominant fundamental period and G semi-amplitude (largest amplitude among model_phot_frequency[0::2])."""
    with fits.open(fx.LPV_FILE, memmap=True) as h:
        d = h[1].data
        sid = native(d["source_id"]).astype(np.int64)
        nf = native(d["model_phot_num_frequencies"]).astype(np.int64)
        fr = native(d["model_phot_frequency"])[:, 0::2].astype(np.float64)
        amp = native(d["model_g_amplitude"])[:, 0::2].astype(np.float64)
    am = np.where(np.isfinite(fr) & np.isfinite(amp), amp, -np.inf)
    i = np.argmax(am, axis=1)
    rr = np.arange(len(sid))
    has = (nf > 0) & np.isfinite(am[rr, i])
    out = pd.DataFrame({"sid4": sid, "P4": np.where(has, 1 / fr[rr, i], np.nan), "A4": np.where(has, am[rr, i], np.nan), "has_model": has})
    assert out.sid4.is_unique
    return out


def dr3_lpv():
    p = pd.read_parquet(LC / "vari_long_period_variable.parquet")
    c = pd.read_parquet(LC / "vari_classifier_result_lpv.parquet")
    p = p.merge(c, on="source_id", how="inner")
    assert len(p) == 1720588 and p.source_id.is_unique
    p = p.rename(columns={"source_id": "dr3_source_id"})
    p["dr3_source_id"] = p.dr3_source_id.astype(np.int64)
    p["P3"] = 1 / p.frequency
    p["pass3"] = p.frequency.notna() & (p.P3 > PMIN) & (p.P3 < PMAX) & (p.amplitude >= AMIN)
    return p


def maps():
    """Nearest-neighbour DR3 <-> DR4 maps, one partner each way, int64."""
    with fits.open(fx.MERGED, memmap=True) as h:
        t = h[1].data
        a = pd.DataFrame({"sid4": native(t["source_id"]).astype(np.int64), "dr3": native(t["dr3_source_id"]),
                          "sep": native(t["dr3_angular_distance_mas"]).astype(float)})
    a = a[a.dr3 > 0].copy()
    a["dr3"] = a.dr3.astype(np.int64)
    a = a.sort_values("sep").drop_duplicates("sid4").drop_duplicates("dr3")
    b = pd.read_csv(TARGET_MAP, dtype={"dr3_source_id": "Int64", "dr4_source_id": "Int64"})
    b = b.dropna(subset=["dr3_source_id", "dr4_source_id"])
    b = pd.DataFrame({"sid4": b.dr4_source_id.astype(np.int64).values, "dr3": b.dr3_source_id.astype(np.int64).values,
                      "sep": b.sep_mas.astype(float).values}).sort_values("sep").drop_duplicates("sid4").drop_duplicates("dr3")
    c = pd.read_csv(V3, usecols=["source_id", "dr3_source_id"], dtype={"source_id": np.int64, "dr3_source_id": "Int64"}).dropna()
    c = pd.DataFrame({"sid4": c.source_id.values.astype(np.int64), "dr3": c.dr3_source_id.astype(np.int64).values}).drop_duplicates("sid4").drop_duplicates("dr3")
    for m in (a, b, c):
        assert m.sid4.dtype == np.int64 and m.dr3.dtype == np.int64 and m.sid4.is_unique and m.dr3.is_unique
    return {"2MASS-file neighbour": a, "mira_lc position map": b, "release v3": c}


def first_partner(keys, key, other, mp, extra=None, taken_init=None):
    """For int64 keys, the partner id from the first map that has one; returns DataFrame(key, other, route)."""
    rows, left = [], pd.DataFrame({key: np.asarray(keys, np.int64)})
    items = list(mp.items()) + ([extra] if extra is not None else [])
    taken = set(np.asarray(taken_init if taken_init is not None else [], np.int64).tolist())
    for name, m in items:
        if not len(left):
            break
        # one-to-one across maps: a partner claimed by an earlier map is not given to a second star (two DR3 stars reached the same
        # DR4 source through different maps in the first run of 2026-12-17)
        j = left.merge(m[[key, other]][~m[other].isin(taken)], on=key, how="inner")
        j["route"] = name
        rows.append(j)
        taken |= set(j[other].tolist())
        left = left[~left[key].isin(set(j[key].tolist()))]
    out = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=[key, other, "route"])
    assert out[key].is_unique
    return out, left[key].values


def read_side(fname, ids, prefix=""):
    """All columns of a local DR4 side table for these DR4 ids (native byte order); 2D columns are returned separately."""
    with fits.open(fx.CAT_DIR / fname, memmap=True) as h:
        d = h[1].data
        sid = native(d["source_id"]).astype(np.int64)
        w = np.flatnonzero(np.isin(sid, np.asarray(ids, np.int64)))
        scal, arr = {"source_id": sid[w]}, {}
        for c in d.columns.names:
            if c == "source_id":
                continue
            a = native(d[c][w])
            (arr if a.ndim > 1 else scal)[prefix + c] = a
    df = pd.DataFrame(scal)
    assert df.source_id.is_unique
    return df, arr


# ------------------------------------------------------------------ archive
def query(name, sql, upload):
    """Cached archive job (logged in; credentials never printed)."""
    if Q[name].exists():
        say(f"  {name}: cached {Q[name].relative_to(ROOT)}")
        return pd.read_csv(Q[name], low_memory=False)
    s = fx.session()
    res = T.submit(s, sql, upload)
    res.to_csv(Q[name], index=False)
    say(f"  {name}: {len(res):,} rows -> {Q[name].relative_to(ROOT)}")
    return res


def parent_sample(fetch_missing):
    d4 = dr4_dominant()
    d3 = dr3_lpv()
    mp = maps()
    say(f"DR4 LPV catalogue {len(d4):,} (Fourier model {int(d4.has_model.sum()):,}); DR3 LPV catalogue {len(d3):,}")
    in_range4 = d4.has_model & (d4.P4 > PMIN) & (d4.P4 < PMAX)
    A = d4[in_range4 & (d4.A4 >= AMIN)][["sid4"]].copy()
    A["values_source"] = "DR4"
    say(f"DR4 values pass (dominant fundamental 80-1000 d, semi-amplitude >= 0.35): {len(A):,}")
    p3 = d3[d3.pass3]
    say(f"DR3 values pass: {len(p3):,}")
    # ONE global one-to-one DR3 <-> DR4 map, maps in priority order (a pair is added only if neither id is taken), used in both
    # directions so that a star selected by its DR4 values and by its DR3 values gets the same pair
    G, t4, t3 = [], set(), set()
    for name, m in mp.items():
        mm = m[~m.sid4.isin(t4) & ~m.dr3.isin(t3)][["sid4", "dr3"]].assign(route=name)
        G.append(mm)
        t4 |= set(mm.sid4.tolist())
        t3 |= set(mm.dr3.tolist())
    G = pd.concat(G, ignore_index=True)
    j = p3[["dr3_source_id"]].rename(columns={"dr3_source_id": "dr3"}).merge(G, on="dr3", how="inner")
    nodr4 = np.setdiff1d(p3.dr3_source_id.values, j.dr3.values)
    if len(nodr4):
        sql = ("SELECT u.dr3_source_id, nb.source_id, nb.angular_distance FROM TAP_UPLOAD.ids AS u JOIN gaiadr4.dr3_neighbourhood AS nb "
               "ON nb.dr3_source_id = u.dr3_source_id WHERE nb.angular_distance < 200")
        if fetch_missing or Q["dr3_neighbourhood"].exists():
            nb = query("dr3_neighbourhood", sql, pd.DataFrame({"dr3_source_id": np.asarray(nodr4, np.int64)}))
            nb = nb.rename(columns={"dr3_source_id": "dr3", "source_id": "sid4"})
            nb["dr3"], nb["sid4"] = nb.dr3.astype(np.int64), nb.sid4.astype(np.int64)
            nb = nb[~nb.sid4.isin(t4)].sort_values("angular_distance").drop_duplicates("dr3").drop_duplicates("sid4")
            nb = nb[["sid4", "dr3"]].assign(route="gaiadr4.dr3_neighbourhood")
            G = pd.concat([G, nb], ignore_index=True)
            j = pd.concat([j, nb[nb.dr3.isin(set(nodr4.tolist()))][["dr3", "sid4", "route"]]], ignore_index=True)
            nodr4 = np.setdiff1d(nodr4, nb.dr3.values)
    assert G.sid4.is_unique and G.dr3.is_unique and j.dr3.is_unique and j.sid4.is_unique
    say(f"  global DR3<->DR4 map: {len(G):,} pairs (" + ", ".join(f"{k} {v:,}" for k, v in G.route.value_counts().items()) + ")")
    say(f"  DR3-passing stars with a DR4 id: {len(j):,} (" + ", ".join(f"{k} {v:,}" for k, v in j.route.value_counts().items())
        + f"); without: {len(nodr4):,}")
    j = j.merge(d4, on="sid4", how="left")          # left on int64 sid4 that is never missing in j: keeps the ids int64
    assert j.sid4.dtype == np.int64
    in4 = j.has_model.notna()
    j["values_source"] = np.select(
        [~in4, in4 & ~j.has_model.fillna(False).astype(bool), in4 & j.has_model.fillna(False).astype(bool) & ~((j.P4 > PMIN) & (j.P4 < PMAX)),
         in4 & j.has_model.fillna(False).astype(bool) & (j.P4 > PMIN) & (j.P4 < PMAX) & (j.A4 < AMIN)],
        ["DR3: no DR4 LPV row", "DR3: no DR4 light-curve model", "DR3: DR4 dominant period outside 80-1000 d", "drop: DR4 amplitude < 0.35"],
        default="DR4")
    say("  DR3-passing stars by DR4 status: " + ", ".join(f"{k} {v:,}" for k, v in j.values_source.value_counts().items()))
    B = j[j.values_source.str.startswith("DR3")][["dr3", "sid4", "values_source", "route"]].rename(columns={"route": "id_route"})
    Bn = pd.DataFrame({"dr3": np.asarray(nodr4, np.int64)})
    Bn["values_source"] = "DR3: no DR4 counterpart"
    # DR4 -> DR3 for the DR4-passing stars
    a3 = G.rename(columns={"route": "id_route"}).assign(dr3=lambda x: x.dr3.astype("Int64"))
    A = A.merge(a3, on="sid4", how="left")                      # sid4 int64 on both sides; dr3 already Int64 (no float round trip)
    assert str(A.dr3.dtype) == "Int64"
    # a B star whose DR4 id is already an A row is the same star (should not happen: B needs DR4 to fail)
    clash4 = B.sid4.isin(set(A.sid4.tolist()))
    clash3 = B.dr3.isin(set(A.dr3.dropna().astype(np.int64).tolist()))
    say(f"  overlaps removed: DR4 id already selected {int(clash4.sum()):,}; DR3 id already selected {int(clash3.sum()):,}")
    B = B[~clash4 & ~clash3]
    par = pd.concat([A.assign(sid4=A.sid4.astype("Int64")), B.assign(sid4=B.sid4.astype("Int64"), dr3=B.dr3.astype("Int64")),
                     Bn.assign(dr3=Bn.dr3.astype("Int64"), sid4=pd.array([pd.NA] * len(Bn), dtype="Int64"))], ignore_index=True)
    par["id_route"] = par.id_route.fillna("DR4 only (no DR3 partner)")
    par.loc[par.values_source.eq("DR3: no DR4 counterpart"), "id_route"] = "no DR4 counterpart"
    d4dup, d3dup = par.sid4.dropna().duplicated().sum(), par.dr3.dropna().duplicated().sum()
    assert d4dup == 0 and d3dup == 0, f"duplicated DR4 ids {d4dup}, DR3 ids {d3dup}"
    say(f"merged sample before the YSO cut: {len(par):,} (" + ", ".join(f"{k} {v:,}" for k, v in par.values_source.value_counts().items()) + ")")
    return par, d4, d3, mp


def classifier(par, fetch):
    ids = par.sid4.dropna().astype(np.int64).unique()
    sql = ("SELECT u.source_id AS uid, c.* FROM TAP_UPLOAD.ids AS u LEFT OUTER JOIN gaiadr4.vari_classifier_result AS c "
           "ON c.source_id = u.source_id AND (c.classifier_name = 'Ovr' OR c.classifier_name = 'OvrCv')")
    if not (fetch or Q["classifier"].exists()):
        sys.exit("classifier query not cached: run with 'fetch'")
    c = query("classifier", sql, pd.DataFrame({"source_id": ids}))
    c["sid4"] = c.uid.astype(np.int64)
    c = c.drop(columns=["uid"] + (["source_id"] if "source_id" in c.columns else []))
    c = c.rename(columns={"solution_id": "classifier_solution_id"})
    c["train"] = c.used_in_training.astype(str).str.lower().eq("true")
    trained = c.groupby("sid4").train.transform("any")
    keep = (c.classifier_name.eq("OvrCv") & trained) | (c.classifier_name.eq("Ovr") & ~trained)
    c = c[keep].drop(columns=["train"])
    assert c.sid4.is_unique
    say(f"classifier rows: {len(c):,} of {len(ids):,} DR4 ids (OvrCv for training sources: {int(c.classifier_name.eq('OvrCv').sum()):,})")
    return c


def non_lpv_side(ids, fetch):
    """Astrometry and photometry of selected DR4 sources that are not DR4 LPV rows (archive; all columns)."""
    out = {}
    up = pd.DataFrame({"source_id": np.asarray(ids, np.int64)})
    for name, table in [("astrometry_non_lpv", "all_source_astrometry"), ("photometry_non_lpv", "all_source_photometry"),
                        ("flags_non_lpv", "all_source_flags")]:
        if not len(up):
            out[name] = pd.DataFrame({"source_id": np.array([], np.int64)})
            continue
        if not (fetch or Q[name].exists()):
            sys.exit(f"{name} not cached: run with 'fetch'")
        try:
            r = query(name, f"SELECT t.* FROM TAP_UPLOAD.ids AS u JOIN gaiadr4.{table} AS t ON t.source_id = u.source_id", up)
            r["source_id"] = r.source_id.astype(np.int64)
            out[name] = r.drop_duplicates("source_id")
        except Exception as e:                                      # noqa: BLE001 - reported, the columns then stay empty
            say(f"  {name}: query failed ({type(e).__name__}: {str(e)[:120]}); these columns stay empty for non-LPV sources")
            out[name] = pd.DataFrame({"source_id": np.array([], np.int64)})
    return out


VALUE_ADDED = [
    ("source_id", "", "Gaia DR4 source_id (int64; empty for the few stars with no DR4 counterpart)"),
    ("dr3_source_id", "", "Gaia DR3 source_id (int64; empty for DR4 sources with no DR3 partner)"),
    ("id_route", "", "how the DR3 and DR4 ids were paired: DR4 LPV x 2MASS file (nearest DR3 neighbour), mira_lc position map, release v3, gaiadr4.dr3_neighbourhood (< 200 mas), or none"),
    ("in_dr4_lpv_catalogue", "", "the DR4 source is a row of gaiadr4.vari_long_period_variable"),
    ("values_source", "", "which catalogue's period and amplitude select the star: DR4 (dominant fundamental), or DR3 when the star has no DR4 LPV row / no DR4 light-curve model / a DR4 dominant period outside 80-1000 d / no DR4 counterpart"),
    ("period", "d", "period used for the selection (80 < P < 1000 d)"),
    ("amplitude_g", "mag", "G-band semi-amplitude used for the selection (>= 0.35 mag)"),
    ("period_dr4_dominant", "d", "DR4: the fundamental (model_phot_frequency[0], [2], [4]) with the largest model_g_amplitude"),
    ("amplitude_g_dr4_dominant", "mag", "DR4: its G semi-amplitude"),
    ("period_distance", "d", "period used for the period-luminosity relation"),
    ("period_distance_source", "", "DR4 dominant fundamental / Lomb-Scargle of the DR4 epoch G photometry (release v3; stars without a DR4 model) / DR3"),
    ("logp", "", "log10(period_distance / d)"),
    ("period_dr3_dr4_disagree", "", "DR3 and DR4 dominant periods differ by more than 0.15 dex (which one is right is not established)"),
    ("yso_prob", "", "max(prob_lpv, prob_m) of the DR4 classifier (OvrCv row for training sources, Ovr otherwise); > 0.8 for every row"),
    ("chem_sm23", "", "O / C from the Gaia DR3 XP-spectra classification of Sanders & Matsunaga (2023) (is_cstar_highamp_xpspectrum, else is_cstar_xpspectrum); empty = no class. The DR4 RP classification is the Gaia column chemical_type"),
    ("origin", "", "MW / LMC / SMC / Sgr / GC / other (definition below)"),
    ("gc_name", "", "globular cluster of the GC members (release v3)"),
    ("ra_adopted, dec_adopted", "deg", "Gaia DR4 position, else the Gaia DR3 position (position_source)"),
    ("l, b", "deg", "Galactic coordinates of (ra_adopted, dec_adopted)"),
    ("pml, pmb", "mas/yr", "DR4 proper motion in Galactic coordinates (mu_l cos b, mu_b)"),
    ("tmass_source", "", "where the 2MASS photometry comes from: the DR4 LPV x 2MASS cross-match, or mira_lc's DR3 2MASS best neighbour"),
    ("W_JKs, e_W_JKs", "mag", "Ks - 0.686 (J - Ks) and its error (2MASS J and Ks of quality A-C)"),
    ("M_W, e_M_W", "mag", "absolute W_JKs from our LMC relation (Sect. 2.1, Eq. 1) and its intrinsic scatter sigma(P) (Eq. 2); empty for C-rich stars"),
    ("dm, e_dm", "mag", "distance modulus W_JKs - M_W and its error, sigma(P) (+) the 2MASS errors"),
    ("d_kpc, e_d_kpc", "kpc", "heliocentric distance 10^(dm/5 - 2) and its linearised 1 sigma error (the error is Gaussian in dm, not in d)"),
    ("distance_note", "", "O-rich (SM23) / no SM23 class, O-rich relation assumed / none: C-rich / none: no 2MASS J and Ks of quality A-C"),
    ("v_los, e_v_los", "km/s", "systemic barycentric line-of-sight velocity from the DR4 epoch RVS spectra (mira_lc release v3) and its uncertainty"),
    ("v_los_flag, v_los_reliable", "", "release v3 quality bits (0 = reliable; see the release README) and v_los_flag == 0"),
    ("has_6d", "", "distance, DR4 proper motion and a reliable v_los"),
    ("x, y, z", "kpc", "Galactocentric position: Sun at x = -8.122, y toward l = 90 deg, z toward the NGP (z_sun = 20.8 pc)"),
    ("R, phi", "kpc, deg", "cylindrical radius and azimuth phi = atan2(y, x) (Sun at phi = 180 deg)"),
    ("vx, vy, vz", "km/s", "Galactocentric velocity (v_sun = (12.9, 245.6, 7.78) km/s)"),
    ("vR, vphi", "km/s", "v_R = (x vx + y vy)/R; v_phi = -(x vy - y vx)/R, positive along Galactic rotation"),
    ("e_x ... e_vphi", "", "half the 16-84% range of 200 Monte Carlo draws of dm, (pmra, pmdec) with pmra_pmdec_corr, and v_los"),
    ("in_galactic_6d_sample", "", "has_6d, chem_sm23 = O, origin = MW, d_kpc < 30 (the sample of the kinematic maps)"),
    ("in_previous_modelling_sample", "", "in the 37,447 Miras modelled before this catalogue (v2 velocities; for comparison only)"),
]


def write_readme(t, n_arrays):
    L = [f"# Gaia DR4 Mira candidate catalogue (value-added): `{OUT.name}.fits` / `.csv`", "",
         f"Made by `mira_dynamics_dr4/scripts/make_final_gaia_dr4_mira_candidate_catalogue.py` (fetch, then build). {len(t):,} rows, "
         f"{len(t.columns)} columns in the FITS file ({n_arrays} array columns, which the CSV omits). Ids are int64: read the CSV with "
         "`dtype={'source_id': 'Int64', 'dr3_source_id': 'Int64'}` (floats round 19-digit ids).", "",
         "## Selection (every row passes)", "",
         "- 80 < P < 1000 d and G semi-amplitude >= 0.35 mag. The Gaia DR4 values (the dominant fundamental of the DR4 light-curve model) "
         "decide wherever DR4 has a model with a dominant period inside 80-1000 d; otherwise the Gaia DR3 LPV values (`values_source`).",
         "- Young stellar objects removed: max(prob_lpv, prob_m) > 0.8 in gaiadr4.vari_classifier_result (OvrCv row for training sources, "
         "Ovr otherwise).", "- No chemistry cut: `chem_sm23` and the Gaia `chemical_type` are given; the paper's dynamical sample uses "
         "chem_sm23 = O.", "",
         "## Origin", "",
         "- GC: the globular-cluster Miras of the velocity release (gc_name).",
         "- LMC / SMC / Sgr: inside the sky aperture AND distance modulus in the window; without a distance, the DR4 proper motion within "
         "the tolerance of the system's mean:"]
    for k, v in SYSTEMS.items():
        L.append(f"  - {k}: within {v['r']} deg of (ra, dec) = {v['c']}; dm {v['dm'][0]}-{v['dm'][1]}; or (pmra, pmdec) within "
                 f"{v['tol']} mas/yr of {v['pm']}.")
    L += ["- other: within 2.5 deg of M31 or 1 deg of M33, or d > 50 kpc.", "- MW: the rest.", "",
          "## Value-added columns", "", "| column | unit | meaning |", "|---|---|---|"]
    L += [f"| `{c}` | {u_} | {m} |" for c, u_, m in VALUE_ADDED]
    L += ["", "## Gaia and external columns (unchanged, as published)", "",
          "- Gaia DR4 vari_long_period_variable: all 46 columns (`model_*` Fourier arrays in the FITS file only; fundamentals at indices "
          "0, 2, 4, ordered by the number of bands, not by amplitude; phases in radians).",
          "- Gaia DR4 all_source_astrometry, all_source_photometry + all_source_flags, vari_summary, all_source_rvs (the Gaia pipeline "
          "radial velocities, not used here) for the LPV rows; astrometry and photometry from the archive for the selected sources that "
          "are not DR4 LPV rows.",
          "- Gaia DR4 vari_classifier_result: the classifier row used for the YSO cut (prob_* for all classes; `classifier_solution_id`).",
          "- Gaia DR3: vari_long_period_variable and vari_classifier_result (prefix `dr3_`; `dr3_period` = 1 / dr3_frequency).",
          "- Sanders & Matsunaga (2023) XP classification (prefix `sm23_`).",
          "- 2MASS PSC: j_m, h_m, ks_m, their errors, ph_qual, tmass_designation and the cross-match columns (DR4 -> DR3 neighbour "
          "columns prefixed `xm_`).",
          "- Line-of-sight velocity release v3 (mira_lc, 2026-12-17): `v_los`, `e_v_los`, `v_los_flag`, `v_los_reliable`, and its other "
          "columns with the prefix `v3_`.", "",
          "## Frame and relation", "",
          f"- PL relation: {R['label']}; sigma(P) = {R['err_label']}.",
          "- Solar frame: R0 = 8.122 kpc, z_sun = 20.8 pc, v_sun = (12.9, 245.6, 7.78) km/s (AGAMA, observe.to_galactocentric).", ""]
    gal = np.asarray(t["in_galactic_6d_sample"]).astype(bool)
    modl = gal & (np.asarray(t["R"]) < 8) & (np.asarray(t["e_dm"]) < 0.4) & (np.asarray(t["logp"]) <= 2.6)
    prev = np.asarray(t["in_previous_modelling_sample"]).astype(bool)
    L += ["## For the dynamical analysis", "",
          f"- Galactic 6D sample: `in_galactic_6d_sample` ({int(gal.sum()):,} stars): has_6d, chem_sm23 = O, origin = MW, d_kpc < 30.",
          f"- Modelling sample of the paper: `in_galactic_6d_sample & (R < 8) & (e_dm < 0.4) & (logp <= 2.6)` -> **{int(modl.sum()):,}** stars "
          f"(previously 37,447 with the DR3-based selection and the v2 velocities; {int((modl & prev).sum()):,} in common).",
          "- 6D inputs for orbit integration: l, b, d_kpc, pml, pmb, v_los (barycentric), with the solar frame given above; or x..vphi directly.",
          "- Distance errors for forward modelling: e_dm (Gaussian in distance modulus).", "",
          "## Reading the files", "",
          "- FITS (master): `astropy.table.Table.read(...)`. Text columns come back as bytes (decode them), and empty text cells as "
          "masked. Array columns (`model_*`) are only here.",
          "- CSV: `pandas.read_csv(..., dtype={'source_id': 'Int64', 'dr3_source_id': 'Int64'}, low_memory=False)`.", ""]
    rp = OUT.parent / (OUT.name + "_README.md")
    rp.write_text("\n".join(L))
    say(f"wrote {rp.relative_to(ROOT)}")

# ------------------------------------------------------------------ build
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["fetch", "build"])
    fetch = ap.parse_args().mode == "fetch"
    par, d4, d3, mp = parent_sample(fetch)
    clf = classifier(par, fetch)
    par = par.merge(clf.assign(sid4=clf.sid4.astype("Int64")), on="sid4", how="left")
    par["yso_prob"] = np.fmax(par.prob_lpv.astype(float), par.prob_m.astype(float))
    ok = par.yso_prob > YSO
    say(f"YSO cut (max(prob_lpv, prob_m) > {YSO}): pass {int(ok.sum()):,}; fail {int((~ok & par.yso_prob.notna()).sum()):,}; "
        f"no classifier row {int(par.yso_prob.isna().sum()):,}")
    for vs, g in par.groupby("values_source"):
        say(f"  {vs}: {len(g):,} -> {int((g.yso_prob > YSO).sum()):,}")
    cat = par[ok].reset_index(drop=True)
    n = len(cat)
    lpv_ids = set(d4.sid4.tolist())
    cat["in_dr4_lpv_catalogue"] = cat.sid4.isin(list(lpv_ids)).fillna(False).astype(bool)
    non_lpv = cat.sid4[cat.sid4.notna() & ~cat.in_dr4_lpv_catalogue].astype(np.int64).values
    nl = non_lpv_side(non_lpv, fetch)
    if fetch:
        say("fetch done")
        return

    # ---- DR4 LPV catalogue (all columns) and side tables
    arrays = {}
    want = cat.sid4.dropna().astype(np.int64).values
    blocks = []
    lpv_df, lpv_arr = read_side(fx.LPV_FILE.name, want)
    blocks.append(("DR4 LPV", lpv_df, lpv_arr))
    for key, fname in SIDE.items():
        df, arr = read_side(fname, want)
        blocks.append((key, df, arr))
    names = set(cat.columns)
    for key, df, arr in blocks:
        clash = (set(df.columns) - {"source_id"}) & names
        assert not clash, (key, clash)
        names |= set(df.columns)
        pos = positions(df.source_id.values, cat.sid4)
        for c in df.columns:
            if c != "source_id":
                place(cat, c, df[c].values, pos)
        for c, a in arr.items():
            full = np.full((n,) + a.shape[1:], np.nan)
            full[pos >= 0] = a[pos[pos >= 0]]
            arrays[c] = full
        say(f"  {key}: {int((pos >= 0).sum()):,} rows matched")
    # non-LPV DR4 sources: fill the side-table columns that the archive tables share
    for name, df in nl.items():
        if not len(df):
            continue
        pos = positions(df.source_id.values, cat.sid4)
        filled = 0
        for c in df.columns:
            if c in cat.columns and c != "source_id":
                m = pos >= 0
                cat.loc[m, c] = df[c].values[pos[m]]
                filled += 1
        say(f"  {name}: {int((pos >= 0).sum()):,} non-LPV sources, {filled} shared columns filled")

    # ---- DR3 LPV + classifier, SM23
    d3c = d3.drop(columns=["pass3"]).rename(columns={c: "dr3_" + c for c in d3.columns if c not in ("dr3_source_id", "pass3")})
    d3c = d3c.rename(columns={"dr3_P3": "dr3_period"})
    cat = cat.merge(d3c.assign(dr3=d3c.dr3_source_id.astype("Int64")).drop(columns=["dr3_source_id"]), on="dr3", how="left")
    with fits.open(SM23, memmap=True) as h:
        t = h[1].data
        sm = pd.DataFrame({("sm23_" + c if c != "source_id" else "dr3"): native(t[c]) for c in t.columns.names})
    sm["dr3"] = sm.dr3.astype(np.int64)
    cat = cat.merge(sm.assign(dr3=sm.dr3.astype("Int64")), on="dr3", how="left")
    hi, lo = cat.sm23_is_cstar_highamp_xpspectrum.astype(float), cat.sm23_is_cstar_xpspectrum.astype(float)
    xp = np.where(np.isfinite(hi) & (hi >= 0), hi, np.where(np.isfinite(lo) & (lo >= 0), lo, -1))
    cat["chem_sm23"] = np.select([xp == 0, xp == 1], ["O", "C"], default="")
    assert len(cat) == n

    # ---- 2MASS: the DR4 LPV x 2MASS file; else mira_lc's DR3-keyed 2MASS (zs23, extra)
    tm, _ = read_side(fx.MERGED.name, want)
    tm = tm.rename(columns={c: "xm_" + c for c in tm.columns if c.startswith("dr3_")})
    pos = positions(tm.source_id.values, cat.sid4)
    for c in tm.columns:
        if c != "source_id":
            place(cat, c, tm[c].values, pos)
    cat["tmass_source"] = np.where(pos >= 0, "DR4 LPV x 2MASS file", "")
    fb = pd.concat([pd.read_parquet(LC / "tmass_phot_zs23.parquet"), pd.read_parquet(LC / "tmass_phot_extra.parquet")]).drop_duplicates("source_id")
    fb["dr3"] = fb.source_id.astype(np.int64)
    need = (pos < 0) & cat.dr3.notna().values
    fpos = positions(fb.dr3.values, cat.dr3)
    use = need & (fpos >= 0)
    for c_cat, c_fb in [("j_m", "j_m"), ("j_msigcom", "j_msigcom"), ("h_m", "h_m"), ("h_msigcom", "h_msigcom"), ("ks_m", "ks_m"),
                        ("ks_msigcom", "ks_msigcom"), ("ph_qual", "ph_qual"), ("tmass_designation", "designation")]:
        cat.loc[use, c_cat] = fb[c_fb].values[fpos[use]]
    cat.loc[use, "tmass_source"] = "mira_lc DR3 2MASS best neighbour"
    say(f"2MASS: DR4 LPV x 2MASS file {int((pos >= 0).sum()):,}; mira_lc DR3 fallback {int(use.sum()):,}; none {int((cat.tmass_source == '').sum()):,}")

    # ---- velocities: release v3
    v3 = pd.read_csv(V3, low_memory=False, dtype={"source_id": np.int64, "dr3_source_id": "Int64"})
    assert v3.source_id.is_unique
    v3 = v3.drop(columns=[c for c in V3_DUPLICATES if c != "source_id"])
    v3 = v3.rename(columns={"v0": "v_los", "e_v0": "e_v_los", "flag": "v_los_flag", "reliable": "v_los_reliable"})
    v3 = v3.rename(columns={c: "v3_" + c for c in v3.columns if c not in ("source_id", "v_los", "e_v_los", "v_los_flag", "v_los_reliable")})
    vpos = positions(v3.source_id.values, cat.sid4)
    for c in v3.columns:
        if c != "source_id":
            place(cat, c, v3[c].values, vpos)
    rel = cat.v_los_flag.astype(float).eq(0)
    say(f"velocities (v3): measured {int(np.isfinite(cat.v_los.astype(float)).sum()):,}; reliable (flag 0) {int(rel.sum()):,}; "
        f"v3 rows not in the catalogue {len(v3) - int((vpos >= 0).sum()):,}")

    # ---- adopted period / amplitude; period for the distance
    isdr4 = cat.values_source.eq("DR4")
    cat = cat.merge(d4[["sid4", "P4", "A4"]].assign(sid4=d4.sid4.astype("Int64")), on="sid4", how="left")
    cat["period_dr4_dominant"], cat["amplitude_g_dr4_dominant"] = cat.pop("P4"), cat.pop("A4")
    cat["period"] = np.where(isdr4, cat.period_dr4_dominant, cat.dr3_period)
    cat["amplitude_g"] = np.where(isdr4, cat.amplitude_g_dr4_dominant, cat.dr3_amplitude)
    assert ((cat.period > PMIN) & (cat.period < PMAX) & (cat.amplitude_g >= AMIN)).all()
    ls = cat.values_source.eq("DR3: no DR4 light-curve model") & cat.v3_period_src.astype(str).eq("ls_g") & np.isfinite(cat.v3_period.astype(float))
    cat["period_distance"] = np.where(ls, cat.v3_period.astype(float), cat.period)
    cat["period_distance_source"] = np.where(isdr4, "DR4 dominant fundamental", np.where(ls, "Lomb-Scargle of the DR4 epoch G photometry (release v3)", "DR3"))
    cat["logp"] = np.log10(cat.period_distance.astype(float))
    both = np.isfinite(cat.period_dr4_dominant.astype(float)) & np.isfinite(cat.dr3_period.astype(float))
    cat["period_dr3_dr4_disagree"] = both & (np.abs(np.log10(cat.period_dr4_dominant.astype(float) / cat.dr3_period.astype(float))) > 0.15)

    # ---- positions (DR4 astrometry; DR3 position from mira_lc when there is no DR4 astrometry)
    ra, dec = cat.ra.astype(float).values, cat.dec.astype(float).values
    cat["position_source"] = np.where(np.isfinite(ra), "Gaia DR4", "")
    miss = ~np.isfinite(ra) & cat.dr3.notna().values
    if miss.any():
        g3 = pd.concat([pd.read_parquet(LC / f, columns=["source_id", "ra", "dec"]) for f in ("gaia_source_zs23.parquet", "gaia_source_extra.parquet")]).drop_duplicates("source_id")
        gp = positions(g3.source_id.astype(np.int64).values, cat.dr3)
        u_ = miss & (gp >= 0)
        ra[u_], dec[u_] = g3.ra.values[gp[u_]], g3.dec.values[gp[u_]]
        cat.loc[u_, "position_source"] = "Gaia DR3 (no DR4 astrometry)"
    cat["ra_adopted"], cat["dec_adopted"] = ra, dec
    say(f"positions: DR4 {int((cat.position_source == 'Gaia DR4').sum()):,}; DR3 fallback {int((cat.position_source != 'Gaia DR4').sum() - (cat.position_source == '').sum()):,}; "
        f"none {int((cat.position_source == '').sum()):,}")
    okpos = np.isfinite(ra)
    gl, gb = np.full(n, np.nan), np.full(n, np.nan)
    pml, pmb = np.full(n, np.nan), np.full(n, np.nan)
    pmra, pmdec = cat.pmra.astype(float).values, cat.pmdec.astype(float).values
    c = SkyCoord(ra=ra[okpos] * u.deg, dec=dec[okpos] * u.deg).galactic
    gl[okpos], gb[okpos] = c.l.deg, c.b.deg
    # the (pmra, pmdec) -> (pml*, pmb) rotation of each star, from two unit vectors (linear, used again for the Monte Carlo)
    rot = np.full((n, 2, 2), np.nan)
    for k, (x1, x2) in enumerate([(1.0, 0.0), (0.0, 1.0)]):
        cc = SkyCoord(ra=ra[okpos] * u.deg, dec=dec[okpos] * u.deg, pm_ra_cosdec=np.full(okpos.sum(), x1) * u.mas / u.yr,
                      pm_dec=np.full(okpos.sum(), x2) * u.mas / u.yr).galactic
        rot[okpos, 0, k], rot[okpos, 1, k] = cc.pm_l_cosb.to_value(u.mas / u.yr), cc.pm_b.to_value(u.mas / u.yr)
    pml = rot[:, 0, 0] * pmra + rot[:, 0, 1] * pmdec
    pmb = rot[:, 1, 0] * pmra + rot[:, 1, 1] * pmdec
    cat["l"], cat["b"], cat["pml"], cat["pmb"] = gl, gb, pml, pmb

    # ---- distances
    q = cat.ph_qual.fillna("").astype(str)
    J, K = cat.j_m.astype(float).values, cat.ks_m.astype(float).values
    eJ, eK = cat.j_msigcom.astype(float).fillna(0.03).values, cat.ks_msigcom.astype(float).fillna(0.03).values
    jk_ok = (q.str.len() >= 3) & q.str[0].isin(list("ABC")) & q.str[2].isin(list("ABC")) & np.isfinite(J) & np.isfinite(K)
    crich = cat.chem_sm23.eq("C") | (cat.chem_sm23.eq("") & cat.chemical_type.fillna("").astype(str).str.strip().eq("C"))
    lp = cat.logp.values
    W = np.where(jk_ok, K - R["e"] * (J - K), np.nan)
    eW = np.where(jk_ok, np.hypot((1 + R["e"]) * eK, R["e"] * eJ), np.nan)
    M, eM = mag(R, lp), sigma_dm(R, lp)
    dist_ok = jk_ok & ~crich & np.isfinite(M)
    cat["W_JKs"], cat["e_W_JKs"] = W, eW
    cat["M_W"], cat["e_M_W"] = np.where(dist_ok, M, np.nan), np.where(dist_ok, eM, np.nan)
    cat["dm"] = np.where(dist_ok, W - M, np.nan)
    cat["e_dm"] = np.where(dist_ok, np.hypot(eM, eW), np.nan)
    cat["d_kpc"] = 10 ** (cat.dm / 5 - 2)
    cat["e_d_kpc"] = cat.d_kpc * np.log(10) / 5 * cat.e_dm
    cat["distance_note"] = np.select(
        [crich, ~jk_ok, cat.chem_sm23.eq("O"), cat.chem_sm23.eq("")],
        ["none: C-rich", "none: no 2MASS J and Ks of quality A-C", "O-rich (SM23)", "no SM23 class; O-rich relation assumed"], default="")
    say(f"distances: {int(dist_ok.sum()):,} (" + ", ".join(f"{k} {v:,}" for k, v in cat.distance_note.value_counts().items()) + ")")

    # ---- origin
    dm = cat.dm.values
    cat["origin"], cat["gc_name"] = "MW", cat.v3_gc_cluster.astype(object).where(cat.v3_gc_cluster.notna(), "")
    for name, s in SYSTEMS.items():
        insky = sep(ra, dec, *s["c"]) < s["r"]
        pm_ok = np.hypot(pmra - s["pm"][0], pmdec - s["pm"][1]) < s["tol"]
        member = insky & np.where(np.isfinite(dm), (dm > s["dm"][0]) & (dm < s["dm"][1]), pm_ok)
        cat.loc[member, "origin"] = name
    for name, (c0, r0) in OTHER_APERTURES.items():
        cat.loc[sep(ra, dec, *c0) < r0, "origin"] = "other"
    cat.loc[cat.origin.eq("MW") & (cat.d_kpc > 50), "origin"] = "other"
    cat.loc[cat.gc_name.ne(""), "origin"] = "GC"
    say("origin: " + ", ".join(f"{k} {v:,}" for k, v in cat.origin.value_counts().items()))

    # ---- 6D and Monte Carlo uncertainties
    vlos, evl = cat.v_los.astype(float).values, cat.e_v_los.astype(float).values
    has6 = np.isfinite(cat.d_kpc.values) & np.isfinite(pml) & np.isfinite(pmb) & rel.values & np.isfinite(vlos)
    cat["has_6d"] = has6
    cols6 = ["x", "y", "z", "R", "phi", "vx", "vy", "vz", "vR", "vphi"]

    def six(l_, b_, d_, pl_, pb_, v_):
        x, y, z, vx, vy, vz = to_galactocentric(l_, b_, d_, pl_, pb_, v_)
        Rc = np.hypot(x, y)
        return dict(x=x, y=y, z=z, R=Rc, phi=np.degrees(np.arctan2(y, x)), vx=vx, vy=vy, vz=vz,
                    vR=(x * vx + y * vy) / Rc, vphi=-(x * vy - y * vx) / Rc)

    i6 = np.flatnonzero(has6)
    base = six(gl[i6], gb[i6], cat.d_kpc.values[i6], pml[i6], pmb[i6], vlos[i6])
    for k in cols6:
        cat[k] = np.nan
        cat.loc[i6, k] = base[k]
    rng = np.random.default_rng(20261217)
    ND, CH = 200, 50
    draws = {k: np.empty((ND, len(i6))) for k in cols6}
    e_ra, e_de = cat.pmra_error.astype(float).values[i6], cat.pmdec_error.astype(float).values[i6]
    rho = cat.pmra_pmdec_corr.astype(float).fillna(0).values[i6]
    for s0 in range(0, ND, CH):
        k_ = min(CH, ND - s0)
        z = rng.standard_normal((4, k_, len(i6)))
        dmd = cat.dm.values[i6] + cat.e_dm.values[i6] * z[0]
        pra = pmra[i6] + e_ra * z[1]
        pde = pmdec[i6] + e_de * (rho * z[1] + np.sqrt(1 - rho ** 2) * z[2])
        pl_ = rot[i6, 0, 0] * pra + rot[i6, 0, 1] * pde
        pb_ = rot[i6, 1, 0] * pra + rot[i6, 1, 1] * pde
        vv = vlos[i6] + evl[i6] * z[3]
        o = six(np.broadcast_to(gl[i6], (k_, len(i6))).ravel(), np.broadcast_to(gb[i6], (k_, len(i6))).ravel(),
                (10 ** (dmd / 5 - 2)).ravel(), pl_.ravel(), pb_.ravel(), vv.ravel())
        for k in cols6:
            draws[k][s0:s0 + k_] = o[k].reshape(k_, len(i6))
    for k in cols6:
        dd = draws[k]
        if k == "phi":
            dd = (dd - base["phi"] + 180) % 360 - 180
        p16, p84 = np.percentile(dd, [16, 84], axis=0)
        cat["e_" + k] = np.nan
        cat.loc[i6, "e_" + k] = (p84 - p16) / 2
    say(f"6D: {int(has6.sum()):,} stars (distance, proper motion, reliable v_los); Monte Carlo {ND} draws")

    # ---- analysis flags
    cat["in_galactic_6d_sample"] = has6 & cat.chem_sm23.eq("O").values & cat.origin.eq("MW").values & (cat.d_kpc.values < 30)
    with h5py.File(MOD) as f:
        mod_ids = f["source_id"][:].astype(np.int64)
    modset = set(mod_ids[np.load(MASK)].tolist())
    prev = cat.dr3.isin(list(modset)).fillna(False).astype(bool) | cat.sid4.isin(list(modset)).fillna(False).astype(bool)
    cat["in_previous_modelling_sample"] = prev.values
    gal = cat.in_galactic_6d_sample
    say(f"Galactic 6D sample (6D, SM23 O-rich, origin MW, d < 30): {int(gal.sum()):,}; with R < 8, e_dm < 0.4, log P <= 2.6: "
        f"{int((gal & (cat.R < 8) & (cat.e_dm < 0.4) & (cat.logp <= 2.6)).sum()):,}")
    say(f"previous modelling sample (37,447 ids of {MOD.name}): matched {int(prev.sum()):,}; of these still in the Galactic 6D sample "
        f"{int((prev & gal).sum()):,}; values_source " + ", ".join(f"{k} {v:,}" for k, v in cat.values_source[prev].value_counts().items()))
    say(f"period: DR3 and DR4 disagree by > 0.15 dex: {int(cat.period_dr3_dr4_disagree.sum()):,}; in the Galactic 6D sample {int((cat.period_dr3_dr4_disagree & gal).sum()):,}")

    # ---- columns and output
    cat = cat.rename(columns={"sid4": "source_id", "dr3": "dr3_source_id"})
    first = ["source_id", "dr3_source_id", "id_route", "in_dr4_lpv_catalogue", "values_source", "period", "amplitude_g", "period_dr4_dominant",
             "amplitude_g_dr4_dominant", "period_distance", "period_distance_source", "logp", "period_dr3_dr4_disagree", "yso_prob",
             "chem_sm23", "origin", "gc_name", "ra_adopted", "dec_adopted", "position_source", "l", "b", "pml", "pmb", "tmass_source",
             "W_JKs", "e_W_JKs", "M_W", "e_M_W", "dm", "e_dm", "d_kpc", "e_d_kpc", "distance_note", "v_los", "e_v_los", "v_los_flag",
             "v_los_reliable", "has_6d"] + cols6 + ["e_" + k for k in cols6] + ["in_galactic_6d_sample", "in_previous_modelling_sample"]
    rest = [c for c in cat.columns if c not in first]
    cat = cat[first + rest]
    assert cat.source_id.dropna().is_unique and cat.dr3_source_id.dropna().is_unique
    t = Table()
    for c in cat.columns:
        s_ = cat[c]
        dt = str(s_.dtype)
        if c in ("source_id", "dr3_source_id") or dt == "Int64":
            t[c] = MaskedColumn(s_.fillna(0).astype(np.int64).values, mask=s_.isna().values, dtype=np.int64)
        elif dt == "boolean":
            t[c] = MaskedColumn(s_.fillna(False).astype(bool).values, mask=s_.isna().values)
        elif s_.dtype == object:
            num = pd.to_numeric(s_, errors="coerce")
            if num.notna().sum() == s_.notna().sum() and s_.notna().any() and not s_.map(lambda x: isinstance(x, (bool, np.bool_, str))).any():
                t[c] = Column(num.values.astype(float))
            else:
                t[c] = Column(np.array(s_.where(s_.notna(), "").astype(str).tolist(), dtype=str))      # fixed-width unicode for FITS
        else:
            t[c] = Column(s_.values)
    for c, a in arrays.items():
        t[c] = Column(a)
    t.meta["COMMENT"] = ["Gaia DR4 Mira candidate catalogue (value-added); see the _README.md",
                         "made by mira_dynamics_dr4/scripts/make_final_gaia_dr4_mira_candidate_catalogue.py"]
    t.write(OUT.with_suffix(".fits"), overwrite=True)
    csv = cat.copy()
    csv["source_id"] = cat.source_id.astype("Int64")
    csv["dr3_source_id"] = cat.dr3_source_id.astype("Int64")
    csv.to_csv(OUT.with_suffix(".csv"), index=False)
    say(f"wrote {OUT.with_suffix('.fits').relative_to(ROOT)} ({len(t):,} rows, {len(t.columns)} columns incl. {len(arrays)} array columns) "
        f"and {OUT.with_suffix('.csv').relative_to(ROOT)} ({len(csv.columns)} columns, arrays omitted)")
    # round trip of the ids through the CSV
    back = pd.read_csv(OUT.with_suffix(".csv"), usecols=["source_id", "dr3_source_id"], dtype={"source_id": "Int64", "dr3_source_id": "Int64"})
    assert back.source_id.equals(csv.source_id.reset_index(drop=True)) and back.dr3_source_id.equals(csv.dr3_source_id.reset_index(drop=True))
    say("ids survive the CSV round trip (int64)")
    write_readme(t, len(arrays))
    SUMMARY.write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
