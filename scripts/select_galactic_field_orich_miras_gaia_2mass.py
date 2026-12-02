"""O-rich Mira candidates in the Galactic field from Gaia DR4 + 2MASS, selected as in the LMC
(PROGRESS 2026-12-02, "O-rich Miras only, by the Gaia-2MASS diagram"): Delta G >= 0.3, 2MASS J and Ks quality A-C, and
the Gaia-2MASS O-rich criterion of Lebzelter et al. 2018 (A&A 616, L13, Table A.1).

The LMC criterion is  Delta W = W_RP - W_K < 0.7 + 0.15 (Ks - 10.8)^2  in apparent LMC Ks, with
W_RP = G_RP - 1.3 (G_BP - G_RP) and W_K = Ks - 0.686 (J - Ks). The Ks term is a luminosity, and field stars have no
distance yet. lmc-check tests distance-free substitutes on the LMC against OGLE-III; the field step uses the one that
does as well as the full boundary there: a constant Delta W < 0.8 (FIELD_DW_MAX). G_BP and G_RP: the DR4 all-source
means are not yet downloaded for the whole sky, so the LPV table's own Fourier-model means (model_bp_mean_mag,
model_rp_mean_mag) are used (also tested in lmc-check).

Steps:
  coverage   Which sky region each 2MASS fetch chunk (equal LPV counts, contiguous source_id = HEALPix ranges) covers,
             and whether it is fetched yet.
  rv         How many of the field O-rich candidates (data/gaia_dr4_galactic_field_orich_mira_candidates.csv, from the
             field step) have DR4 radial velocities: combined RV (gaiadr4_lpv_rvs.fits: radial_velocity_single and its
             is_valid flag, has_systemic_rv, the robust epoch statistics), the LPV table's RV Fourier model
             (model_rv_num_frequencies > 0, model_rv_mean), and has_epoch_rv; by |b| and Galactocentric R.
  count      How many DR4 LPVs have a G semi-amplitude > 0.3 (dominant fundamental; also the largest of all components),
             by region, chemical_type, period and amplitude. No 2MASS needed.
  lmc-check  On the LMC (r < 8 deg) sample, classify with {all-source means, Fourier-model means} x {boundary at the
             observed Ks; boundary at the Ks predicted from the period by the LMC O-rich fit,
             Ks_pred = 11.084 - 3.859 (log P - 2.4); that boundary capped; constant Delta W thresholds}, and compare each
             with the OGLE-III O/C types and with the reference (all-source means, observed Ks).
  field      The Galactic field: every DR4 LPV in the 2MASS chunks fetched so far (scripts/fetch_dr4_lpv_2mass.py),
             minus 12 deg around the LMC and 6 deg around the SMC. Counts, checks against DR4 chemical_type and per |b|,
             the DR3 Mira catalogue in the same footprint, and the positions. Distances are from the ZS23 O-rich W_KJK
             relation (Zhang & Sanders 2023: M_KJK = -7.53 - 4.05 (log P - 2.3) below log P 2.6, -8.75 - 6.99 (log P - 2.6)
             above; W_KJK = Ks - 0.473 (J - Ks)), single-epoch 2MASS, no further extinction correction.
Positions are the HEALPix-12 pixel centres from source_id (about 0.9 arcmin), as the LPV table has no RA/Dec.

Figure (field): figures/gaia_dr4_lpv/galactic_field_orich_mira_candidates_gaia_2mass_classification_sky_and_face_on.png
Run: python scripts/select_galactic_field_orich_miras_gaia_2mass.py rv
     python scripts/select_galactic_field_orich_miras_gaia_2mass.py coverage
     python scripts/select_galactic_field_orich_miras_gaia_2mass.py count
     python scripts/select_galactic_field_orich_miras_gaia_2mass.py lmc-check
     python scripts/select_galactic_field_orich_miras_gaia_2mass.py field
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from astropy.io import fits
from astropy.coordinates import SkyCoord
import astropy.units as u

from common import CMAP_SEQ, ACCENT, INK_2, R0_KPC, Z_SUN_KPC, DATA_DIR, set_style, savefig
from plot_dr4_lpv_lmc_period_magnitude import DR4_LPV_FILE, healpix12_position, gnomonic
from check_dr4_lpv_2mass_crossmatch_lmc import load_xmatch
from fetch_dr4_lpv_2mass import OUT_DIR, chunk_edges

DM_LMC = 18.477
LMC_CENTRE, SMC_CENTRE = (80.89, -69.76), (13.19, -72.83)
SGR_CORE_LB = (5.57, -14.17)
FIELD_DW_MAX = 0.8     # field O-rich cut; LMC test vs OGLE-III: purity 97.3%, completeness 97.5% (full boundary 98.0, 97.4)


def boundary(ks):
    """Lebzelter et al. 2018 Table A.1, LMC apparent Ks: O-rich if Delta W is below this."""
    return 0.7 + 0.15 * (ks - 10.8) ** 2


def ks_pred_lmc(logp):
    """Apparent LMC Ks of an O-rich Mira of this period (LMC O-rich fit, PROGRESS 2026-12-02)."""
    return 11.084 - 3.859 * (logp - 2.4)


def m_kjk_zs23(logp):
    return np.where(logp < 2.6, -7.53 - 4.05 * (logp - 2.3), -8.75 - 6.99 * (logp - 2.6))


def load_large_amplitude(min_amp=0.3):
    """Every DR4 LPV with a G Fourier model and dominant-fundamental G semi-amplitude >= min_amp, with its dominant
    period, model mean BP and RP, chemical_type and HEALPix-12 position (ra, dec, l, b)."""
    with fits.open(DR4_LPV_FILE, memmap=True) as h:
        d = h[1].data
        sid_all = np.asarray(d["source_id"]).astype(np.int64)
        nf = np.asarray(d["model_phot_num_frequencies"])
        fr = np.asarray(d["model_phot_frequency"])[:, 0::2].astype(np.float64)
        amp = np.asarray(d["model_g_amplitude"])[:, 0::2].astype(np.float64)
        am = np.where(np.isfinite(fr) & np.isfinite(amp), amp, -np.inf)
        idom = np.argmax(am, axis=1)
        a_dom = am[np.arange(len(am)), idom]
        n_model = int(np.sum(nf > 0))
        sel = np.flatnonzero((nf > 0) & (a_dom >= min_amp))
        df = pd.DataFrame({"source_id": sid_all[sel],
                           "period": 1.0 / fr[sel, idom[sel]],
                           "amp_g_dom": a_dom[sel],
                           "model_bp": np.asarray(d["model_bp_mean_mag"][sel]).astype(np.float64),
                           "model_rp": np.asarray(d["model_rp_mean_mag"][sel]).astype(np.float64),
                           "chemical_type": np.asarray(d["chemical_type"][sel]).astype(str)})
    del fr, amp, am
    print(f"DR4 LPVs: {sid_all.size:,}; with a G model: {n_model:,}; Delta G >= {min_amp}: {len(df):,}")
    df["logp"] = np.log10(df["period"])
    df["ra"], df["dec"] = healpix12_position(df["source_id"].to_numpy())
    g = SkyCoord(df["ra"].to_numpy() * u.deg, df["dec"].to_numpy() * u.deg).galactic
    df["l"] = np.where(g.l.deg > 180, g.l.deg - 360, g.l.deg)
    df["b"] = g.b.deg
    df["sep_lmc"] = gnomonic(df["ra"].to_numpy(), df["dec"].to_numpy(), *LMC_CENTRE)[2]
    df["sep_smc"] = gnomonic(df["ra"].to_numpy(), df["dec"].to_numpy(), *SMC_CENTRE)[2]
    return df


def attach_2mass(df):
    xm, _ = load_xmatch()
    xm["dr3_source_id"] = xm["dr3_source_id"].astype("Int64")
    for c in ["ph_qual", "tmass_designation"]:
        if xm[c].dtype == object:
            xm[c] = xm[c].map(lambda v: v.decode() if isinstance(v, bytes) else v)
    edges, _, _, _ = chunk_edges()
    k = np.searchsorted(edges, df["source_id"].to_numpy(), side="right") - 1
    done = {i for i in range(len(edges) - 1) if (OUT_DIR / f"chunk_{i:02d}.csv.done").exists()}
    df = df.merge(xm, on="source_id", how="left")
    df["fetched"] = np.isin(k, sorted(done))
    q = df["ph_qual"].fillna("XXX")
    df["jk_ok"] = q.str[0].isin(list("ABC")) & q.str[2].isin(list("ABC")) & np.isfinite(df["j_m"]) & np.isfinite(df["ks_m"])
    return df, edges, done


def delta_w(df, bp, rp):
    return (rp - 1.3 * (bp - rp)) - (df["ks_m"] - 0.686 * (df["j_m"] - df["ks_m"]))


def read_dr4_columns(fn, ids, cols):
    """Rows of these LPV source_ids from a DR4 FITS in the catalogue folder (gaiadr4_*.fits), native byte order."""
    with fits.open(DR4_LPV_FILE.parent / fn, memmap=True) as h:
        d = h[1].data
        sid = np.asarray(d["source_id"]).astype(np.int64)
        w = np.flatnonzero(np.isin(sid, np.asarray(ids, dtype=np.int64)))
        out = pd.DataFrame({"source_id": sid[w]})
        for c in cols:
            a = np.asarray(d[c][w])
            out[c] = (a.astype(np.float64) if a.dtype.kind == "f" else a.astype(str) if a.dtype.kind in "SU"
                      else a.astype(a.dtype.newbyteorder("=")))   # FITS is big-endian
    return out


def rv_counts():
    r = pd.read_csv(DATA_DIR / "gaia_dr4_galactic_field_orich_mira_candidates.csv")
    ids = r["source_id"].to_numpy(np.int64)
    take = lambda fn, cols: read_dr4_columns(fn, ids, cols)

    rv = take("gaiadr4_lpv_rvs.fits", ["radial_velocity_single", "radial_velocity_single_error", "radial_velocity_single_is_valid",
                                       "rv_invalid_reason", "rv_nb_transits", "rv_nb_stat_transits_robust", "rv_mean_robust",
                                       "rv_amplitude_robust", "has_systemic_rv"])
    lp = take("gaiadr4_vari_long_period_variable.fits", ["model_rv_num_frequencies", "model_rv_mean", "model_rv_mean_error"])
    fl = take("gaiadr4_lpv_photometry_flags.fits", ["has_rvs", "has_epoch_rv"])
    r = r.merge(rv, on="source_id", how="left").merge(lp, on="source_id", how="left").merge(fl, on="source_id", how="left")
    n = len(r)
    tf = lambda c: r[c].astype(str).str.strip().str.lower().isin(["true", "1", "t"])
    crit = {
        "row in gaiadr4_lpv_rvs": r["rv_nb_transits"].notna() | r["radial_velocity_single"].notna(),
        "radial_velocity_single finite": np.isfinite(r["radial_velocity_single"]),
        "radial_velocity_single_is_valid": tf("radial_velocity_single_is_valid"),
        "has_systemic_rv": tf("has_systemic_rv"),
        "rv_mean_robust finite (epoch RVs)": np.isfinite(r["rv_mean_robust"]),
        "LPV RV Fourier model (model_rv_num_frequencies > 0)": r["model_rv_num_frequencies"].fillna(0) > 0,
        "has_epoch_rv": tf("has_epoch_rv"),
    }
    print(f"field O-rich candidates: {n:,}")
    for k, v in crit.items():
        print(f"  {k}: {v.sum():,} ({100 * v.mean():.1f}%)")
    v = crit["radial_velocity_single_is_valid"]
    print(f"  valid combined RV: error median {r.loc[v, 'radial_velocity_single_error'].median():.2f} km/s "
          f"(16-84: {r.loc[v, 'radial_velocity_single_error'].quantile(.16):.2f}-{r.loc[v, 'radial_velocity_single_error'].quantile(.84):.2f}); "
          f"rv_nb_transits median {r.loc[v, 'rv_nb_transits'].median():.0f}")
    m = crit["LPV RV Fourier model (model_rv_num_frequencies > 0)"]
    print(f"  RV-model mean error median {r.loc[m, 'model_rv_mean_error'].median():.2f} km/s; of the RV-model stars, valid combined RV too: "
          f"{(m & v).sum():,}")
    inv = r.loc[crit["row in gaiadr4_lpv_rvs"] & ~v, "rv_invalid_reason"].astype(str).str.strip()
    print("  rv_invalid_reason among the not-valid:", dict(inv.value_counts().head(6)))
    ab = r["b"].abs()
    print("  by |b| and R (valid combined RV / RV model / has_epoch_rv):")
    for lab, msk in [("|b| < 3", ab < 3), ("|b| 3-10", (ab >= 3) & (ab < 10)), ("|b| >= 10", ab >= 10),
                     ("R < 5 kpc", r["R"] < 5), ("R 5-10", (r["R"] >= 5) & (r["R"] < 10)), ("R >= 10", r["R"] >= 10)]:
        print(f"    {lab}: N {msk.sum():,}; {(v & msk).sum():,} ({100 * (v & msk).sum() / msk.sum():.1f}%) / "
              f"{(m & msk).sum():,} ({100 * (m & msk).sum() / msk.sum():.1f}%) / {(crit['has_epoch_rv'] & msk).sum():,}")


def coverage(n_sample=400_000, seed=1):
    edges, _, n_all, _ = chunk_edges()
    with fits.open(DR4_LPV_FILE, memmap=True) as h:
        sid = np.asarray(h[1].data["source_id"]).astype(np.int64)
    w = np.random.default_rng(seed).choice(sid.size, n_sample, replace=False)
    k = np.searchsorted(edges, sid[w], side="right") - 1
    ra, dec = healpix12_position(sid[w])
    g = SkyCoord(ra * u.deg, dec * u.deg).galactic
    l, b = np.where(g.l.deg > 180, g.l.deg - 360, g.l.deg), g.b.deg
    done = {i for i in range(len(n_all)) if (OUT_DIR / f"chunk_{i:02d}.csv.done").exists()}
    print(f"2MASS chunks done: {len(done)} of {len(n_all)}; pending: {sorted(set(range(len(n_all))) - done)}")
    for i in range(len(n_all)):
        m = k == i
        print(f"  chunk {i:2d} {'done   ' if i in done else 'PENDING'} {n_all[i]:,} LPVs; l 5-95% {np.percentile(l[m], [5, 95]).round(0)}, "
              f"b 5-95% {np.percentile(b[m], [5, 95]).round(0)}; fraction at |l| < 60, |b| < 20: "
              f"{np.mean((np.abs(l[m]) < 60) & (np.abs(b[m]) < 20)):.2f}")


def count(thr=0.3):
    with fits.open(DR4_LPV_FILE, memmap=True) as h:
        d = h[1].data
        nf = np.asarray(d["model_phot_num_frequencies"])
        amp = np.asarray(d["model_g_amplitude"]).astype(np.float64)
    amax = np.max(np.where(np.isfinite(amp), amp, -np.inf), axis=1)
    print(f"largest of all six G model components > {thr}: {np.sum((nf > 0) & (amax > thr)):,}")
    df = load_large_amplitude(thr)   # dominant fundamental >= thr
    print(f"dominant fundamental > {thr} (strict): {np.sum(df['amp_g_dom'] > thr):,}")
    print(f"  LMC r < 8 deg {np.sum(df['sep_lmc'] < 8):,}; SMC r < 6 deg {np.sum(df['sep_smc'] < 6):,}; outside 12 deg of the LMC "
          f"and 6 deg of the SMC {np.sum((df['sep_lmc'] >= 12) & (df['sep_smc'] >= 6)):,}")
    print("  chemical_type:", dict(df["chemical_type"].replace("", "unclassified").value_counts()))
    print(f"  dominant log P percentiles 1/16/50/84/99: {np.percentile(df['logp'], [1, 16, 50, 84, 99]).round(2)}; "
          f"P < 100 d {np.sum(df['logp'] < 2):,}; P > 1000 d {np.sum(df['logp'] > 3):,}")
    a = df["amp_g_dom"]
    print(f"  Delta G percentiles 16/50/84: {np.percentile(a, [16, 50, 84]).round(2)}; > 0.5: {np.sum(a > 0.5):,}; > 1.0: {np.sum(a > 1.0):,}")


def lmc_check():
    from compare_dr3_mira_cut_on_dr4_lmc import dr4_photometry
    from diagnose_lmc_large_amplitude_pl_outliers import load_ogle
    df, _, _ = attach_2mass(load_large_amplitude())
    s = df[(df["sep_lmc"] < 8.0)].copy()
    ph = dr4_photometry(set(s["source_id"]))
    s = s.merge(ph, on="source_id", how="left")
    s = s[s["jk_ok"] & np.isfinite(s["phot_bp_mean_mag"]) & np.isfinite(s["phot_rp_mean_mag"])
          & np.isfinite(s["model_bp"]) & np.isfinite(s["model_rp"])].copy()
    print(f"LMC r < 8 deg, Delta G >= 0.3, J/Ks A-C, both kinds of BP/RP: {len(s):,}")
    d = s["model_bp"] - s["phot_bp_mean_mag"], s["model_rp"] - s["phot_rp_mean_mag"]
    print(f"  model - all-source mean: BP median {d[0].median():+.3f} (16-84: {d[0].quantile(.16):+.3f}, {d[0].quantile(.84):+.3f}); "
          f"RP median {d[1].median():+.3f} (16-84: {d[1].quantile(.16):+.3f}, {d[1].quantile(.84):+.3f})")
    o = load_ogle()
    c2 = SkyCoord(s["tmass_ra"].to_numpy() * u.deg, s["tmass_dec"].to_numpy() * u.deg)
    idx, d2d, _ = c2.match_to_catalog_sky(SkyCoord(o["ra"].to_numpy() * u.deg, o["dec"].to_numpy() * u.deg))
    s["ogle_sp"] = np.where(d2d.arcsec < 1.0, o["ogle_sp"].to_numpy()[idx], None)
    m = s["ogle_sp"].notna()
    ks_pred = ks_pred_lmc(s["logp"])
    allsrc, model = (s["phot_bp_mean_mag"], s["phot_rp_mean_mag"]), (s["model_bp"], s["model_rp"])
    variants = {"all-source BP/RP, observed Ks (reference)": (allsrc, boundary(s["ks_m"])),
                "Fourier-model BP/RP, observed Ks": (model, boundary(s["ks_m"])),
                "all-source BP/RP, period-predicted Ks": (allsrc, boundary(ks_pred)),
                "Fourier-model BP/RP, period-predicted Ks": (model, boundary(ks_pred))}
    for cap in [0.8, 0.9]:
        variants[f"Fourier-model BP/RP, period-predicted Ks, boundary capped at {cap}"] = (model, np.minimum(boundary(ks_pred), cap))
    for c in [0.6, 0.7, 0.8, 0.9, 1.0]:
        variants[f"Fourier-model BP/RP, constant Delta W < {c}" + (" (used for the field)" if c == FIELD_DW_MAX else "")] = \
            (model, pd.Series(c, index=s.index))
    ref = None
    print(f"  OGLE-III matched (1 arcsec): {m.sum():,} (O {np.sum(s['ogle_sp'] == 'O'):,}, C {np.sum(s['ogle_sp'] == 'C'):,})")
    for name, ((bp, rp), thr) in variants.items():
        dw = delta_w(s, bp, rp)
        ori = dw < thr
        if ref is None:
            ref = ori
        oo = np.sum(ori & (s["ogle_sp"] == "O")); oc = np.sum(ori & (s["ogle_sp"] == "C"))
        co = np.sum(~ori & (s["ogle_sp"] == "O"))
        print(f"  {name}: O-rich {ori.sum():,}; OGLE: O {oo}, C {oc} -> purity {100 * oo / (oo + oc):.1f}%, "
              f"completeness {100 * oo / (oo + co):.1f}%; same label as the reference for {100 * np.mean(ori == ref):.2f}% "
              f"({np.sum(ori != ref)} differ)")
        bad = ori & (s["ogle_sp"] == "C")
        if bad.sum() > 30:
            print(f"      OGLE-C labelled O-rich: log P percentiles 16/50/84 {np.percentile(s.loc[bad, 'logp'], [16, 50, 84]).round(2)}, "
                  f"Delta W median {dw[bad].median():.2f}, observed Ks median {s.loc[bad, 'ks_m'].median():.2f}")


def field(args):
    df, edges, done = attach_2mass(load_large_amplitude())
    nchunk = len(edges) - 1
    gal = (df["sep_lmc"] >= 12.0) & (df["sep_smc"] >= 6.0)
    print(f"2MASS chunks fetched: {len(done)} of {nchunk}; Delta G >= 0.3 LPVs outside the MCs: {gal.sum():,}, "
          f"in fetched chunks: {(gal & df['fetched']).sum():,} ({100 * (gal & df['fetched']).sum() / gal.sum():.1f}%)")
    f = df[gal & df["fetched"]].copy()
    has2 = f["tmass_designation"].notna()
    print(f"  with a 2MASS counterpart: {has2.sum():,} ({100 * has2.mean():.1f}%); J and Ks quality A-C: {f['jk_ok'].sum():,}")
    bad = has2 & ~f["jk_ok"]
    print(f"  2MASS matched but J or Ks not A-C: {bad.sum():,}; their ph_qual JHK most common: "
          f"{dict(f.loc[bad, 'ph_qual'].value_counts().head(5))}; Ks median {f.loc[bad, 'ks_m'].median():.2f}")
    okc = f["jk_ok"] & np.isfinite(f["model_bp"]) & np.isfinite(f["model_rp"])
    print(f"  and model BP and RP: {okc.sum():,}")
    s = f[okc].copy()
    s["dW"] = delta_w(s, s["model_bp"], s["model_rp"])
    s["orich"] = s["dW"] < FIELD_DW_MAX
    s["extreme_c"] = ~s["orich"] & (s["dW"] > 1.7)
    print(f"Gaia-2MASS O-rich: {s['orich'].sum():,}; C-rich: {(~s['orich']).sum():,} (extreme C {s['extreme_c'].sum():,})")
    print(pd.crosstab(s["orich"].map({True: "Gaia-2MASS O", False: "Gaia-2MASS C"}),
                      s["chemical_type"].replace("", "unclassified").map(lambda v: f"DR4 {v}")))
    ab = s["b"].abs()
    for lo, hi in [(0, 3), (3, 10), (10, 90)]:
        bb = s[(ab >= lo) & (ab < hi)]
        dc = bb["chemical_type"] == "C"
        print(f"  |b| {lo}-{hi}: N {len(bb):,}; Gaia-2MASS C-rich {100 * (~bb['orich']).mean():.1f}%; DR4 C {100 * dc.mean():.1f}%; "
              f"of DR4 C, Gaia-2MASS C {100 * (~bb.loc[dc, 'orich']).mean():.1f}%; of DR4 O, Gaia-2MASS O "
              f"{100 * bb.loc[bb['chemical_type'] == 'O', 'orich'].mean():.1f}%")
    s["jk"] = s["j_m"] - s["ks_m"]
    o4 = s[(s["chemical_type"] == "O") & (s["logp"] >= 2.3) & (s["logp"] < 2.5)]
    print(f"  DR4 chemical_type O at log P 2.3-2.5 (N {len(o4):,}): median Delta W / J-Ks / fraction Delta W >= {FIELD_DW_MAX} per |b|:")
    for lo, hi in [(0, 1), (1, 2), (2, 3), (3, 5), (5, 10), (10, 90)]:
        bb = o4[(o4["b"].abs() >= lo) & (o4["b"].abs() < hi)]
        print(f"    |b| {lo}-{hi}: N {len(bb):,}; Delta W {bb['dW'].median():+.2f}; J-Ks {bb['jk'].median():.2f}; "
              f"{100 * (bb['dW'] >= FIELD_DW_MAX).mean():.1f}%")
    for lo, hi in [(1.0, 1.4), (1.4, 1.8), (1.8, 2.2), (2.2, 2.6), (2.6, 3.0), (3.0, 4.0)]:
        bb = o4[(o4["jk"] >= lo) & (o4["jk"] < hi)]
        print(f"    J-Ks {lo}-{hi}: N {len(bb):,}; Delta W median {bb['dW'].median():+.2f}; Delta W >= {FIELD_DW_MAX}: "
              f"{100 * (bb['dW'] >= FIELD_DW_MAX).mean():.1f}%")
    from scipy.stats import spearmanr
    print(f"    Spearman(J-Ks, Delta W) = {spearmanr(o4['jk'], o4['dW'])[0]:+.2f}; least-squares slope d(Delta W)/d(J-Ks) "
          f"{np.polyfit(o4['jk'], o4['dW'], 1)[0]:+.2f}")
    lp = s.loc[s["orich"], "logp"]
    print(f"  O-rich log P percentiles 1/16/50/84/99: {np.percentile(lp, [1, 16, 50, 84, 99]).round(2)}; "
          f"log P > 2.6: {np.sum(lp > 2.6):,}")

    # distances from the ZS23 O-rich W_KJK relation and Galactocentric positions (astropy-default axes: Sun at x = -R0)
    r = s[s["orich"]].copy()
    r["dm"] = r["ks_m"] - 0.473 * (r["j_m"] - r["ks_m"]) - m_kjk_zs23(r["logp"])
    r["d_kpc"] = 10 ** (r["dm"] / 5 - 2)
    lr, br = np.radians(r["l"]), np.radians(r["b"])
    r["x"] = r["d_kpc"] * np.cos(br) * np.cos(lr) - R0_KPC
    r["y"] = r["d_kpc"] * np.cos(br) * np.sin(lr)
    r["z"] = r["d_kpc"] * np.sin(br) + Z_SUN_KPC
    r["R"] = np.hypot(r["x"], r["y"])
    print(f"  O-rich heliocentric distance percentiles 1/16/50/84/99 (kpc): {np.percentile(r['d_kpc'], [1, 16, 50, 84, 99]).round(2)}")
    print(f"  d > 30 kpc: {np.sum(r['d_kpc'] > 30):,}; R < 5 kpc: {np.sum(r['R'] < 5):,}; 5-10: {np.sum((r['R'] >= 5) & (r['R'] < 10)):,}; "
          f">= 10: {np.sum(r['R'] >= 10):,} (all with d < 30 kpc: {np.sum(r['d_kpc'] < 30):,})")
    sgr = SkyCoord(r["l"].to_numpy() * u.deg, r["b"].to_numpy() * u.deg, frame="galactic").separation(
        SkyCoord(SGR_CORE_LB[0] * u.deg, SGR_CORE_LB[1] * u.deg, frame="galactic")).deg
    print(f"  within 10 deg of the Sgr dSph core and 20 < d < 35 kpc: {np.sum((sgr < 10) & (r['d_kpc'] > 20) & (r['d_kpc'] < 35)):,}")

    # the DR3 Mira catalogue (data/gaia_dr3_lpv_mira.csv) in the same footprint
    d3 = pd.read_csv(DATA_DIR / "gaia_dr3_lpv_mira.csv", usecols=["source_id", "l", "b"])
    k3 = np.searchsorted(edges, d3["source_id"].to_numpy(), side="right") - 1
    in3 = np.isin(k3, sorted(done))
    d3in = d3[in3]
    ids_o = set(r["dr3_source_id"].dropna().astype(np.int64))
    ids_all = set(df.loc[gal & df["fetched"], "dr3_source_id"].dropna().astype(np.int64))
    print(f"DR3 Mira catalogue: {len(d3):,}; in the fetched chunks: {len(d3in):,}; of these, in the DR4 Delta G >= 0.3 "
          f"LPV sample (via DR3 best neighbour): {d3in['source_id'].isin(ids_all).sum():,}; in the DR4 O-rich selection: "
          f"{d3in['source_id'].isin(ids_o).sum():,}. DR4 O-rich with a DR3 id in the catalogue: "
          f"{r['dr3_source_id'].dropna().astype(np.int64).isin(set(d3in['source_id'])).sum():,} of {len(r):,}")
    out = DATA_DIR / "gaia_dr4_galactic_field_orich_mira_candidates.csv"
    r[["source_id", "dr3_source_id", "l", "b", "period", "logp", "amp_g_dom", "chemical_type", "j_m", "h_m", "ks_m",
       "ph_qual", "model_bp", "model_rp", "dm", "d_kpc", "x", "y", "z", "R"]].to_csv(out, index=False)
    print(f"wrote {out} ({len(r):,} rows; partial footprint)" if len(done) < nchunk else f"wrote {out} ({len(r):,} rows)")

    # ---------------- figure ----------------
    set_style()
    fig, axs = plt.subplots(2, 3, figsize=(21.0, 12.0))
    xb, yb = np.arange(1.6, 3.31, 0.01), np.arange(-1.0, 4.01, 0.025)
    xl = np.linspace(1.6, 3.3, 200)
    dc = s["chemical_type"] == "C"
    for ax, (tag, msk) in zip(axs[0, :2], [("(a) |b| ≥ 3°", s["b"].abs() >= 3), ("(b) |b| < 3°", s["b"].abs() < 3)]):
        h, _, _ = np.histogram2d(s.loc[msk, "logp"], s.loc[msk, "dW"], bins=[xb, yb])
        im = ax.pcolormesh(xb, yb, np.ma.masked_equal(h.T, 0), cmap=CMAP_SEQ, norm=LogNorm(vmin=1, vmax=h.max()), rasterized=True)
        ax.axhline(FIELD_DW_MAX, color=ACCENT, lw=1.6, label=f"O-rich cut ΔW < {FIELD_DW_MAX}")
        ax.plot(xl, boundary(ks_pred_lmc(xl)), color=ACCENT, lw=0.9, ls=":", label="Lebzelter+2018 boundary at the period-predicted Ks")
        ax.axhline(1.7, color="k", lw=0.8, ls="--", label="extreme C (ΔW > 1.7)")
        ax.scatter(s.loc[dc & msk, "logp"], s.loc[dc & msk, "dW"], s=3, lw=0, color="k", alpha=0.6,
                   label=f"DR4 chemical_type C ({(dc & msk).sum():,})")
        ax.set_xlim(xb[0], xb[-1]); ax.set_ylim(yb[0], yb[-1])
        ax.set_xlabel(r"$\log_{10}(P\,/\,\mathrm{d})$, dominant period")
        ax.set_ylabel(r"$W_{RP,BP-RP} - W_{K_s,J-K_s}$ (mag)")
        ax.set_title(f"{tag}: {msk.sum():,} stars, O-rich (below the line) {(s['orich'] & msk).sum():,} "
                     f"({100 * s.loc[msk, 'orich'].mean():.0f}%)", loc="left")
        ax.legend(loc="upper left", fontsize=8, markerscale=4)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label="stars per bin")

    ax = axs[0, 2]
    jb, wb = np.arange(0.8, 4.51, 0.025), np.arange(-1.0, 4.01, 0.025)
    h, _, _ = np.histogram2d(o4["jk"], o4["dW"], bins=[jb, wb])
    im = ax.pcolormesh(jb, wb, np.ma.masked_equal(h.T, 0), cmap=CMAP_SEQ, norm=LogNorm(vmin=1, vmax=h.max()), rasterized=True)
    ax.axhline(FIELD_DW_MAX, color=ACCENT, lw=1.6, label=f"O-rich cut ΔW < {FIELD_DW_MAX}")
    ax.set_xlim(jb[0], jb[-1]); ax.set_ylim(wb[0], wb[-1])
    ax.set_xlabel(r"2MASS $J - K_\mathrm{s}$ (mag)"); ax.set_ylabel(r"$W_{RP,BP-RP} - W_{K_s,J-K_s}$ (mag)")
    ax.set_title(f"(c) DR4 chemical_type O (RP spectra), log P 2.3–2.5: {len(o4):,}\n"
                 f"{100 * (o4['dW'] >= FIELD_DW_MAX).mean():.1f}% fail the O-rich cut", loc="left")
    ax.legend(loc="upper left", fontsize=8)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label="stars per bin")

    ax = axs[1, 0]
    lb, bb_ = np.arange(-180, 180.1, 2.0), np.arange(-90, 90.1, 2.0)
    hall, _, _ = np.histogram2d(df.loc[gal, "l"], df.loc[gal, "b"], bins=[lb, bb_])
    ho, _, _ = np.histogram2d(r["l"], r["b"], bins=[lb, bb_])
    im = ax.pcolormesh(lb, bb_, np.ma.masked_equal(ho.T, 0), cmap=CMAP_SEQ, norm=LogNorm(vmin=1, vmax=ho.max()), rasterized=True)
    # footprint of all Delta G >= 0.3 LPVs, only where there is no O-rich star (drawn on top: empty cells above are opaque)
    ax.pcolormesh(lb, bb_, np.ma.masked_where((hall.T == 0) | (ho.T > 0), np.ones_like(hall.T)), cmap="Greys", vmin=0,
                  vmax=3.5, rasterized=True)
    ax.set_xlim(180, -180); ax.set_ylim(-90, 90); ax.set_aspect("equal")
    ax.set_xlabel("Galactic longitude l (deg)"); ax.set_ylabel("Galactic latitude b (deg)")
    ax.set_title(f"(d) O-rich on the sky ({len(r):,}); grey: all ΔG ≥ 0.3 LPVs\n"
                 f"2MASS fetched for {len(done)} of {nchunk} source_id chunks", loc="left")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label="O-rich per 2° × 2°")

    near = r["d_kpc"] < 30
    for ax, (c1, c2, lab2, lim2) in zip(axs[1, 1:], [("x", "y", "y (kpc)", 20), ("x", "z", "z (kpc)", 10)]):
        e1, e2 = np.arange(-25, 15.01, 0.25), np.arange(-lim2, lim2 + 0.01, 0.25)
        hh, _, _ = np.histogram2d(r.loc[near, c1], r.loc[near, c2], bins=[e1, e2])
        im = ax.pcolormesh(e1, e2, np.ma.masked_equal(hh.T, 0), cmap=CMAP_SEQ, norm=LogNorm(vmin=1, vmax=hh.max()), rasterized=True)
        ax.plot(-R0_KPC, Z_SUN_KPC if c2 == "z" else 0, marker="*", ms=12, color=ACCENT, mec="k", mew=0.5, ls="none", label="Sun")
        ax.plot(0, 0, marker="+", ms=12, color="k", mew=1.5, ls="none", label="Galactic centre")
        ax.set_xlim(e1[0], e1[-1]); ax.set_ylim(e2[0], e2[-1]); ax.set_aspect("equal")
        ax.set_xlabel("x (kpc)"); ax.set_ylabel(lab2)
        ax.legend(loc="upper left", fontsize=8)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label="O-rich per 0.25 × 0.25 kpc")
    axs[1, 1].set_title(f"(e) O-rich face-on, ZS23 W_KJK distances, d < 30 kpc ({near.sum():,})", loc="left")
    axs[1, 2].set_title("(f) O-rich edge-on", loc="left")
    fig.text(0.01, -0.01, "Gaia DR4 LPVs with ΔG (dominant G semi-amplitude) ≥ 0.3, outside 12° of the LMC and 6° of the SMC, 2MASS J and Ks "
             f"quality A–C, Fourier-model BP and RP. O-rich: ΔW < {FIELD_DW_MAX} (as good as the Lebzelter+2018 LMC boundary on "
             "the LMC against OGLE-III). No ZS23 cut.", fontsize=8, color=INK_2)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/galactic_field_orich_mira_candidates_gaia_2mass_classification_sky_and_face_on")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("step", choices=["rv", "coverage", "count", "lmc-check", "field"])
    a = ap.parse_args()
    {"rv": lambda: rv_counts(), "coverage": lambda: coverage(), "count": lambda: count(), "lmc-check": lmc_check, "field": lambda: field(a)}[a.step]()


if __name__ == "__main__":
    main()
