"""6D phase space and kinematic maps of the Galactic Miras with the line-of-sight velocities re-measured by mira_lc from the
Gaia DR4 epoch RVS spectra (pipeline v0; mira_lc/data/dr4_rv/vlos/snapshots/dr4_mira_vlos_v0_<stamp>.csv).

Stars: the snapshot's rows with reliable == True (flag 0), outside the LMC aperture and not globular-cluster members.
All are O-rich by the DR3 Mira catalogue (C-rich Miras are not measured: no carbon template), so no Gaia-2MASS O/C split.
Line-of-sight velocity: V0 (barycentric, maser centre-of-mass frame, global zero point already applied). Known uncorrected
systematics (snapshot README): -2 to +1.8 km/s with period and about +1 km/s for G_RVS >= 11.
Distances: as for the DR4 O-rich candidates (select_galactic_field_orich_miras_gaia_2mass.py): ZS23 O-rich W_KJK relation
(M_KJK = -7.53 - 4.05 (log P - 2.3) below log P 2.6, -8.75 - 6.99 (log P - 2.6) above; W_KJK = Ks - 0.473 (J - Ks)), 2MASS J
and Ks quality A-C through the DR4-LPV x 2MASS cross-match (via DR3), period = DR4 dominant fundamental (largest G
amplitude); stars without a DR4 G model use the snapshot's period (period_used_src says which).
Proper motions and positions: DR4 astrometry (gaiadr4_lpv_astrometry.fits); DR3 (data/gaia_dr3_lpv_mira.csv) where DR4 has none.
Frame: observe.to_galactocentric (R0 8.122 kpc, z_sun 20.8 pc, v_sun (12.9, 245.6, 7.78) km/s); v_R = (x v_x + y v_y)/R,
v_phi = -(x v_y - y v_x)/R (positive along rotation).
Comparison: the same stars with Gaia's own DR4 radial_velocity_single (valid, minus the maser offset, from
data/gaia_dr4_galactic_field_orich_mira_rv_6d.csv) at the same distances, and the DR4 LA-LPV Tier 1 sample
(data/gaia_dr4_lalpv_final_distances_and_6d.csv). v_R m = 2 quadrupole at R 1-4 kpc, |z| < 1 kpc (test_dr4_mira_vR_quadrupole_vs_osarg.m2).

Writes data/gaia_dr4_mira_6d_mira_lc_vlos_v0_<stamp>.csv and
  figures/gaia_dr4_lpv/dr4_mira_mira_lc_vlos_face_on_kinematic_maps.png
  figures/gaia_dr4_lpv/dr4_mira_mira_lc_vlos_vR_butterfly_vs_gaia_rv_and_lalpv.png
Every map: the bar's major axis at 27 deg (near end at y > 0) as a bold dashed line, 5 kpc either side of the centre.
Maps: square pixels centred on the Galactic centre, --pix (kpc, default 0.5) for the face-on maps and --pix-butterfly
(default 0.4) for the mean v_R butterfly maps; velocity statistics in pixels with >= --nmin (default 5) stars.
--relation lmc686 (DEFAULT since 2026-12-03 evening, Decision (user): our LMC calibration in W = Ks - 0.686 (J - Ks); suffix
_lmc_wesenheit0686_relation) | mw (Sanders 2023 Milky Way W_KJK relation, the default earlier on 2026-12-03; suffix
_sanders2023_mw_relation) | lmc (Sanders 2023 LMC = ZS23; outputs without suffix).
--logp-max X keeps log P <= X (suffix _logp_le_X); --zmax Z sets the maps' |z| cut (suffix _zmaxZ; the m = 2 fits stay at |z| < 1).
Run: python scripts/dr4_mira_6d_and_kinematic_maps_mira_lc_vlos.py [--vlos <snapshot csv>] [--relation mw] [--logp-max 2.6] [--zmax 3] [--pix 0.5] [--pix-butterfly 0.4] [--nmin 5]
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, LinearSegmentedColormap
from astropy.io import fits
from astropy.coordinates import SkyCoord
import astropy.units as u

from common import CMAP_SEQ, ACCENT, INK_2, BLUE_RAMP, DATA_DIR, R0_KPC, Z_SUN_KPC, set_style, savefig
from observe import to_galactocentric
from select_galactic_field_orich_miras_gaia_2mass import read_dr4_columns, m_kjk_zs23, DR4_LPV_FILE
from check_dr4_lpv_2mass_crossmatch_lmc import load_xmatch
from test_dr4_mira_vR_quadrupole_vs_osarg import m2

VLOS_DEFAULT = Path.home() / "Library/CloudStorage/Dropbox/python_script/mira_lc/data/dr4_rv/release/dr4_mira_vlos_v2_final_20261203/dr4_mira_vlos_v2.csv"
VLOS_V1 = Path.home() / "Library/CloudStorage/Dropbox/python_script/mira_lc/data/dr4_rv/release/dr4_mira_vlos_v1_20261203/dr4_mira_vlos_v1.csv"
VLOS_V0_SNAPSHOT = Path.home() / "Library/CloudStorage/Dropbox/python_script/mira_lc/data/dr4_rv/vlos/snapshots/dr4_mira_vlos_v0_20261203_1324.csv"
CMAP_DIV = LinearSegmentedColormap.from_list("div", ["#1f5fbf", "#9ec5f4", "#f2f1ee", "#f4a582", "#b2182b"])
CMAP_SIG = CMAP_SEQ.copy()
CMAP_SIG.set_under(BLUE_RAMP[0])          # common CMAP_SEQ draws values below vmin WHITE, which looked like empty pixels
CMAP_SIG.set_over(BLUE_RAMP[-1])
CMAP_SIG.set_bad((0, 0, 0, 0))             # empty pixels transparent, so the grey background shows (common CMAP_SEQ: white)
CMAP_VPHI = CMAP_SEQ.copy()
CMAP_VPHI.set_bad((0, 0, 0, 0))
NO_DATA = "#c9c8c3"                        # grey background: pixels with < 10 stars; near-zero velocities stay visibly near-white
BAR_DEG = 27.0


def robust_sd(x):
    x = np.asarray(x, float)
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def dr4_dominant_period(ids):
    """Dominant fundamental (largest G semi-amplitude among model_phot_frequency[0::2]) of these DR4 LPVs."""
    with fits.open(DR4_LPV_FILE, memmap=True) as h:
        d = h[1].data
        sid = np.asarray(d["source_id"]).astype(np.int64)
        w = np.flatnonzero(np.isin(sid, np.asarray(ids, np.int64)))
        nf = np.asarray(d["model_phot_num_frequencies"][w])
        fr = np.asarray(d["model_phot_frequency"][w])[:, 0::2].astype(np.float64)
        amp = np.asarray(d["model_g_amplitude"][w])[:, 0::2].astype(np.float64)
    am = np.where(np.isfinite(fr) & np.isfinite(amp), amp, -np.inf)
    i = np.argmax(am, axis=1)
    rr = np.arange(len(w))
    has = (nf > 0) & np.isfinite(am[rr, i])
    return pd.DataFrame({"source_id_dr4": sid[w], "period_dr4": np.where(has, 1 / fr[rr, i], np.nan),
                         "amp_g_dom": np.where(has, am[rr, i], np.nan)})


# O-rich Mira W_{Ks,J-Ks} relations of Sanders (2023, MNRAS 523, 2369): a + b (log P - 2.3) below log P 2.6, a + 0.3 b + c (log P - 2.6) above
RELATIONS = {"lmc": dict(a=-7.53, b=-4.05, c=-6.99, e=0.473, label="Sanders (2023) LMC = ZS23 O-rich W_KJK", suffix=""),
             "mw": dict(a=-7.40, b=-4.52, c=-7.06, e=0.473, label="Sanders (2023) Milky Way O-rich W_KJK", suffix="_sanders2023_mw_relation"),
             # our LMC calibration in W = Ks - 0.686 (J - Ks) (DR4 periods, Delta G >= 0.43; test_mira_pl_relation_wesenheit_0686.py, 2026-12-03)
             "lmc686": dict(a=-7.783, b=-4.126, c=-6.874, e=0.686, label="LMC O-rich, W = Ks - 0.686 (J - Ks) (our DR4 calibration)",
                            suffix="_lmc_wesenheit0686_relation")}


def m_kjk(logp, relation="lmc"):
    """Absolute W_{Ks,J-Ks}. "lmc" keeps the code's original long-branch constant (-8.75, i.e. m_kjk_zs23) so existing outputs
    are unchanged; "mw" uses a + 0.3 b exactly."""
    if relation == "lmc":
        return m_kjk_zs23(logp)
    r = RELATIONS[relation]
    lp = np.asarray(logp, float)
    return np.where(lp <= 2.6, r["a"] + r["b"] * (lp - 2.3), r["a"] + 0.3 * r["b"] + r["c"] * (lp - 2.6))


def build(vlos_file, relation="lmc"):
    v = pd.read_csv(vlos_file)
    if "v0" in v.columns and "V0" not in v.columns:          # release v1 (2026-12-03) column names
        v = v.rename(columns={"v0": "V0", "e_v0": "e_V0", "chem_dr3": "C_or_O"})
        # v1 carries its own DR4 astrometry; the DR4 astrometry is read below by DR4 source_id (the same values), so drop it here
        v = v.drop(columns=[c for c in ["parallax", "parallax_error", "pmra", "pmra_error", "pmdec", "pmdec_error", "ruwe"] if c in v.columns])
    print(f"snapshot {vlos_file.name}: {len(v):,} rows; reliable {int((v['reliable'] == True).sum()):,}")
    lmc = v["lmc_aperture"].astype(str).str.lower().eq("true")
    gc = v["gc_cluster"].notna()
    use = (v["reliable"] == True) & ~lmc & ~gc
    print(f"  reliable outside the LMC aperture ({int((lmc & (v['reliable'] == True)).sum())}) and not GC members "
          f"({int((gc & (v['reliable'] == True)).sum())}): {use.sum():,}")
    s = v[use].rename(columns={"source_id": "dr3_source_id", "ra": "ra_dr3", "dec": "dec_dr3", "period": "period_vlos"}).copy()
    s["dr3_source_id"] = s["dr3_source_id"].astype(np.int64)
    # DR3 -> DR4 and 2MASS through the DR4-LPV x 2MASS cross-match (one row per DR4 source; keep the closest per DR3 id)
    xm, _ = load_xmatch()
    xm = xm.dropna(subset=["dr3_source_id"]).copy()
    xm["dr3_source_id"] = xm["dr3_source_id"].astype(np.int64)
    for c in ["ph_qual"]:
        if xm[c].dtype == object:
            xm[c] = xm[c].map(lambda q: q.decode() if isinstance(q, bytes) else q)
    xm = xm.sort_values("dr3_angular_distance_mas").drop_duplicates("dr3_source_id")
    xm["source_id"] = xm["source_id"].astype(np.int64).astype("Int64")      # nullable: 19-digit ids must never pass through float64
    s = s.merge(xm[["source_id", "dr3_source_id", "j_m", "ks_m", "ph_qual"]].rename(columns={"source_id": "source_id_dr4"}),
                on="dr3_source_id", how="left")
    assert str(s["source_id_dr4"].dtype) == "Int64"
    print(f"  with a DR4 LPV source_id and 2MASS row: {s['source_id_dr4'].notna().sum():,}")
    per = dr4_dominant_period(s["source_id_dr4"].dropna().astype(np.int64))
    per["source_id_dr4"] = per["source_id_dr4"].astype("Int64")
    s = s.merge(per, on="source_id_dr4", how="left")
    s["period"] = np.where(np.isfinite(s["period_dr4"]), s["period_dr4"], s["period_vlos"])
    s["period_used_src"] = np.where(np.isfinite(s["period_dr4"]), "dr4_dominant", "snapshot_" + s["period_src"].astype(str))
    s["logp"] = np.log10(s["period"])
    q = s["ph_qual"].fillna("XXX").astype(str)
    s["jk_ok"] = q.str[0].isin(list("ABC")) & q.str[2].isin(list("ABC")) & np.isfinite(s["j_m"]) & np.isfinite(s["ks_m"])
    e_w = RELATIONS[relation]["e"]
    s["dm"] = np.where(s["jk_ok"], s["ks_m"] - e_w * (s["j_m"] - s["ks_m"]) - m_kjk(s["logp"], relation), np.nan)
    print(f"  distance relation: {RELATIONS[relation]['label']}")
    s["d_kpc"] = 10 ** (s["dm"] / 5 - 2)
    print(f"  period from DR4 dominant: {(s['period_used_src'] == 'dr4_dominant').sum():,}; from the snapshot: "
          f"{dict(s.loc[s['period_used_src'] != 'dr4_dominant', 'period_used_src'].value_counts())}")
    print(f"  2MASS J, Ks quality A-C (distance): {s['jk_ok'].sum():,}; DR4 Delta G >= 0.3 among them: "
          f"{int((s['jk_ok'] & (s['amp_g_dom'] >= 0.3)).sum()):,}, < 0.3: {int((s['jk_ok'] & (s['amp_g_dom'] < 0.3)).sum()):,}, "
          f"no DR4 G model: {int((s['jk_ok'] & s['amp_g_dom'].isna()).sum()):,}")
    # astrometry: DR4 first, DR3 where DR4 has none
    a4 = read_dr4_columns("gaiadr4_lpv_astrometry.fits", s["source_id_dr4"].dropna().astype(np.int64), ["ra", "dec", "pmra", "pmdec", "ruwe"])
    a4 = a4.rename(columns={"source_id": "source_id_dr4"})
    a4["source_id_dr4"] = a4["source_id_dr4"].astype("Int64")
    s = s.merge(a4, on="source_id_dr4", how="left")
    a3 = pd.read_csv(DATA_DIR / "gaia_dr3_lpv_mira.csv", usecols=["source_id", "pmra", "pmdec"]).rename(
        columns={"source_id": "dr3_source_id", "pmra": "pmra_dr3", "pmdec": "pmdec_dr3"})
    s = s.merge(a3.drop_duplicates("dr3_source_id"), on="dr3_source_id", how="left")
    dr4pm = np.isfinite(s["pmra"]) & np.isfinite(s["pmdec"])
    s["pm_src"] = np.where(dr4pm, "dr4", np.where(np.isfinite(s["pmra_dr3"]), "dr3", "none"))
    s["ra"] = np.where(np.isfinite(s["ra"]), s["ra"], s["ra_dr3"])
    s["dec"] = np.where(np.isfinite(s["dec"]), s["dec"], s["dec_dr3"])
    s["pmra"] = np.where(dr4pm, s["pmra"], s["pmra_dr3"])
    s["pmdec"] = np.where(dr4pm, s["pmdec"], s["pmdec_dr3"])
    print(f"  proper motions: {dict(s['pm_src'].value_counts())}")
    six = s["jk_ok"] & (s["pm_src"] != "none") & np.isfinite(s["V0"])
    s = s[six].copy()
    c = SkyCoord(ra=s["ra"].to_numpy() * u.deg, dec=s["dec"].to_numpy() * u.deg, pm_ra_cosdec=s["pmra"].to_numpy() * u.mas / u.yr,
                 pm_dec=s["pmdec"].to_numpy() * u.mas / u.yr).galactic
    s["l"], s["b"] = c.l.deg, c.b.deg
    s["pml"], s["pmb"] = c.pm_l_cosb.to_value(u.mas / u.yr), c.pm_b.to_value(u.mas / u.yr)
    x, y, z, vx, vy, vz = to_galactocentric(s["l"].to_numpy(), s["b"].to_numpy(), s["d_kpc"].to_numpy(), s["pml"].to_numpy(),
                                            s["pmb"].to_numpy(), s["V0"].to_numpy())
    s["x"], s["y"], s["z"], s["vx"], s["vy"], s["vz"] = x, y, z, vx, vy, vz
    s["R"], s["phi"] = np.hypot(x, y), np.arctan2(y, x)
    s["vR"], s["vphi"] = (x * vx + y * vy) / s["R"], -(x * vy - y * vx) / s["R"]
    print(f"6D: {len(s):,} (d < 30 kpc: {int((s['d_kpc'] < 30).sum()):,})")
    # check against the DR4 O-rich candidate table's distances
    cand = pd.read_csv(DATA_DIR / "gaia_dr4_galactic_field_orich_mira_candidates.csv", usecols=["source_id", "d_kpc"]).rename(
        columns={"source_id": "source_id_dr4", "d_kpc": "d_cand"})
    cand["source_id_dr4"] = cand["source_id_dr4"].astype("Int64")
    k = s.merge(cand, on="source_id_dr4", how="inner")
    rr = k["d_kpc"] / k["d_cand"]
    print(f"  check vs the candidate table: {len(k):,} in common; d / d_candidate median {np.median(rr):.4f}, "
          f"fraction within 0.1%: {np.mean(np.abs(rr - 1) < 1e-3):.3f}")
    # Gaia's own DR4 RV for the same stars, same distances
    g6 = pd.read_csv(DATA_DIR / "gaia_dr4_galactic_field_orich_mira_rv_6d.csv", usecols=["source_id", "v_los"]).rename(
        columns={"source_id": "source_id_dr4", "v_los": "v_los_gaia"})
    g6["source_id_dr4"] = g6["source_id_dr4"].astype("Int64")
    s = s.merge(g6, on="source_id_dr4", how="left")
    hg = np.isfinite(s["v_los_gaia"])
    xg, yg, zg, vxg, vyg, vzg = to_galactocentric(s.loc[hg, "l"].to_numpy(), s.loc[hg, "b"].to_numpy(), s.loc[hg, "d_kpc"].to_numpy(),
                                                  s.loc[hg, "pml"].to_numpy(), s.loc[hg, "pmb"].to_numpy(), s.loc[hg, "v_los_gaia"].to_numpy())
    for c_, val in zip(["vx_gaia", "vy_gaia"], [vxg, vyg]):
        s[c_] = np.nan
        s.loc[hg, c_] = val
    s["vR_gaia"] = (s["x"] * s["vx_gaia"] + s["y"] * s["vy_gaia"]) / s["R"]
    dv = (s["V0"] - s["v_los_gaia"])[hg]
    print(f"  with a valid Gaia DR4 RV too: {hg.sum():,}; V0 - Gaia (offset-corrected): median {np.median(dv):+.2f}, robust sd "
          f"{robust_sd(dv):.2f} km/s, |diff| > 20 km/s {np.mean(np.abs(dv) > 20):.3f}")
    return s


def vphi_m0(df, dr=0.5, rmax=12.0, nmin=50):
    """<v_phi>_{m=0}(R): per ring of width dr, least-squares fit of v_phi = a0 + a2 cos 2phi + b2 sin 2phi + a4 cos 4phi + b4 sin 4phi
    (the m = 0, 2, 4 basis of the pipeline's v_phi Fourier terms) to the stars; returns the per-star a0 of its ring (NaN where
    the ring has < nmin stars) and the table of (ring centre, a0, |m=2|, N)."""
    R, phi, v = df["R"].to_numpy(), df["phi"].to_numpy(), df["vphi"].to_numpy()
    edges = np.arange(0, rmax + 1e-9, dr)
    a0 = np.full(len(df), np.nan)
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (R >= lo) & (R < hi) & np.isfinite(v)
        if m.sum() < nmin:
            continue
        X = np.column_stack([np.ones(m.sum()), np.cos(2 * phi[m]), np.sin(2 * phi[m]), np.cos(4 * phi[m]), np.sin(4 * phi[m])])
        c = np.linalg.lstsq(X, v[m], rcond=None)[0]
        a0[m] = c[0]
        rows.append((0.5 * (lo + hi), c[0], np.hypot(c[1], c[2]), int(m.sum())))
    return a0, np.array(rows)


def face_map(df, q, e, stat, nmin=10):
    ix, iy = np.digitize(df["x"], e) - 1, np.digitize(df["y"], e) - 1
    ok = (ix >= 0) & (ix < len(e) - 1) & (iy >= 0) & (iy < len(e) - 1) & np.isfinite(df[q].to_numpy())
    g = pd.DataFrame({"ix": ix[ok], "iy": iy[ok], "v": df[q].to_numpy()[ok]}).groupby(["ix", "iy"])["v"]
    n, val = g.size(), g.agg(stat)
    mp = np.full((len(e) - 1, len(e) - 1), np.nan)
    for (i, j), vv in val.items():
        if n[(i, j)] >= nmin:
            mp[i, j] = vv
    return mp


def decorate(ax, lim):
    ax.plot(-R0_KPC, 0, marker="*", ms=12, color=ACCENT, mec="k", mew=0.5, ls="none")
    ax.plot(0, 0, marker="+", ms=12, color="k", mew=1.5, ls="none")
    a = np.radians(BAR_DEG)
    ax.plot([-5 * np.cos(a), 5 * np.cos(a)], [5 * np.sin(a), -5 * np.sin(a)], color="k", ls=(0, (6, 3)), lw=2.4)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")
    ax.set_xlabel("x (kpc)")
    ax.set_ylabel("y (kpc)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vlos", type=Path, default=VLOS_DEFAULT)
    ap.add_argument("--pix", type=float, default=0.5, help="face-on map pixel size (kpc); 0.75 was tried and washes out the bar signal")
    ap.add_argument("--pix-butterfly", type=float, default=0.4, help="pixel size (kpc) of the mean v_R butterfly maps")
    ap.add_argument("--nmin", type=int, default=5, help="minimum stars per pixel in the velocity maps; was 10")
    ap.add_argument("--relation", choices=list(RELATIONS), default="lmc686",
                    help="PL relation for the distances: lmc686 (our LMC calibration in W = Ks - 0.686 (J - Ks); default since the "
                         "user's decision of 2026-12-03 evening), mw (Sanders 2023 Milky Way W_KJK, default earlier that day) or lmc "
                         "(Sanders 2023 LMC = ZS23, used before)")
    ap.add_argument("--logp-max", type=float, default=None, help="keep only Miras with log P <= this (e.g. 2.6); outputs get _logp_le_<x>")
    ap.add_argument("--zmax", type=float, default=1.0, help="|z| cut (kpc) of the maps (the m = 2 fits stay at |z| < 1); outputs get _zmax<x> if not 1")
    a = ap.parse_args()
    stamp = a.vlos.stem.replace("dr4_mira_vlos_", "")
    rel = RELATIONS[a.relation]
    s = build(a.vlos, a.relation)
    out = DATA_DIR / f"gaia_dr4_mira_6d_mira_lc_vlos_{stamp}{rel['suffix']}.csv"
    s.to_csv(out, index=False)
    print(f"wrote {out}")
    zmax = a.zmax
    suffix = rel["suffix"] + (f"_logp_le_{a.logp_max:g}" if a.logp_max is not None else "") + (f"_zmax{zmax:g}" if zmax != 1.0 else "")
    d30 = s["d_kpc"] < 30
    keep = np.ones(len(s), bool) if a.logp_max is None else (s["logp"] <= a.logp_max).to_numpy()
    for lab, m_ in [("all periods", np.ones(len(s), bool)), (f"log P <= {a.logp_max}", keep)] if a.logp_max is not None else [("all periods", keep)]:
        q = s[m_ & d30]
        print(f"  counts, {lab} (d < 30 kpc): all |z| {len(q):,}; |z| < 3 {int((q['z'].abs() < 3).sum()):,}; |z| < 2 {int((q['z'].abs() < 2).sum()):,}; "
              f"|z| < 1 {int((q['z'].abs() < 1).sum()):,}; R < 6 & |z| < 3 {int(((q['R'] < 6) & (q['z'].abs() < 3)).sum()):,}; "
              f"R < 6 & |z| < 1 {int(((q['R'] < 6) & (q['z'].abs() < 1)).sum()):,}; R 1-4 & |z| < 1 {int(((q['R'] > 1) & (q['R'] < 4) & (q['z'].abs() < 1)).sum()):,}")
    s = s[keep]
    near = s[s["d_kpc"] < 30]
    for q in ["d_kpc", "R", "z", "vR", "vphi", "vz"]:
        print(f"  {q}: percentiles 1/16/50/84/99 {np.percentile(near[q], [1, 16, 50, 84, 99]).round(2)}")
    sz = near[near["z"].abs() < zmax].copy()
    a0, m0rows = vphi_m0(sz)
    sz["dvphi"] = sz["vphi"] - a0
    print(f"  <v_phi>_{{m=0}}(R) per 0.5 kpc ring, |z| < {zmax:g} (m = 0, 2, 4 fit): " +
          "; ".join(f"R {r:.2f}: {c:.1f} (|m=2| {m2a:.1f}, N {n})" for r, c, m2a, n in m0rows[::2]))
    print(f"  |z| < {zmax:g} kpc: {len(sz):,}; R < 5: {int((sz['R'] < 5).sum()):,}; R < 6: {int((sz['R'] < 6).sum()):,}")
    print(f"  per R bin, |z| < {zmax:g} kpc: median v_phi (robust sd), median v_R (robust sd), median v_z (robust sd)")
    for lo, hi in [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8), (8, 9), (9, 10), (10, 12), (12, 15)]:
        b = sz[(sz["R"] >= lo) & (sz["R"] < hi)]
        if len(b) >= 20:
            print(f"    R {lo}-{hi}: N {len(b):5d}; v_phi {b['vphi'].median():6.1f} ({robust_sd(b['vphi']):5.1f}); v_R {b['vR'].median():6.1f} "
                  f"({robust_sd(b['vR']):5.1f}); v_z {b['vz'].median():5.1f} ({robust_sd(b['vz']):5.1f})")
    # quadrupole
    print("\nv_R m = 2 at R 1-4 kpc, |z| < 1 kpc (amplitude km/s at node deg; node = 45 deg behind the maximum):")
    res = {}
    lp = near["logp"]
    common = near[np.isfinite(near["vR_gaia"])]
    cg = common.assign(vx=common["vx_gaia"], vy=common["vy_gaia"])
    t1 = pd.read_csv(DATA_DIR / "gaia_dr4_lalpv_final_distances_and_6d.csv")
    t1 = t1[t1["has_6d"] & (t1["tier"] == 1)]
    for lab, df in [("Miras, mira_lc V0 (all)", near), ("Miras, log P < 2.45", near[lp < 2.45]), ("Miras, log P >= 2.45", near[lp >= 2.45]),
                    ("Miras, DR4 Delta G >= 0.3", near[near["amp_g_dom"] >= 0.3]),
                    ("same stars as Gaia-RV sample, mira_lc V0", common), ("same stars, Gaia DR4 RV", cg),
                    ("LA-LPV Tier 1 (DR4, final distances)", t1)]:
        qa, qn, qf = m2(df, 1, 4), m2(df[df["x"] < 0], 1, 4), m2(df[df["x"] > 0], 1, 4)
        res[lab] = (qa, qn, qf)
        print(f"  {lab}: N {qa['N']:,}; all {qa['amp']:.1f} +- {qa['amp_err']:.1f} @ {qa['node']:+.1f} +- {qa['node_err']:.1f}; near "
              f"{qn['amp']:.1f} +- {qn['amp_err']:.1f} @ {qn['node']:+.0f}; far {qf['amp']:.1f} +- {qf['amp_err']:.1f} @ {qf['node']:+.0f}")
    ring = {}
    for lab, df in [("Miras, mira_lc V0", near), ("same stars, Gaia DR4 RV", cg), ("LA-LPV Tier 1", t1)]:
        ring[lab] = [m2(df, r0, r0 + 1, nboot=100) for r0 in range(0, 6)]
        print(f"  rings {lab}: " + "; ".join(f"R {r0}-{r0 + 1}: {q['amp']:.1f} +- {q['amp_err']:.1f} @ {q['node']:+.0f}"
                                            for r0, q in zip(range(0, 6), ring[lab])))

    # ---------------- figure 1: face-on maps ----------------
    set_style()
    fig, axs = plt.subplots(2, 3, figsize=(20.5, 13.0))
    pix, nmin = a.pix, a.nmin
    k = int(np.ceil(12 / pix))
    e = (np.arange(-k, k + 2) - 0.5) * pix          # centre pixel on the Galactic centre
    h, _, _ = np.histogram2d(sz["x"], sz["y"], bins=[e, e])
    ax = axs[0, 0]
    im = ax.pcolormesh(e, e, np.ma.masked_equal(h.T, 0), cmap=CMAP_SEQ, norm=LogNorm(vmin=1, vmax=h.max()), rasterized=True)
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label=f"stars per {pix:g} × {pix:g} kpc")
    cx = 0.5 * (e[1:] + e[:-1])
    ax.contour(cx, cx, (h.T >= nmin).astype(float), levels=[0.5], colors=INK_2, linewidths=1.0, linestyles=":")
    decorate(ax, 12)
    ax.set_title(f"(a) Miras with a reliable mira_lc V0 and full 6D{', log P ≤ ' + format(a.logp_max, 'g') if a.logp_max is not None else ''}, "
                 f"|z| < {zmax:g} kpc: {len(sz):,}\n"
                 f"dotted outline: pixels with ≥ {nmin} stars, used in (b)–(f) ({int(np.sum(h >= nmin))} pixels, "
                 f"{100 * h[h >= nmin].sum() / h.sum():.1f}% of the stars)", loc="left")
    panels = [(axs[0, 1], "vR", "median", CMAP_DIV, (-60, 60), r"median $v_R$ (km/s)", "(b) median $v_R$"),
              (axs[0, 2], "dvphi", "median", CMAP_DIV, (-50, 50), r"median $v_\phi - \langle v_\phi\rangle_{m=0}(R)$ (km/s)",
               r"(c) $v_\phi - \langle v_\phi\rangle_{m=0}(R)$ (m > 0 part)"),
              (axs[1, 0], "vR", robust_sd, CMAP_SIG, (20, 160), r"robust $\sigma_R$ (km/s)", r"(d) $\sigma_R$ (1.4826 × MAD)"),
              (axs[1, 1], "vphi", robust_sd, CMAP_SIG, (20, 160), r"robust $\sigma_\phi$ (km/s)", r"(e) $\sigma_\phi$ (1.4826 × MAD)"),
              (axs[1, 2], "vz", "median", CMAP_DIV, (-30, 30), r"median $v_z$ (km/s)", r"(f) median $v_z$")]
    for ax, q, stat, cmap, (lo, hi), lab, title in panels:
        mp = face_map(sz, q, e, stat, nmin=nmin)
        ax.set_facecolor(NO_DATA)
        im = ax.pcolormesh(e, e, mp.T, cmap=cmap, vmin=lo, vmax=hi, rasterized=True)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label=lab, extend="both" if cmap is CMAP_SIG else "neither")
        decorate(ax, 12)
        ax.set_title(f"{title}, {pix:g} kpc pixels with ≥ {nmin} stars", loc="left")
    fig.text(0.01, 0.003, f"mira_lc DR4 epoch-RVS line-of-sight velocities ({a.vlos.name}; reliable, not LMC, not GC). Distances: {rel['label']} "
             "with the DR4 dominant period and 2MASS J, Ks. DR4 proper motions. Frame: R0 8.122 kpc, v_sun (12.9, 245.6, 7.78) km/s. "
             f"Dashed: bar major axis at {BAR_DEG:g}° (near end at y > 0). Sun: star; Galactic centre: plus. Grey: pixels with < {nmin} stars.\n"
             f"(c): per star, v_phi minus the m = 0 term of an m = 0, 2, 4 Fourier fit to v_phi(phi) in its 0.5 kpc ring (|z| < {zmax:g} kpc); positive v_phi = with rotation.",
             fontsize=8, color=INK_2)
    fig.tight_layout(rect=(0, 0.025, 1, 1))
    savefig(fig, f"gaia_dr4_lpv/dr4_mira_mira_lc_vlos_face_on_kinematic_maps{suffix}")

    # ---------------- figure 2: the v_R butterfly ----------------
    fig, axs = plt.subplots(2, 2, figsize=(15.5, 14.0))
    pixb = a.pix_butterfly
    k2 = int(np.ceil(8 / pixb))
    e2 = (np.arange(-k2, k2 + 2) - 0.5) * pixb     # symmetric, centre pixel on the Galactic centre
    for ax, (lab, df, title) in zip([axs[0, 0], axs[0, 1], axs[1, 0]],
                                    [("Miras, mira_lc V0 (all)", near[near["z"].abs() < zmax], "(a) Miras, mira_lc V0"),
                                     ("same stars, Gaia DR4 RV", cg[cg["z"].abs() < zmax].assign(vR=cg["vR_gaia"]),
                                      "(b) Miras with a valid Gaia DR4 RV, Gaia's RV (same distances)"),
                                     ("LA-LPV Tier 1 (DR4, final distances)", t1[t1["z"].abs() < zmax].assign(
                                         vR=(t1["x"] * t1["vx"] + t1["y"] * t1["vy"]) / np.hypot(t1["x"], t1["y"])),
                                      "(c) DR4 LA-LPV Tier 1 (OSARG), for reference")]):
        mp = face_map(df, "vR", e2, "mean", nmin=nmin)
        ax.set_facecolor(NO_DATA)
        im = ax.pcolormesh(e2, e2, mp.T, cmap=CMAP_DIV, vmin=-60, vmax=60, rasterized=True)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label=r"mean $v_R$ (km/s)")
        decorate(ax, 8)
        qa, qn, qf = res[lab]
        ax.set_title(f"{title}, |z| < 1, N {len(df):,}\nm = 2 at R 1–4: {qa['amp']:.1f} ± {qa['amp_err']:.1f} km/s at {qa['node']:+.0f}°; "
                     f"near {qn['amp']:.1f} at {qn['node']:+.0f}°, far {qf['amp']:.1f} at {qf['node']:+.0f}°", loc="left")
    ax = axs[1, 1]
    rc = np.arange(0.5, 6.0, 1.0)
    for (lab, col, mk) in [("Miras, mira_lc V0", ACCENT, "o"), ("same stars, Gaia DR4 RV", "#8a8984", "s"), ("LA-LPV Tier 1", BLUE_RAMP[5], "D")]:
        amp = np.array([q["amp"] for q in ring[lab]])
        err = np.array([q["amp_err"] for q in ring[lab]])
        node = np.array([q["node"] for q in ring[lab]])
        ax.errorbar(rc, amp, yerr=err, color=col, marker=mk, ms=7, lw=1.6, capsize=2, label=lab)
        for x_, y_, n_ in zip(rc, amp, node):
            ax.annotate(f"{n_:+.0f}°", (x_, y_), textcoords="offset points", xytext=(6, 4), fontsize=7, color=col)
    ax.set_xlabel("R ring (kpc)")
    ax.set_ylabel(r"$\langle v_R \rangle$ m = 2 amplitude (km/s), |z| < 1 kpc")
    ax.set_title("(d) m = 2 amplitude per 1 kpc ring (labels: node angle)", loc="left")
    ax.legend(fontsize=8)
    ax.set_ylim(0, None)
    fig.text(0.01, 0.003, f"Mean v_R in {pixb:g} kpc pixels with ≥ {nmin} stars (grey: fewer). Gaia RVs: radial_velocity_single (valid) minus the maser offset. "
             f"Dashed: bar major axis at {BAR_DEG:g}° (5 kpc either side of the centre).", fontsize=8, color=INK_2)
    fig.tight_layout(rect=(0, 0.012, 1, 1))
    savefig(fig, f"gaia_dr4_lpv/dr4_mira_mira_lc_vlos_vR_butterfly_vs_gaia_rv_and_lalpv{suffix}")


if __name__ == "__main__":
    main()
