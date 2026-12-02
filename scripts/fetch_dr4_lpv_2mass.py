"""2MASS J, H, Ks for every Gaia DR4 LPV, from the Gaia archive (cross-match through Gaia DR3).

Gaia DR4 publishes no external cross-matches, so the DR4 -> 2MASS link is the chain used in
python_script/mira_lc/scripts/dr4_adql/02_tmass.adql, without its amplitude pre-filter:
  gaiadr4.vari_long_period_variable
    -> gaiadr4.dr3_neighbourhood        (DR4 source -> DR3 source(s), angular_distance in mas; kept < 200 mas)
    -> gaiadr3.tmass_psc_xsc_best_neighbour (DR3 source -> 2MASS PSC/XSC best neighbour, Marrese+2019 algorithm)
    -> gaiadr3.tmass_psc_xsc_join       (clean id -> original 2MASS designation)
    -> gaiadr1.tmass_original_valid     (2MASS PSC photometry: J, H, Ks, sigcom errors, ph_qual, j_date; LEFT JOIN,
                                         so an XSC-only match keeps its row with null photometry)
One row per (DR4 source, DR3 neighbour) pair comes back; `merge` keeps the nearest DR3 neighbour per DR4 source.

The archive is queried as the logged-in user (~/.gaia_credentials: line 1 user, line 2 password; never printed), because
the anonymous queue is full on release day (HTTP 429). Each chunk is one async job over a source_id range; the ranges are
source_id quantiles of the local LPV catalogue (~200k LPVs each), LMC chunks first. A finished chunk leaves a .done
marker and is skipped on rerun; each archive job is deleted after its result is downloaded (keeps the user quota free).

  python scripts/fetch_dr4_lpv_2mass.py schema      # column check of the four archive tables
  python scripts/fetch_dr4_lpv_2mass.py fetch [--workers 3]   # all chunks (resumable; ~13 min per chunk on 2026-12-02)
  python scripts/fetch_dr4_lpv_2mass.py merge       # -> <catalogue dir>/gaiadr4_lpv_2mass_psc.fits

Output dir: <catalogue dir>/2mass_crossmatch_chunks/ (chunk_XX.csv, run.log).
"""
import argparse
import io
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import healpy as hp
from astropy.io import fits
from astropy.table import Table

BASE = "https://gea.esac.esa.int/tap-server"
CAT_DIR = Path.home() / "Desktop/PhD_projects/spectroscopic_catalogues/GaiaDR4"
LPV_FILE = CAT_DIR / "gaiadr4_vari_long_period_variable.fits"
OUT_DIR = CAT_DIR / "2mass_crossmatch_chunks"
MERGED = CAT_DIR / "gaiadr4_lpv_2mass_psc.fits"
CRED = Path.home() / ".gaia_credentials"
ROWS_PER_CHUNK = 200_000
WAIT = 10

QUERY = """
SELECT lpv.source_id, nb.dr3_source_id, nb.angular_distance AS dr3_angular_distance_mas,
  nb.magnitude_difference AS dr3_magnitude_difference, nb.probable_match AS dr3_probable_match,
  nb.proper_motion_propagation AS dr3_proper_motion_propagation,
  xm.original_ext_source_id AS tmass_designation, xm.angular_distance AS tmass_angular_distance, xm.xm_flag AS tmass_xm_flag,
  xm.number_of_neighbours AS tmass_number_of_neighbours, xm.number_of_mates AS tmass_number_of_mates,
  tm.ra AS tmass_ra, tm.dec AS tmass_dec, tm.j_m, tm.j_msigcom, tm.h_m, tm.h_msigcom, tm.ks_m, tm.ks_msigcom,
  tm.ph_qual, tm.j_date
FROM gaiadr4.vari_long_period_variable AS lpv
JOIN gaiadr4.dr3_neighbourhood AS nb ON nb.source_id = lpv.source_id
JOIN gaiadr3.tmass_psc_xsc_best_neighbour AS xm ON xm.source_id = nb.dr3_source_id
JOIN gaiadr3.tmass_psc_xsc_join AS xj ON xj.clean_tmass_psc_xsc_oid = xm.clean_tmass_psc_xsc_oid
LEFT OUTER JOIN gaiadr1.tmass_original_valid AS tm ON tm.designation = xj.original_psc_source_id
WHERE nb.angular_distance < 200 AND lpv.source_id >= {lo} AND lpv.source_id < {hi}
"""


_LOG_LOCK = threading.Lock()


def log(msg):
    line = f"{time.strftime('%H:%M:%S')} {msg}"
    with _LOG_LOCK:
        print(line, flush=True)
        OUT_DIR.mkdir(parents=True, exist_ok=True)
        with open(OUT_DIR / "run.log", "a") as f:
            f.write(line + "\n")


def session():
    s = requests.Session()
    user, pwd = CRED.read_text().splitlines()[:2]
    while True:
        try:
            r = s.post(f"{BASE}/login", data={"username": user.strip(), "password": pwd.strip()}, timeout=60)
            if r.status_code == 200:
                log("logged in")
                return s
            log(f"login failed (HTTP {r.status_code}), retry in {WAIT}s")
        except requests.RequestException as e:
            log(f"login error {type(e).__name__}, retry in {WAIT}s")
        time.sleep(WAIT)


def is_html(text):
    return "<html" in text[:2000].lower()


def sync(s, q):
    r = s.post(f"{BASE}/tap/sync", data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=300)
    if r.status_code != 200 or is_html(r.text):
        raise RuntimeError(f"sync query failed: HTTP {r.status_code}: {r.text[:400]}")
    return pd.read_csv(io.StringIO(r.text))


def chunk_edges():
    """source_id boundaries (~ROWS_PER_CHUNK LPVs each) from the local catalogue, and the LMC-first order."""
    with fits.open(LPV_FILE, memmap=True) as h:
        sid = np.sort(np.asarray(h[1].data["source_id"]))
    n = int(np.ceil(sid.size / ROWS_PER_CHUNK))
    edges = np.concatenate([[0], sid[(np.arange(1, n) * sid.size) // n], [2 ** 63 - 1]]).astype(np.int64)
    th, ph = hp.pix2ang(4096, sid // 2 ** 35, nest=True)
    a, d = np.radians(np.degrees(ph)), np.pi / 2 - th
    a0, d0 = np.radians(80.89), np.radians(-69.76)
    lmc = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0) > np.cos(np.radians(8.0))
    k = np.searchsorted(edges, sid, side="right") - 1
    n_lmc = np.bincount(k[lmc], minlength=n)
    order = sorted(range(n), key=lambda i: (-n_lmc[i], i))
    return edges, order, np.bincount(k, minlength=n), n_lmc


def run_chunk(s, k, lo, hi):
    f = OUT_DIR / f"chunk_{k:02d}.csv"
    if Path(f"{f}.done").exists():
        log(f"chunk {k}: already done")
        return s
    q = QUERY.format(lo=lo, hi=hi)
    while True:
        t0 = time.time()
        try:
            r = s.post(f"{BASE}/tap/async", data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                                                   "PHASE": "run", "QUERY": q}, allow_redirects=False, timeout=120)
            loc = r.headers.get("Location")
            if not loc:
                log(f"chunk {k}: submit failed (HTTP {r.status_code}: {r.text[:200]!r}), retry in {WAIT}s")
                time.sleep(WAIT)
                if r.status_code in (401, 403):
                    s = session()
                continue
            log(f"chunk {k}: job {loc}")
            while True:
                phase = s.get(f"{loc}/phase", timeout=60).text.strip()
                if phase in ("COMPLETED", "ERROR", "ABORTED"):
                    break
                time.sleep(WAIT)
            if phase != "COMPLETED":
                log(f"chunk {k}: job {phase}: {s.get(f'{loc}/error', timeout=60).text[:300]!r}; resubmit in {WAIT}s")
                time.sleep(WAIT)
                continue
            part = Path(f"{f}.part")
            with s.get(f"{loc}/results/result", stream=True, timeout=600) as rr:
                ok = rr.status_code == 200
                with open(part, "wb") as out:
                    for b in rr.iter_content(1 << 20):
                        out.write(b)
            head = part.read_bytes()[:2000].decode(errors="replace")
            if not ok or part.stat().st_size == 0 or is_html(head):
                log(f"chunk {k}: download failed (HTTP {rr.status_code}); resubmit in {WAIT}s")
                part.unlink(missing_ok=True)
                time.sleep(WAIT)
                continue
            part.rename(f)
            Path(f"{f}.done").touch()
            nl = sum(1 for _ in open(f)) - 1
            log(f"chunk {k}: done, {nl:,} rows, {f.stat().st_size / 1e6:.1f} MB, {time.time() - t0:.0f} s")
            try:
                s.post(loc, data={"ACTION": "DELETE"}, timeout=60)
            except requests.RequestException:
                log(f"chunk {k}: could not delete job {loc} (harmless)")
            return s
        except requests.RequestException as e:
            log(f"chunk {k}: {type(e).__name__}; retry in {WAIT}s")
            time.sleep(WAIT)


def merge():
    edges, order, n_all, n_lmc = chunk_edges()
    files = [OUT_DIR / f"chunk_{k:02d}.csv" for k in range(len(n_all))]
    missing = [f.name for f in files if not Path(f"{f}.done").exists()]
    if missing:
        raise SystemExit(f"not finished: {missing}")
    df = pd.concat([pd.read_csv(f, dtype={"ph_qual": str, "tmass_designation": str}) for f in files],
                   ignore_index=True)
    n_pairs = len(df)
    n_nb = df.groupby("source_id")["dr3_source_id"].transform("size")
    df["n_dr3_neighbours_with_2mass"] = n_nb
    df = df.sort_values(["source_id", "dr3_angular_distance_mas"]).drop_duplicates("source_id", keep="first")
    df["n_dr4_sharing_tmass"] = df.groupby("tmass_designation")["source_id"].transform("size")
    print(f"rows (DR4 x DR3 pairs): {n_pairs:,}; DR4 LPVs with a 2MASS best neighbour: {len(df):,} "
          f"of {int(n_all.sum()):,} ({100 * len(df) / n_all.sum():.1f}%)")
    print(f"  with PSC photometry (any band): {np.isfinite(df[['j_m', 'h_m', 'ks_m']]).any(axis=1).sum():,}")
    for b in ["j_m", "h_m", "ks_m"]:
        print(f"  {b} finite: {np.isfinite(df[b]).sum():,}")
    print(f"  more than one DR3 neighbour with a 2MASS match: {(df['n_dr3_neighbours_with_2mass'] > 1).sum():,}")
    print(f"  2MASS source shared by >1 DR4 LPV: {(df['n_dr4_sharing_tmass'] > 1).sum():,}")
    t = Table.from_pandas(df.reset_index(drop=True))
    t.meta["COMMENT"] = ["Gaia DR4 LPVs x 2MASS PSC via gaiadr4.dr3_neighbourhood (< 200 mas, nearest kept) and "
                         "gaiadr3.tmass_psc_xsc_best_neighbour; photometry gaiadr1.tmass_original_valid. "
                         "Made by mira_dynamics_dr4/scripts/fetch_dr4_lpv_2mass.py"]
    t.write(MERGED, overwrite=True)
    print(f"saved {MERGED}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("step", choices=["schema", "fetch", "merge"])
    ap.add_argument("--workers", type=int, default=1, help="chunks run at the same time (own login each)")
    a = ap.parse_args()
    if a.step == "merge":
        return merge()
    s = session()
    if a.step == "schema":
        tabs = "'gaiadr1.tmass_original_valid','gaiadr4.dr3_neighbourhood','gaiadr3.tmass_psc_xsc_best_neighbour','gaiadr3.tmass_psc_xsc_join'"
        df = sync(s, f"SELECT table_name, column_name, datatype, unit FROM tap_schema.columns WHERE table_name IN ({tabs})")
        with pd.option_context("display.max_rows", 200, "display.width", 200):
            print(df.to_string())
        t = sync(s, "SELECT table_name FROM tap_schema.tables WHERE table_name LIKE 'gaiadr4.%'")
        print("gaiadr4 tables:", sorted(t["table_name"]))
        return
    edges, order, n_all, n_lmc = chunk_edges()
    log(f"{len(order)} chunks, LPVs per chunk {n_all.min():,}-{n_all.max():,}; LMC (r < 8 deg) chunks: "
        f"{[(k, int(n_lmc[k])) for k in order if n_lmc[k] > 0]}")
    if a.workers <= 1:
        for k in order:
            s = run_chunk(s, k, int(edges[k]), int(edges[k + 1]))
    else:
        todo = [k for k in order if not (OUT_DIR / f"chunk_{k:02d}.csv.done").exists()]
        log(f"{len(todo)} chunks to fetch with {a.workers} workers: {todo}")
        with ThreadPoolExecutor(a.workers) as ex:
            list(ex.map(lambda k: run_chunk(session(), k, int(edges[k]), int(edges[k + 1])), todo))
    log("all chunks done")


if __name__ == "__main__":
    main()
