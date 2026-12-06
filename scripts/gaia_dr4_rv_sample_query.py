"""Gaia DR4 6D sample for the resonance check of the bar pattern speed (user, 2026-12-06: "download the new data in Gaia DR4 to
inspect whether the pattern speed we find is consistent with the resonance features in the solar-neighbourhood halo and disc";
"query data with high-quality distance, e.g. parallax/parallax_error > 5, with DR4 RV; DR4 parallax still has a zero-point issue,
so either correct the zero point or use DR3 Bailer-Jones distances for now"; "query in chunks").

Source: Cambridge WSDB, gaia_dr4.gaia_source (needs the Cambridge VPN; login from ~/.wsdb_credentials, never printed; query
pattern from mira_lc/scripts/wsdb_gaia_dr4_examples.py and dr4_wsdb_lpv_astrometry.py: COPY ... TO STDOUT).
Zero point: DR4 provides a per-source `tentative_parallax_bias`; the DR4 notes (mira_lc/docs/dr4_papers_digest.md) say to subtract
it (median -46 microarcsec) and that parallax errors are underestimated by a factor 1.03-1.3. The Bailer-Jones route needs the
DR3 bridge (gaiadr4.dr3_neighbourhood), which is not on WSDB. Selection (server side):
    radial_velocity IS NOT NULL  AND  (parallax - tentative_parallax_bias) / parallax_error > 5
Columns: see COLS. Nothing else is cut server side (RUWE, astrometry_origin, RV error are kept for later cuts).

Modes:
  --columns     list gaia_source columns and confirm COLS exist (fast)
  --estimate    counts in a random sample (random_index < --frac of its maximum; default 0.1%), scaled up: rows with an RV; with the parallax cut;
                by distance (1/parallax_corrected) bins, by RUWE; and the expected download size
  --download    the full selection in chunks of physical block ranges (TID range scan; default 1e6 blocks = 160 chunks), each
                saved as parquet (float32 where safe), resumable; verified (row count, unique source_id) but NOT merged in memory.
Output: $MIRA_DR4_RUNS/gaia_dr4_rv_plx5/chunk_NNNN.parquet (a parquet dataset; bulky, not in git) + manifest.json;
        results/gaia_dr4_rv_plx5_estimate.json
Usage: python gaia_dr4_rv_sample_query.py --columns | --estimate [--frac 0.001] | --download [--blocks-per-chunk 1000000]
"""
import argparse
import io
import json
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
import psycopg2

from common import RESULTS_DIR

OUT = Path(os.environ.get("MIRA_DR4_RUNS", Path.home() / "mira_dr4_runs")) / "gaia_dr4_rv_plx5"
COLS = ["source_id", "ra", "dec", "l", "b", "parallax", "parallax_error", "tentative_parallax_bias", "pmra", "pmdec", "pmra_error",
        "pmdec_error", "pmra_pmdec_corr", "radial_velocity", "radial_velocity_error", "phot_g_mean_mag", "bp_rp", "grvs_mag", "ruwe",
        "astrometry_origin", "mh", "nu_eff_used_in_astrometry", "pseudocolour", "astrometric_params", "ecl_lat", "unreliable_astrometry",
        "rv_nb_transits", "radial_velocity_origin"]          # the zero-point inputs kept so that a recipe other than tentative_parallax_bias can be applied later
WHERE = "radial_velocity is not null and parallax_error > 0 and (parallax - tentative_parallax_bias) / parallax_error > 5"
F32 = {"parallax_error", "tentative_parallax_bias", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "radial_velocity", "radial_velocity_error",
       "phot_g_mean_mag", "bp_rp", "grvs_mag", "ruwe", "mh", "l", "b", "nu_eff_used_in_astrometry", "pseudocolour", "ecl_lat"}


def connect():
    """IPv4 only (hostaddr): on 2026-12-06 an IPv6 attempt left through the home network, not the VPN, and was refused. TCP keepalives
    make a dead connection (VPN drop) raise within ~1 min instead of hanging; statement_timeout 10 min per query."""
    import socket
    u, pw = open(os.path.expanduser("~/.wsdb_credentials")).read().split("\n")[:2]
    ip4 = sorted({a[4][0] for a in socket.getaddrinfo("wsdb.ast.cam.ac.uk", 5432, socket.AF_INET)})[0]
    return psycopg2.connect(host="wsdb.ast.cam.ac.uk", hostaddr=ip4, dbname="wsdb", user=u, password=pw, connect_timeout=20,
                            keepalives=1, keepalives_idle=30, keepalives_interval=10, keepalives_count=3,
                            options="-c statement_timeout=600000")


def q(cur, sql, args=None):
    cur.execute(sql, args)
    return cur.fetchall()


def columns(cur):
    have = [r[0] for r in q(cur, "select column_name from information_schema.columns where table_schema = 'gaia_dr4' and table_name = 'gaia_source'")]
    missing = [c for c in COLS if c not in have]
    print(f"{len(have)} columns in gaia_dr4.gaia_source; requested {len(COLS)}; missing: {missing or 'none'}")
    print("columns containing 'mh', 'feh', 'met', 'rv', 'radial', 'nu_eff', 'pseudo', 'bias':",
          [c for c in have if any(k in c for k in ("mh", "feh", "met", "rv", "radial", "nu_eff", "pseudo", "bias"))])
    return missing


def estimate(cur, frac):
    t0 = time.time()
    rmax = q(cur, "select max(random_index) from gaia_dr4.gaia_source")[0][0]
    lim = int(frac * rmax)
    base = f"from gaia_dr4.gaia_source where random_index < {lim}"
    n_all, n_rv = q(cur, f"select count(*), count(radial_velocity) {base}")[0]
    sel = q(cur, f"""select count(*),
        count(*) filter (where ruwe < 1.4),
        count(*) filter (where 1 / (parallax - tentative_parallax_bias) < 0.5),
        count(*) filter (where 1 / (parallax - tentative_parallax_bias) between 0.5 and 1),
        count(*) filter (where 1 / (parallax - tentative_parallax_bias) between 1 and 2),
        count(*) filter (where 1 / (parallax - tentative_parallax_bias) between 2 and 4),
        count(*) filter (where 1 / (parallax - tentative_parallax_bias) > 4),
        count(*) filter (where (parallax - tentative_parallax_bias) / parallax_error > 10),
        count(*) filter (where astrometry_origin is not null and astrometry_origin <> 'gaia_source'),
        percentile_cont(0.5) within group (order by tentative_parallax_bias),
        percentile_cont(0.5) within group (order by radial_velocity_error)
        {base} and {WHERE}""")[0]
    f = 1.0 / frac
    keys = ["selected", "ruwe_lt_1.4", "d_lt_0.5", "d_0.5_1", "d_1_2", "d_2_4", "d_gt_4", "plx_snr_gt_10", "non_standard_astrometry",
            "median_tentative_parallax_bias", "median_rv_error"]
    est = dict(random_index_max=int(rmax), sample_fraction=frac, sample_rows=int(n_all), sample_with_rv=int(n_rv),
               est_total_rows=int(n_all * f), est_with_rv=int(n_rv * f),
               **{f"est_{k}": (int(v * f) if i < 9 else float(v)) for i, (k, v) in enumerate(zip(keys, sel))})
    bytes_per_row = 8 * 7 + 4 * len(F32) + 4 * 3 + 2 + 30                 # float64 / int64 + float32 + ints / bool + the two origin strings
    est["est_download_GB_in_memory"] = est["est_selected"] * bytes_per_row / 1e9
    est["est_parquet_GB"] = est["est_download_GB_in_memory"] * 0.6        # rough compression; the first chunk measures it
    est["seconds"] = time.time() - t0
    json.dump(est, open(RESULTS_DIR / "gaia_dr4_rv_plx5_estimate.json", "w"), indent=1)
    for k, v in est.items():
        print(f"  {k:36s} {v:,.3f}" if isinstance(v, float) else f"  {k:36s} {v:,}")


def download(cur, con, blocks_per_chunk, max_wait_h=8.0):
    """Full selection in chunks of PHYSICAL block ranges (TID Range Scan, PostgreSQL >= 14): each chunk is a contiguous sequential
    read of the 1.2 TB table, unlike random_index ranges (random page reads; the 0.1% estimate took 676 s). No in-memory merge
    (~12 GB): the chunks form a parquet dataset; the check reads only source_id."""
    import pyarrow.parquet as pq
    OUT.mkdir(parents=True, exist_ok=True)
    nblk = q(cur, "select pg_relation_size('gaia_dr4.gaia_source') / current_setting('block_size')::bigint")[0][0]
    edges = list(range(0, nblk, blocks_per_chunk)) + [nblk + 1]
    n = len(edges) - 1
    print(f"{nblk:,} blocks -> {n} chunks of {blocks_per_chunk:,} blocks", flush=True)
    t_all = time.time()
    for k in range(n):
        out = OUT / f"chunk_{k:04d}.parquet"
        if out.exists():
            continue
        t0 = time.time()
        waited, delay = 0.0, 30
        while True:                                              # retry the chunk across connection drops (VPN), with backoff
            try:
                buf = io.StringIO()
                cur.copy_expert(f"copy (select {', '.join(COLS)} from gaia_dr4.gaia_source where ctid >= '({edges[k]},0)'::tid and "
                                f"ctid < '({edges[k + 1]},0)'::tid and {WHERE}) to stdout with csv header", buf)
                con.commit()
                break
            except (psycopg2.OperationalError, psycopg2.InterfaceError) as e:
                print(f"chunk {k:04d}: connection error ({str(e).splitlines()[0][:120]}); retry in {delay} s "
                      f"(waited {waited / 60:.0f} min) {time.strftime('%H:%M:%S')}", flush=True)
                if waited > max_wait_h * 3600:
                    raise
                time.sleep(delay)
                waited += delay
                delay = min(delay * 2, 300)
                try:
                    con.close()
                except Exception:
                    pass
                try:
                    con = connect()
                    cur = con.cursor()
                except psycopg2.OperationalError:
                    continue
        buf.seek(0)
        df = pd.read_csv(buf, dtype={"astrometry_origin": str, "radial_velocity_origin": str})
        del buf
        for c in F32 & set(df.columns):
            df[c] = df[c].astype(np.float32)
        df["unreliable_astrometry"] = df["unreliable_astrometry"].map({"t": True, "f": False, True: True, False: False})
        df.to_parquet(out.with_suffix(".tmp"))
        out.with_suffix(".tmp").rename(out)                      # a chunk exists only when complete
        print(f"chunk {k:04d}/{n}: {len(df):,} rows, {out.stat().st_size / 1e6:.0f} MB, {time.time() - t0:.0f} s "
              f"(elapsed {(time.time() - t_all) / 60:.1f} min)", flush=True)
        del df
    parts = sorted(OUT.glob("chunk_*.parquet"))
    if len(parts) == n:
        sid = np.concatenate([pq.read_table(p_, columns=["source_id"]).column(0).to_numpy() for p_ in parts])
        uniq = len(np.unique(sid)) == len(sid)
        size = sum(p_.stat().st_size for p_ in parts)
        man = dict(rows=int(len(sid)), unique_source_id=bool(uniq), chunks=n, blocks=int(nblk), GB=size / 1e9, where=WHERE, columns=COLS,
                   zero_point="parallax_corrected = parallax - tentative_parallax_bias (DR4; Lindegren et al. 2026 recipe)")
        json.dump(man, open(OUT / "manifest.json", "w"), indent=1)
        json.dump(man, open(RESULTS_DIR / "gaia_dr4_rv_plx5_manifest.json", "w"), indent=1)
        print(f"DONE: {len(sid):,} rows in {n} chunks, {size / 1e9:.2f} GB, source_id unique: {uniq}", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--columns", action="store_true")
    ap.add_argument("--estimate", action="store_true")
    ap.add_argument("--download", action="store_true")
    ap.add_argument("--blocks-per-chunk", type=int, default=1_000_000)
    ap.add_argument("--frac", type=float, default=0.001, help="random-sample fraction for --estimate")
    a = ap.parse_args()
    t0, delay = time.time(), 30
    while True:                                                  # wait for the VPN (up to 8 h) instead of failing at start
        try:
            con = connect()
            break
        except psycopg2.OperationalError as e:
            if time.time() - t0 > 8 * 3600:
                raise
            print(f"cannot connect ({str(e).splitlines()[0][:100]}); retry in {delay} s {time.strftime('%H:%M:%S')}", flush=True)
            time.sleep(delay)
            delay = min(delay * 2, 300)
    cur = con.cursor()
    if a.columns:
        columns(cur)
    if a.estimate:
        estimate(cur, a.frac)
    if a.download:
        download(cur, con, a.blocks_per_chunk)
    con.close()


if __name__ == "__main__":
    main()
