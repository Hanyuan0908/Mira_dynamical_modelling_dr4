"""Complete the Gaia DR4 RV catalogue: every gaia_source row with a published radial_velocity that the parallax-S/N > 5 download
(gaia_dr4_rv_sample_query.py -> $MIRA_DR4_RUNS/gaia_dr4_rv_plx5/, 70,368,884 rows) left out (user, 2026-12-08: "Complete the catalogue
with all 84M sources with RV published in Gaia DR4. You can finish the query in WSDB").

Selection (server side), the exact complement of the plx5 WHERE within radial_velocity IS NOT NULL (NULL-safe: rows whose parallax,
parallax_error or tentative_parallax_bias is NULL failed the plx5 condition and are included here):
    radial_velocity IS NOT NULL AND NOT coalesce(CASE WHEN parallax_error > 0
                                                 THEN (parallax - tentative_parallax_bias) / parallax_error > 5 ELSE false END, false)
Same columns, block-range chunks and parquet schema as the plx5 download (cast to the schema of plx5 chunk_0000), so both folders
read as one dataset.
Output: $MIRA_DR4_RUNS/gaia_dr4_rv_rest/chunk_NNNN.parquet + manifest.json      (the complement)
        $MIRA_DR4_RUNS/gaia_dr4_rv_all/{plx5,rest}_chunk_NNNN.parquet            (symlinks: the full RV catalogue) + manifest.json
Checks at the end: unique source_id, no overlap with plx5, every rest row fails and every plx5 row passes the plx5 condition.
Usage (from mira_dynamics_dr4/scripts):  python -u gaia_dr4_rv_complement_query.py [--test]     (--test: 2 small block ranges, not saved)
"""
import argparse
import io
import json
import time

import numpy as np
import pandas as pd
import psycopg2
import pyarrow as pa
import pyarrow.parquet as pq

from gaia_dr4_rv_sample_query import COLS, OUT as PLX5, WHERE as WHERE_PLX5, connect, q

REST, ALL = PLX5.parent / "gaia_dr4_rv_rest", PLX5.parent / "gaia_dr4_rv_all"
WHERE = ("radial_velocity is not null and not coalesce(case when parallax_error > 0 "
         "then (parallax - tentative_parallax_bias) / parallax_error > 5 else false end, false)")
SCHEMA = pq.read_schema(PLX5 / "chunk_0000.parquet").remove_metadata()


def fetch(con, cur, b0, b1, max_wait_h=8.0):
    """rows of block range [b0, b1) as a pyarrow table in SCHEMA; retries across VPN drops"""
    waited, delay = 0.0, 30
    while True:
        try:
            buf = io.StringIO()
            cur.copy_expert(f"copy (select {', '.join(COLS)} from gaia_dr4.gaia_source where ctid >= '({b0},0)'::tid and "
                            f"ctid < '({b1},0)'::tid and {WHERE}) to stdout with csv header", buf)
            con.commit()
            break
        except (psycopg2.OperationalError, psycopg2.InterfaceError) as e:
            print(f"blocks {b0}-{b1}: connection error ({str(e).splitlines()[0][:120]}); retry in {delay} s "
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
    df["unreliable_astrometry"] = df["unreliable_astrometry"].map({"t": True, "f": False, True: True, False: False})
    return con, cur, pa.Table.from_pandas(df, preserve_index=False).cast(SCHEMA)      # NaN -> null; ints/floats/bools as plx5


def passes_plx5(t):
    """the plx5 condition evaluated locally (True only where the server condition was TRUE)"""
    p, e, b = (t.column(c).to_numpy(zero_copy_only=False).astype(float) for c in ("parallax", "parallax_error", "tentative_parallax_bias"))
    with np.errstate(divide="ignore", invalid="ignore"):
        return (e > 0) & ((p - b) / e > 5)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--test", action="store_true")
    a = ap.parse_args()
    t0, delay = time.time(), 30
    while True:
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
    man5 = json.load(open(PLX5 / "manifest.json"))
    assert man5["where"] == WHERE_PLX5, "the plx5 manifest has a different selection"
    nblk = q(cur, "select pg_relation_size('gaia_dr4.gaia_source') / current_setting('block_size')::bigint")[0][0]
    print(f"gaia_source: {nblk:,} blocks (plx5 download: {man5['blocks']:,}){'' if nblk == man5['blocks'] else '  -- TABLE CHANGED'}", flush=True)
    bpc = 1_000_000
    edges = list(range(0, nblk, bpc)) + [nblk + 1]
    n = len(edges) - 1
    if a.test:
        for k in (0, n // 2):
            t1 = time.time()
            con, cur, t = fetch(con, cur, edges[k], edges[k] + 20_000)
            print(f"test blocks {edges[k]:,}+20k: {t.num_rows:,} rows in {time.time() - t1:.0f} s; pass plx5 condition: "
                  f"{int(passes_plx5(t).sum())}; null parallax: {t.column('parallax').null_count:,}; schema ok: {t.schema.equals(SCHEMA)}", flush=True)
            print(t.slice(0, 3).to_pandas().T.to_string()[:2500], flush=True)
        return
    REST.mkdir(exist_ok=True)
    t_all = time.time()
    for k in range(n):
        out = REST / f"chunk_{k:04d}.parquet"
        if out.exists():
            continue
        t1 = time.time()
        con, cur, t = fetch(con, cur, edges[k], edges[k + 1])
        pq.write_table(t, out.with_suffix(".tmp"))
        out.with_suffix(".tmp").rename(out)                        # a chunk exists only when complete
        print(f"chunk {k:04d}/{n}: {t.num_rows:,} rows, {out.stat().st_size / 1e6:.0f} MB, {time.time() - t1:.0f} s "
              f"(elapsed {(time.time() - t_all) / 60:.1f} min)", flush=True)
    con.close()

    # ---- checks and the combined view
    rest, plx5 = sorted(REST.glob("chunk_*.parquet")), sorted(PLX5.glob("chunk_*.parquet"))
    assert len(rest) == n and len(plx5) == man5["chunks"], (len(rest), n, len(plx5))
    cols = ["source_id", "parallax", "parallax_error", "tentative_parallax_bias"]
    sid_r, bad_r, nullplx = [], 0, 0
    for f in rest:
        t = pq.read_table(f, columns=cols)
        sid_r.append(t.column(0).to_numpy()); bad_r += int(passes_plx5(t).sum()); nullplx += t.column("parallax").null_count
    sid_r = np.concatenate(sid_r)
    bad_5 = 0
    sid_5 = []
    for f in plx5:
        t = pq.read_table(f, columns=cols)
        sid_5.append(t.column(0).to_numpy()); bad_5 += int((~passes_plx5(t)).sum())
    sid_5 = np.concatenate(sid_5)
    uniq_r = len(np.unique(sid_r)) == len(sid_r)
    overlap = len(np.intersect1d(sid_r, sid_5, assume_unique=True))
    size = sum(f.stat().st_size for f in rest)
    man = dict(rows=int(len(sid_r)), unique_source_id=bool(uniq_r), chunks=n, blocks=int(nblk), GB=size / 1e9, where=WHERE, columns=COLS,
               complement_of=str(PLX5), rows_null_parallax=int(nullplx), rows_passing_plx5_condition=bad_r)
    json.dump(man, open(REST / "manifest.json", "w"), indent=1)
    print(f"rest: {len(sid_r):,} rows ({nullplx:,} with null parallax), {size / 1e9:.2f} GB, unique: {uniq_r}; "
          f"rows passing the plx5 condition: {bad_r} (must be 0)", flush=True)
    print(f"plx5: {len(sid_5):,} rows; rows failing the plx5 condition: {bad_5} (must be 0); overlap rest/plx5: {overlap} (must be 0)", flush=True)
    ok = uniq_r and overlap == 0 and bad_r == 0 and bad_5 == 0
    ALL.mkdir(exist_ok=True)
    for f in plx5:
        (ALL / f"plx5_{f.name}").unlink(missing_ok=True); (ALL / f"plx5_{f.name}").symlink_to(f)
    for f in rest:
        (ALL / f"rest_{f.name}").unlink(missing_ok=True); (ALL / f"rest_{f.name}").symlink_to(f)
    mall = dict(rows=int(len(sid_r) + len(sid_5)), plx5_rows=int(len(sid_5)), rest_rows=int(len(sid_r)), checks_passed=bool(ok),
                where="radial_velocity is not null", columns=COLS,
                files="plx5_chunk_*.parquet -> gaia_dr4_rv_plx5/ (parallax S/N > 5 after tentative_parallax_bias); "
                      "rest_chunk_*.parquet -> gaia_dr4_rv_rest/ (all other RV sources, incl. null parallax)",
                read="pyarrow.dataset.dataset('<this folder>', format='parquet') or pd.read_parquet('<this folder>', columns=[...])")
    json.dump(mall, open(ALL / "manifest.json", "w"), indent=1)
    print(f"DONE: full RV catalogue {mall['rows']:,} rows = {len(sid_5):,} plx5 + {len(sid_r):,} rest; checks passed: {ok}", flush=True)


if __name__ == "__main__":
    main()
