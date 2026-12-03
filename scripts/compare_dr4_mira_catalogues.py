"""Sanity check of a new DR4 Mira catalogue against the previous one, star by star (user, 2026-12-03).

Old: data/gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv (Sanders 2023 MW relation in W = Ks - 0.473 (J-Ks)).
New: data/gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation.csv (LMC calibration in W = Ks - 0.686 (J-Ks)).
Matched on source_id. Reported: rows, columns, flags; columns that should NOT change (astrometry, v0, period); the
distance modulus and its error, overall and by log P; positions, velocities and R; the pipeline sample (in_galactic,
dm_err < 0.4, R < 8) and its sigma_DM; simple kinematic sanity numbers (v_phi by radius, the bar's near/far distance
asymmetry, v_R at the near and far side of the bar region).
Usage: python compare_dr4_mira_catalogues.py [--old CSV --new CSV]
"""
import argparse

import numpy as np
import pandas as pd

from common import ROOT

OLD = ROOT / "data" / "gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv"
NEW = ROOT / "data" / "gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation.csv"


def sample(d):
    g = d.in_galactic_6d_sample.astype(str) == "True"
    s = d[g & (d.dm_err < 0.4) & np.isfinite(d.dm) & np.isfinite(d.v0)]
    return g, s, s[s.R < 8]


def kin(d, tag):
    _, s, s8 = sample(d)
    out = []
    for lo in (2, 4, 6):
        m = (s8.R > lo) & (s8.R < lo + 2) & (s8.z.abs() < 1)
        out.append(f"{s8.vphi[m].median():.1f}")
    lw = np.where(s8.l > 180, s8.l - 360, s8.l)
    inner = (np.abs(lw) > 4) & (np.abs(lw) < 10) & (s8.b.abs() > 2) & (s8.b.abs() < 6) & (s8.R < 3)
    dp, dn = s8.d_kpc[inner & (lw > 0)].median(), s8.d_kpc[inner & (lw < 0)].median()
    # near (x < 0) and far (x > 0) halves of the bar region, along the bar's major axis quadrants
    bar = (s8.R > 1) & (s8.R < 4) & (s8.z.abs() < 1.5)
    near = bar & (s8.x < 0) & (s8.y > 0)
    far = bar & (s8.x > 0) & (s8.y < 0)
    print(f"{tag}: median v_phi at R 2-4/4-6/6-8 (|z|<1): {' / '.join(out)} km/s | inner-Galaxy median distance l>0 {dp:.2f} vs l<0 {dn:.2f} kpc "
          f"| bar-region quadrants (1<R<4): N near {near.sum()} / far {far.sum()}, median v_R near {s8.vR[near].median():+.1f} / far {s8.vR[far].median():+.1f} km/s")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--old", default=str(OLD)); ap.add_argument("--new", default=str(NEW))
    a = ap.parse_args()
    o = pd.read_csv(a.old, low_memory=False); n = pd.read_csv(a.new, low_memory=False)
    print(f"rows: old {len(o):,}, new {len(n):,} | columns only in old: {sorted(set(o.columns) - set(n.columns))} | only in new: {sorted(set(n.columns) - set(o.columns))}")
    m = o.merge(n, on="source_id", suffixes=("_o", "_n"))
    print(f"matched on source_id: {len(m):,} (old-only {len(o) - len(m)}, new-only {len(n) - len(m)})")
    same = ["ra", "dec", "l", "b", "pmra", "pmdec", "pml", "pmb", "v0", "e_v0", "period_used", "logp", "j_m", "ks_m"]
    diffs = {c: float(np.nanmax(np.abs(m[f"{c}_o"] - m[f"{c}_n"]))) for c in same if f"{c}_o" in m}
    print("max |new - old| of columns that should not change:", {k: f"{v:.1e}" for k, v in diffs.items()})
    for c in ("has_6d", "in_galactic_6d_sample"):
        t = pd.crosstab(m[f"{c}_o"].astype(str), m[f"{c}_n"].astype(str))
        print(f"{c} old (rows) vs new (columns):\n{t.to_string()}")
    both = m[np.isfinite(m.dm_o) & np.isfinite(m.dm_n)]
    dd = both.dm_n - both.dm_o
    ratio = 10 ** (dd / 5)
    print(f"\ndistance modulus, new - old (N {len(both):,}): median {dd.median():+.3f} mag, 16-84% {dd.quantile(.16):+.3f} to {dd.quantile(.84):+.3f}, "
          f"min {dd.min():+.3f}, max {dd.max():+.3f} -> distance ratio median {ratio.median():.3f}")
    edges = [1.5, 2.2, 2.3, 2.4, 2.5, 2.6, 2.7, 4.0]
    print("by log P:  bin       N     d(dm) median   d ratio   dm_err old -> new (median)")
    for lo, hi in zip(edges[:-1], edges[1:]):
        k = (both.logp_n >= lo) & (both.logp_n < hi)
        if k.sum():
            print(f"          {lo:.1f}-{hi:.1f} {k.sum():6d}   {dd[k].median():+.3f}         {ratio[k].median():.3f}     {both.dm_err_o[k].median():.3f} -> {both.dm_err_n[k].median():.3f}")
    for c in ("x", "y", "z", "vx", "vy", "vz", "R"):
        dv = both[f"{c}_n"] - both[f"{c}_o"]
        print(f"  {c:3s}: median |new - old| {dv.abs().median():.3f}, 95th percentile {dv.abs().quantile(.95):.3f}")
    print()
    for tag, d in (("old", o), ("new", n)):
        g, s, s8 = sample(d)
        print(f"{tag}: in_galactic {g.sum():,} -> dm_err < 0.4 {len(s):,} -> R < 8 {len(s8):,} (R < 6: {(s8.R < 6).sum():,}) | "
              f"sigma_DM = median dm_err {s.dm_err.median():.4f} mag ({100 * np.log(10) / 5 * s.dm_err.median():.1f}%) | "
              f"log P > 2.6 in R < 8: {(s8.logp > 2.6).sum():,}")
    so8 = sample(o)[2].source_id; sn8 = sample(n)[2].source_id
    print(f"pipeline sample membership: in both {len(set(so8) & set(sn8)):,}, only old {len(set(so8) - set(sn8)):,}, only new {len(set(sn8) - set(so8)):,}")
    print()
    kin(o, "old"); kin(n, "new")


if __name__ == "__main__":
    main()
