"""Add the Mira candidates readmitted by a Gaia DR4 YSO cut to the ADOPTED library (run gaia_dr4_mira_lmcw0686_hunter24_bar4_vc_phib15to30,
dr4_h24_bar4_vc_search.py) WITHOUT re-integrating the 41,107 stars already in it. User, 2026-12-16: "rescoring would be okay, as long as we
don't reintegrate. Launch the integration now".

Steps (each is a mode):
- --build: mock/gaia_dr4_mira_lmcw0686_observed_R8_plus_dr4_readmitted.hdf5 and its log P <= 2.6 mask.
  - The old file's rows come first and unchanged (asserted).
  - Then the readmitted stars (data/gaia_dr4_mira_candidates_readmitted_by_dr4_classifier.csv) that pass the builder's cuts
    (make_dr4_mira_data.py): in_galactic_6d_sample, dm_err < 0.4, finite dm and v0, observed R < 8. 6D recomputed from (l, b, d, pm_l*,
    pm_b, v0) with observe.to_galactocentric, the catalogue frame (R0 8.122).
  - Duplicates of the old sample (by DR4 or DR3 id) are dropped.
  - sigma_DM follows the builder's definition (median dm_err of the merged sample before the R cut).
- --check: integrate 50 OLD stars at idx 973 by this path and compare with the stored traj_0973.npy; time the new stars at one point.
- --integrate [--stride N --offset k]: the new stars only, at every design point. Same potential(p), rotate_z(phi_b),
  dense_pass(n_snap=1001, thin_to=21) as the search. Saves traj_new_NNNN.npy, freq_new_NNNN.npz in <RUNS>/readmitted/.
- --control: re-score idx 973 with the OLD sample alone; must reproduce the stored point_0973 / sym_0973 chi2.
- --rescore [--sym] [--stride --offset]: concatenate old + new trajectories, score with the merged data (score_traj).
  Saves point_NNNN / sym_NNNN in <RUNS>/readmitted/.
- --merge: evals{,_sym}.csv in results/<RUN>_plus_dr4_readmitted/.
- --jitter / --sym-jitter: T1 at the new best point (41 runs, the search's offsets, rng 2123).
  - If the best is still idx 973, the stored old jitter trajectories are reused and only the new stars are integrated.
  - Otherwise the 41 runs are integrated in full.
- --posterior [--sym]: the search's posterior() on the merged data. Chains and summaries go to the new results directory; the corner
  figures get the suffix _plus_dr4_readmitted.
"""
import argparse
import hashlib
import json
import os
import resource
import shutil
import time

import numpy as np
import pandas as pd
import h5py
import agama

import dr4_h24_bar4_vc_search as S
import observe
from common import ROOT, MOCK_DIR, RESULTS_DIR, rel
from test2b_qmc_distance_error_run import claim

SRC_NEW = ROOT / "data" / "gaia_dr4_mira_candidates_readmitted_by_dr4_classifier.csv"
CAT = ROOT / "data" / "gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation.csv"
OLD_MOCK, OLD_MASK, OLD_OUT = S.MOCK, S.MASK, S.OUT
NEW_MOCK = MOCK_DIR / "gaia_dr4_mira_lmcw0686_observed_R8_plus_dr4_readmitted.hdf5"
NEW_MASK = ROOT / "results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8_plus_dr4_readmitted__logp_le_2p6.npy"
NEW_OUT = RESULTS_DIR / f"{S.RUN}_plus_dr4_readmitted"
NEW_RUNS = S.RUNS / "readmitted"
COLS = ("x", "y", "z", "vx", "vy", "vz", "l", "b", "d", "pml", "pmb", "vlos", "DM_err", "DM_obs", "vlos_err", "period")


def use_new():
    S.MOCK, S.MASK, S.OUT = NEW_MOCK, NEW_MASK, NEW_OUT


def build():
    d = pd.read_csv(SRC_NEW, low_memory=False, dtype={"dr3_source_id": "Int64", "dr4_source_id": "Int64"})
    gal = d.in_galactic_6d_sample.astype(str) == "True"
    cut = gal & (d.dm_err < 0.4) & np.isfinite(d.dm) & np.isfinite(d.v0)
    s = d[cut].reset_index(drop=True)
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    g = SkyCoord(ra=s.ra.values * u.deg, dec=s.dec.values * u.deg, pm_ra_cosdec=s.pmra.values * u.mas / u.yr,
                 pm_dec=s.pmdec.values * u.mas / u.yr, frame="icrs").galactic          # the table has ICRS proper motions only
    s["pml"], s["pmb"] = g.pm_l_cosb.value, g.pm_b.value
    print(f"  l, b from astropy vs the table: max |dl| {np.max(np.abs(((g.l.deg - s.l.values) + 180) % 360 - 180)):.1e} deg, max |db| "
          f"{np.max(np.abs(g.b.deg - s.b.values)):.1e} deg")
    dist = 10 ** (s.dm.values / 5 + 1) / 1000.0
    x, y, z, vx, vy, vz = observe.to_galactocentric(s.l.values, s.b.values, dist, s.pml.values, s.pmb.values, s.v0.values)
    mine = np.column_stack([x, y, z, vx, vy, vz])
    print(f"readmitted: {len(d):,}; in_galactic_6d_sample {gal.sum():,}; + dm_err < 0.4, finite dm and v0: {len(s):,}")
    print(f"  d from dm vs d_kpc: max rel. diff {np.max(np.abs(dist / s.d_kpc - 1)):.1e}; recomputed 6D vs the table's x..vz: max |dx| "
          f"{np.max(np.abs(mine[:, :3] - s[['x', 'y', 'z']].values)):.1e} kpc, max |dv| {np.max(np.abs(mine[:, 3:] - s[['vx', 'vy', 'vz']].values)):.1e} km/s")
    with h5py.File(OLD_MOCK, "r") as f:
        old = {c: f[c][:] for c in COLS}
        old_id = f["source_id"][:]
        attrs = dict(f.attrs)
    dup = np.isin(s.dr4_source_id.values.astype(np.int64), old_id) | np.isin(s.dr3_source_id.values.astype(np.int64), old_id)
    print(f"  already in the old sample (DR4 or DR3 id): {dup.sum()}")
    # sigma_DM by the builder's definition: median dm_err of the (merged) sample before the R cut
    c = pd.read_csv(CAT, low_memory=False, usecols=["in_galactic_6d_sample", "dm_err", "dm", "v0"])
    cc = (c.in_galactic_6d_sample.astype(str) == "True") & (c.dm_err < 0.4) & np.isfinite(c.dm) & np.isfinite(c.v0)
    assert abs(float(np.median(c.dm_err[cc])) - attrs["sigma_DM"]) < 1e-12, "old sigma_DM not reproduced"
    sig_new = float(np.median(np.concatenate([c.dm_err[cc].values, s.dm_err.values[~dup]])))
    R = np.hypot(x, y)
    k = (R < 8.0) & ~dup
    new = {"x": x, "y": y, "z": z, "vx": vx, "vy": vy, "vz": vz, "l": s.l.values, "b": s.b.values, "d": dist, "pml": s.pml.values,
           "pmb": s.pmb.values, "vlos": s.v0.values, "DM_err": s.dm_err.values, "DM_obs": s.dm.values, "vlos_err": s.e_v0.values,
           "period": s.period_used.values}
    n_old, n_new = len(old_id), int(k.sum())
    with h5py.File(NEW_MOCK, "w") as f:
        for col in COLS:
            f[col] = np.concatenate([old[col], np.asarray(new[col], float)[k]])
        f["source_id"] = np.concatenate([old_id, s.dr4_source_id.values.astype(np.int64)[k]])
        f["is_readmitted"] = np.concatenate([np.zeros(n_old, bool), np.ones(n_new, bool)])
        for a_, v in attrs.items():
            f.attrs[a_] = v
        f.attrs["sigma_DM"] = sig_new
        f.attrs["sigma_DM_old_sample"] = attrs["sigma_DM"]
        f.attrs["n_old"], f.attrs["n_readmitted"] = n_old, n_new
        f.attrs["readmitted_source"] = str(rel(SRC_NEW))
        f.attrs["readmitted_source_md5"] = hashlib.md5(open(SRC_NEW, "rb").read()).hexdigest()
        f.attrs["note"] = "rows 0..n_old-1 = the old file unchanged; then the DR4-classifier readmitted stars (same cuts and frame)"
    with h5py.File(NEW_MOCK, "r") as f:                                   # the old rows are untouched
        for col in COLS:
            assert np.array_equal(f[col][:n_old], old[col]), col
    old_mask = np.load(OLD_MASK)
    assert np.array_equal(old_mask, np.log10(old["period"]) <= 2.6), "old mask is not log10(period) <= 2.6"
    new_mask = np.concatenate([old_mask, np.log10(np.asarray(new["period"], float)[k]) <= 2.6])
    np.save(NEW_MASK, new_mask)
    NEW_OUT.mkdir(parents=True, exist_ok=True)
    shutil.copy(OLD_OUT / "design.csv", NEW_OUT / "design.csv")
    print(f"wrote {rel(NEW_MOCK)}: {n_old:,} old + {n_new:,} readmitted (R < 8) = {n_old + n_new:,}; log P <= 2.6: {old_mask.sum():,} + "
          f"{new_mask[n_old:].sum():,} = {new_mask.sum():,}; sigma_DM {attrs['sigma_DM']:.4f} -> {sig_new:.4f}")


def new_stars():
    with h5py.File(NEW_MOCK, "r") as f:
        st = np.column_stack([f[c][:] for c in ("x", "y", "z", "vx", "vy", "vz")]).astype(np.float64)
        n_old = int(f.attrs["n_old"])
    return st, n_old


def integrate_point(stars, p):
    agama.setUnits(mass=1, length=1, velocity=1)
    return S.dense_pass(S.potential(p), S.ssl.rotate_z(stars, np.radians(p["phi_b_deg"])), abs(p["Omega_abs"]), n_snap=1001, thin_to=21)


def check():
    design = pd.read_csv(OLD_OUT / "design.csv").set_index("idx")
    p = design.loc[973].to_dict()
    st, n_old = new_stars()
    t0 = time.time()
    tr, _ = integrate_point(st[:50], p)
    ref = np.load(S.RUNS / "traj_0973.npy", mmap_mode="r")[:50]
    print(f"check: 50 old stars at idx 973 by this path vs the stored traj_0973: shape {tr.shape} vs {ref.shape}, max |diff| "
          f"{np.max(np.abs(tr - ref)):.3e} ({time.time() - t0:.1f} s)")
    t0 = time.time()
    tr, tab = integrate_point(st[n_old:], p)
    print(f"check: {len(st) - n_old:,} new stars at one point: {time.time() - t0:.1f} s, traj {tr.shape}, freq table {tab.shape}")


def integrate(stride, offset):
    NEW_RUNS.mkdir(parents=True, exist_ok=True)
    design = pd.read_csv(OLD_OUT / "design.csv")
    st, n_old = new_stars()
    new = st[n_old:]
    todo = [int(i) for i in design.idx if int(i) % stride == offset % stride]
    t0, done = time.time(), 0
    for i in todo:
        out = NEW_RUNS / f"traj_new_{i:04d}.npy"
        if out.exists() or not claim(str(out.with_suffix(".lock"))):
            continue
        p = design.set_index("idx").loc[i].to_dict()
        tr, tab = integrate_point(new, p)
        np.savez(NEW_RUNS / f"freq_new_{i:04d}.npz", table=tab, cols=np.array(S.FREQ_COLS), params=np.array([p[k] for k in S.PARS]))
        np.save(out, tr)
        done += 1
        if done % 20 == 0 or done == 1:
            print(f"  integrate [{done}/{len(todo)}] idx {i} ({(time.time() - t0) / 60:.1f} min)", flush=True)
    print(f"integrate done: {done} points in {(time.time() - t0) / 60:.1f} min", flush=True)


def control():
    design = pd.read_csv(OLD_OUT / "design.csv").set_index("idx")
    p = design.loc[973].to_dict()
    Dd = S.Data()                                                          # the OLD file and mask
    tr = np.load(S.RUNS / "traj_0973.npy")
    for sym, pre in ((False, "point"), (True, "sym")):
        t0 = time.time()
        r = S.score_traj(Dd, tr, p, sym=sym)
        ref = np.load(S.RUNS / f"{pre}_0973.npz")
        keys = [k for k in r if k.startswith("chi2_")]
        print(f"control {'symmetrised' if sym else 'plain'} idx 973, old sample: " + ", ".join(f"{k} {r[k]:.4f} vs {float(ref[k]):.4f}" for k in keys)
              + f" ({time.time() - t0:.0f} s; peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**30:.2f} GB)", flush=True)


def traj_both(i):
    return np.concatenate([np.load(S.RUNS / f"traj_{i:04d}.npy"), np.load(NEW_RUNS / f"traj_new_{i:04d}.npy")])


def rescore(sym, stride, offset):
    use_new()
    design = pd.read_csv(NEW_OUT / "design.csv")
    Dd = S.Data()
    todo = [int(i) for i in design.idx if int(i) % stride == offset % stride]
    t0, done = time.time(), 0
    for i in todo:
        out = NEW_RUNS / f"{'sym' if sym else 'point'}_{i:04d}.npz"
        if out.exists() or not (NEW_RUNS / f"traj_new_{i:04d}.npy").exists() or not claim(str(out.with_suffix(".lock"))):
            continue
        p = design.set_index("idx").loc[i].to_dict()
        np.savez(out, **S.score_traj(Dd, traj_both(i), p, sym=sym))
        done += 1
        if done % 20 == 0 or done == 1:
            print(f"  rescore{' sym' if sym else ''} [{done}/{len(todo)}] idx {i} ({(time.time() - t0) / 60:.1f} min; peak RSS "
                  f"{resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**30:.2f} GB)", flush=True)
    print(f"rescore{' sym' if sym else ''} done: {done} points in {(time.time() - t0) / 60:.1f} min", flush=True)


def merge():
    design = pd.read_csv(NEW_OUT / "design.csv")
    for sfx, pre in (("", "point"), ("_sym", "sym")):
        rows = []
        for i in design.idx:
            f = NEW_RUNS / f"{pre}_{i:04d}.npz"
            if f.exists():
                s = np.load(f)
                rows.append(dict(idx=int(i), **{k: float(s[k]) for k in s.files if k.startswith(("chi2_", "ndata_"))}))
        if rows:
            ev = design.merge(pd.DataFrame(rows), on="idx", how="inner")
            ev.to_csv(NEW_OUT / f"evals{sfx}.csv", index=False)
            b = ev.loc[ev["chi2_B_r0.3_z2_dz2"].idxmin()]
            print(f"merged {len(ev)} points -> {rel(NEW_OUT / f'evals{sfx}.csv')}; best (B, 0.3 kpc rings) idx {int(b.idx)}, chi2 "
                  f"{b['chi2_B_r0.3_z2_dz2']:.2f}; N_data " + ", ".join(f"{c.replace('ndata_', '')} {ev[c].unique().tolist()}"
                                                                     for c in ev.columns if c.startswith("ndata_")), flush=True)


def jitter(sym, stride, offset):
    use_new()
    Dd = S.Data()
    ev = pd.read_csv(NEW_OUT / "evals.csv")
    best = ev.loc[ev["chi2_B_r0.3_z2_dz2"].idxmin()]
    old_best = pd.read_csv(OLD_OUT / "evals.csv")
    old_best = int(old_best.loc[old_best["chi2_B_r0.3_z2_dz2"].idxmin()].idx)
    reuse = int(best.idx) == old_best
    rng = np.random.default_rng(2123)                                      # the search's jitter offsets
    pts = []
    for rr in range(41):
        p = {k: float(best[k]) for k in S.PARS}
        if rr:
            for k in S.PARS:
                p[k] += S.JITTER[k] * rng.standard_normal()
        pts.append(p)
    sfx = "_sym" if sym else ""
    st, n_old = new_stars()
    for rr in range(41):
        f = NEW_RUNS / f"jitter{sfx}_{rr:02d}.npz"
        if rr % stride != offset % stride or f.exists() or not claim(str(f.with_suffix(".lock"))):
            continue
        tpath = NEW_RUNS / f"jitter_traj_{rr:02d}.npy"
        if not tpath.exists():
            if reuse:                                                      # same 41 points as the stored jitter runs: new stars only
                tr = np.concatenate([np.load(S.RUNS / f"jitter_traj_{rr:02d}.npy"), integrate_point(st[n_old:], pts[rr])[0]])
            else:
                tr = integrate_point(st, pts[rr])[0]
            np.save(tpath, tr)
        res = S.score_traj(Dd, np.load(tpath), pts[rr], sym=sym)
        np.savez(f, idx=int(best.idx), reused_old_jitter=reuse, **res)
        print(f"  jitter{sfx} run {rr} done (best idx {int(best.idx)}; old jitter trajectories reused: {reuse})", flush=True)
    if not all((NEW_RUNS / f"jitter{sfx}_{rr:02d}.npz").exists() for rr in range(41)):
        print("jitter: this worker is done; merge once all 41 runs exist")
        return
    rows = []
    for rr in range(41):
        s = np.load(NEW_RUNS / f"jitter{sfx}_{rr:02d}.npz")
        for g in S.GRIDS:
            for sc in S.SCHEMES:
                rows.append(dict(grid=g, scheme=sc, run=rr, chi2=float(s[f"chi2_{sc}{g}"])))
    df = pd.DataFrame(rows)
    df.to_csv(NEW_OUT / f"chi2_jitter{sfx}.csv", index=False)
    for (g, sc), t in df.groupby(["grid", "scheme"]):
        print(f"T1{sfx} {g} {sc}: best idx {int(best.idx)}, chi2 {t.chi2.iloc[0]:.1f}, T1 {np.std(t.chi2.values[1:] - t.chi2.iloc[0], ddof=1):.2f}",
              flush=True)


def posterior(sym):
    use_new()
    import corner_multi
    orig = corner_multi.corner_side_by_side

    def renamed(chains, names, title, name, *a, **k):
        return orig(chains, names, title + " — WITH the DR4-readmitted stars", name + "_plus_dr4_readmitted", *a, **k)
    corner_multi.corner_side_by_side = renamed
    try:
        S.posterior(sym)
    finally:
        corner_multi.corner_side_by_side = orig


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ("build", "check", "integrate", "control", "rescore", "merge", "jitter", "sym_jitter", "posterior", "sym"):
        ap.add_argument(f"--{k.replace('_', '-')}", action="store_true")
    ap.add_argument("--stride", type=int, default=1)
    ap.add_argument("--offset", type=int, default=0)
    a = ap.parse_args()
    NEW_RUNS.mkdir(parents=True, exist_ok=True)
    if a.build:
        build()
    if a.check:
        check()
    if a.integrate:
        integrate(a.stride, a.offset)
    if a.control:
        control()
    if a.rescore:
        rescore(a.sym, a.stride, a.offset)
    if a.merge:
        merge()
    if a.jitter or a.sym_jitter:
        jitter(a.sym_jitter, a.stride, a.offset)
    if a.posterior:
        posterior(a.sym)


if __name__ == "__main__":
    main()
