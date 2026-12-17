"""The adopted library (run gaia_dr4_mira_lmcw0686_hunter24_bar4_vc_phib15to30, dr4_h24_bar4_vc_search.py) re-scored with the FINAL modelling
sample of the final Gaia DR4 Mira candidate catalogue (data/gaia_dr4_mira_candidate_catalogue_final.csv; README: in_galactic_6d_sample & R < 8 &
e_dm < 0.4 & logp <= 2.6 -> 38,303 stars). User, 2026-12-17: "Can you again recompute the posterior with our latest updated sample".

Only the stars whose 6D initial condition is new or changed are integrated. Of the 38,303 (2026-12-17 check, matched by DR4 source_id to
mock/gaia_dr4_mira_lmcw0686_observed_R8_plus_dr4_readmitted.hdf5, the library's 41,107 + 2,827 stars):
- 34,916 have a bit-identical 6D (|dx|, |dv| < 1e-9): their stored trajectories are REUSED;
- 845 changed: 761 have v3 instead of v2 velocities; 84 have new positions (the period / distance fix);
- 2,542 are not in the library.
So 3,387 are integrated, with the search's potential(p), rotate_z(phi_b), dense_pass(n_snap=1001, thin_to=21).

Steps (modes):
- --build: mock/gaia_dr4_mira_lmcw0686_final_catalogue_modelling_sample.hdf5 (the 38,303, catalogue order) and an all-True mask.
  - 6D recomputed from (l, b, d_kpc, pml, pmb, v_los) with observe.to_galactocentric (R0 8.122, the catalogue frame) and checked against
    the catalogue's x..vz. Reused stars get the library file's 6D exactly.
  - sigma_DM by the builder's definition: median e_dm of in_galactic_6d_sample & e_dm < 0.4, before the R cut.
  - The map row -> (library row or new-integration row) is stored in the file.
- --check: integrate 50 REUSED stars at idx 973 and compare with their assembled trajectories (tests the id mapping and the ICs).
- --integrate [--stride --offset]: the 3,387 stars at the 1,024 points -> <RUNS>/final_catalogue/traj_int_NNNN.npy, freq_int_NNNN.npz.
- --rescore [--sym] [--stride --offset], --merge, --jitter / --sym-jitter, --posterior [--sym]: as dr4_h24_bar4_vc_add_readmitted_stars.py.
  - Results in results/<RUN>_final_catalogue/; corner figures with the suffix _final_catalogue.
  - T1 reuses the stored jitter trajectories of the reused stars when the best point is still idx 973.
"""
import argparse
import hashlib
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

CAT = ROOT / "data" / "gaia_dr4_mira_candidate_catalogue_final.csv"
LIB_MOCK = MOCK_DIR / "gaia_dr4_mira_lmcw0686_observed_R8_plus_dr4_readmitted.hdf5"     # rows = old 41,107 (traj_NNNN) + 2,827 (readmitted/traj_new_NNNN)
READ_RUNS = S.RUNS / "readmitted"
OLD_OUT = S.OUT
NEW_MOCK = MOCK_DIR / "gaia_dr4_mira_lmcw0686_final_catalogue_modelling_sample.hdf5"
NEW_MASK = ROOT / "results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_final_catalogue_modelling_sample__all.npy"
NEW_OUT = RESULTS_DIR / f"{S.RUN}_final_catalogue"
NEW_RUNS = S.RUNS / "final_catalogue"
COLS6 = ("x", "y", "z", "vx", "vy", "vz")
N_OLD = 41107


def use_new():
    S.MOCK, S.MASK, S.OUT = NEW_MOCK, NEW_MASK, NEW_OUT


def build():
    cols = ["source_id", "dr3_source_id", "in_galactic_6d_sample", "R", "e_dm", "dm", "logp", "l", "b", "d_kpc", "pml", "pmb", "v_los", "e_v_los",
            "period_distance"] + list(COLS6)
    c = pd.read_csv(CAT, dtype={"source_id": "Int64", "dr3_source_id": "Int64"}, usecols=cols, low_memory=False)
    g = c.in_galactic_6d_sample.astype(str) == "True"
    pre = g & (c.e_dm < 0.4)
    sigma_dm = float(np.median(c.e_dm[pre]))
    s = c[pre & (c.R < 8) & (c.logp <= 2.6)].reset_index(drop=True)
    print(f"{rel(CAT)}: {len(c):,} rows; in_galactic_6d_sample {g.sum():,}; + e_dm < 0.4 {pre.sum():,} (sigma_DM = median e_dm = {sigma_dm:.4f}); "
          f"+ R < 8, logp <= 2.6: {len(s):,}")
    d_chk = 10 ** (s.dm.values / 5 - 2)
    x, y, z, vx, vy, vz = observe.to_galactocentric(s.l.values, s.b.values, s.d_kpc.values, s.pml.values, s.pmb.values, s.v_los.values)
    mine = np.column_stack([x, y, z, vx, vy, vz])
    print(f"  d_kpc vs 10^(dm/5-2): max rel. diff {np.max(np.abs(d_chk / s.d_kpc - 1)):.1e}; recomputed 6D vs catalogue x..vz: max |dx| "
          f"{np.max(np.abs(mine[:, :3] - s[list(COLS6[:3])].values)):.1e} kpc, max |dv| {np.max(np.abs(mine[:, 3:] - s[list(COLS6[3:])].values)):.1e} km/s")
    with h5py.File(LIB_MOCK, "r") as f:
        lid = f["source_id"][:]
        LX = np.column_stack([f[k][:] for k in COLS6])
    pos = {int(v): i for i, v in enumerate(lid)}
    li = np.array([pos.get(int(v), -1) if pd.notna(v) else -1 for v in s.source_id])
    same = np.zeros(len(s), bool)
    m = li >= 0
    same[m] = np.all(np.abs(mine[m] - LX[li[m]]) < 1e-9, axis=1)
    lib_row = np.where(same, li, -1)
    integ = ~same
    int_row = np.full(len(s), -1)
    int_row[integ] = np.arange(integ.sum())
    X6 = np.where(same[:, None], LX[np.clip(li, 0, None)], mine)                      # reused stars: the library's ICs exactly
    print(f"  in the library by DR4 id: {m.sum():,}; identical 6D (< 1e-9): {same.sum():,}; changed: {(m & ~same).sum():,}; new: {(~m).sum():,} "
          f"-> to integrate: {integ.sum():,}")
    with h5py.File(NEW_MOCK, "w") as f:
        for k, a_ in zip(COLS6, X6.T):
            f[k] = a_
        for k, col in (("l", "l"), ("b", "b"), ("d", "d_kpc"), ("pml", "pml"), ("pmb", "pmb"), ("vlos", "v_los"), ("DM_err", "e_dm"),
                       ("DM_obs", "dm"), ("vlos_err", "e_v_los"), ("period", "period_distance")):
            f[k] = s[col].values.astype(float)
        f["source_id"] = s.source_id.values.astype(np.int64)
        f["library_row"] = lib_row                                        # row in LIB_MOCK whose stored trajectory is reused, else -1
        f["integration_row"] = int_row                                    # row in traj_int_NNNN.npy, else -1
        f.attrs["sigma_DM"] = sigma_dm
        f.attrs["sigma_DM_definition"] = "median e_dm of in_galactic_6d_sample & e_dm < 0.4 (before the R cut)"
        f.attrs["R_max_obs"] = 8.0
        f.attrs["cuts"] = "in_galactic_6d_sample, e_dm < 0.4, R < 8 kpc, logp <= 2.6 (the README's modelling sample)"
        f.attrs["source"] = str(rel(CAT))
        f.attrs["source_md5"] = hashlib.md5(open(CAT, "rb").read()).hexdigest()
        f.attrs["n_reused"], f.attrs["n_integrated"] = int(same.sum()), int(integ.sum())
    np.save(NEW_MASK, np.ones(len(s), bool))
    NEW_OUT.mkdir(parents=True, exist_ok=True)
    shutil.copy(OLD_OUT / "design.csv", NEW_OUT / "design.csv")
    print(f"wrote {rel(NEW_MOCK)} ({len(s):,} stars; reused {same.sum():,}, integrated {integ.sum():,}); mask {rel(NEW_MASK)} (all True)")


def maps():
    with h5py.File(NEW_MOCK, "r") as f:
        st = np.column_stack([f[k][:] for k in COLS6]).astype(np.float64)
        return st, f["library_row"][:], f["integration_row"][:]


def lib_traj(i, tag=""):
    """Stored trajectories of the 43,934 library rows at design point i (old 41,107 + readmitted 2,827)."""
    return np.concatenate([np.load(S.RUNS / f"traj_{i:04d}.npy"), np.load(READ_RUNS / f"traj_new_{i:04d}.npy")])


def assemble(lib, integ, lib_row, int_row):
    out = np.empty((len(lib_row),) + lib.shape[1:], lib.dtype)
    r = lib_row >= 0
    out[r] = lib[lib_row[r]]
    out[~r] = integ[int_row[~r]]
    return out


def integrate_point(stars, p):
    agama.setUnits(mass=1, length=1, velocity=1)
    return S.dense_pass(S.potential(p), S.ssl.rotate_z(stars, np.radians(p["phi_b_deg"])), abs(p["Omega_abs"]), n_snap=1001, thin_to=21)


def check():
    design = pd.read_csv(OLD_OUT / "design.csv").set_index("idx")
    p = design.loc[973].to_dict()
    st, lr, ir = maps()
    reused = np.flatnonzero(lr >= 0)
    pick = reused[np.random.default_rng(4).choice(len(reused), 50, replace=False)]
    tr, _ = integrate_point(st[pick], p)
    lib = lib_traj(973)
    print(f"check: 50 reused stars integrated fresh at idx 973 vs their stored rows: max |diff| {np.max(np.abs(tr - lib[lr[pick]])):.3e}")
    t0 = time.time()
    integrate_point(st[ir >= 0], p)
    print(f"check: the {np.sum(ir >= 0):,} stars to integrate, one point: {time.time() - t0:.1f} s")


def integrate(stride, offset):
    NEW_RUNS.mkdir(parents=True, exist_ok=True)
    design = pd.read_csv(OLD_OUT / "design.csv")
    st, lr, ir = maps()
    order = np.argsort(np.where(ir >= 0, ir, 10 ** 9))[: np.sum(ir >= 0)]     # rows of the file in integration_row order
    stars = st[order]
    todo = [int(i) for i in design.idx if int(i) % stride == offset % stride]
    t0, done = time.time(), 0
    for i in todo:
        out = NEW_RUNS / f"traj_int_{i:04d}.npy"
        if out.exists() or not claim(str(out.with_suffix(".lock"))):
            continue
        p = design.set_index("idx").loc[i].to_dict()
        tr, tab = integrate_point(stars, p)
        np.savez(NEW_RUNS / f"freq_int_{i:04d}.npz", table=tab, cols=np.array(S.FREQ_COLS), params=np.array([p[k] for k in S.PARS]))
        np.save(out, tr)
        done += 1
        if done % 20 == 0 or done == 1:
            print(f"  integrate [{done}/{len(todo)}] idx {i} ({(time.time() - t0) / 60:.1f} min)", flush=True)
    print(f"integrate done: {done} points in {(time.time() - t0) / 60:.1f} min", flush=True)


def traj_point(i, lr, ir):
    return assemble(lib_traj(i), np.load(NEW_RUNS / f"traj_int_{i:04d}.npy"), lr, ir)


def rescore(sym, stride, offset):
    import resource
    use_new()
    design = pd.read_csv(NEW_OUT / "design.csv")
    Dd = S.Data()
    _, lr, ir = maps()
    todo = [int(i) for i in design.idx if int(i) % stride == offset % stride]
    t0, done = time.time(), 0
    for i in todo:
        out = NEW_RUNS / f"{'sym' if sym else 'point'}_{i:04d}.npz"
        if out.exists() or not (NEW_RUNS / f"traj_int_{i:04d}.npy").exists() or not claim(str(out.with_suffix(".lock"))):
            continue
        p = design.set_index("idx").loc[i].to_dict()
        np.savez(out, **S.score_traj(Dd, traj_point(i, lr, ir), p, sym=sym))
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
                  f"{b['chi2_B_r0.3_z2_dz2']:.2f}", flush=True)


def jitter(sym, stride, offset):
    use_new()
    Dd = S.Data()
    ev = pd.read_csv(NEW_OUT / "evals.csv")
    best = ev.loc[ev["chi2_B_r0.3_z2_dz2"].idxmin()]
    reuse = int(best.idx) == 973 and all((READ_RUNS / f"jitter_traj_{rr:02d}.npy").exists() for rr in range(41))
    rng = np.random.default_rng(2123)
    pts = []
    for rr in range(41):
        p = {k: float(best[k]) for k in S.PARS}
        if rr:
            for k in S.PARS:
                p[k] += S.JITTER[k] * rng.standard_normal()
        pts.append(p)
    sfx = "_sym" if sym else ""
    st, lr, ir = maps()
    order = np.argsort(np.where(ir >= 0, ir, 10 ** 9))[: np.sum(ir >= 0)]
    for rr in range(41):
        f = NEW_RUNS / f"jitter{sfx}_{rr:02d}.npz"
        if rr % stride != offset % stride or f.exists() or not claim(str(f.with_suffix(".lock"))):
            continue
        tpath = NEW_RUNS / f"jitter_traj_{rr:02d}.npy"
        if not tpath.exists():
            if reuse:          # the readmitted run's jitter trajectories hold all 43,934 library rows at the same 41 points
                tr = assemble(np.load(READ_RUNS / f"jitter_traj_{rr:02d}.npy"), integrate_point(st[order], pts[rr])[0], lr, ir)
            else:
                tr = integrate_point(st, pts[rr])[0]
            np.save(tpath, tr)
        res = S.score_traj(Dd, np.load(tpath), pts[rr], sym=sym)
        np.savez(f, idx=int(best.idx), reused_stored_jitter=reuse, **res)
        print(f"  jitter{sfx} run {rr} done (best idx {int(best.idx)}; stored jitter trajectories reused: {reuse})", flush=True)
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
        return orig(chains, names, title + " — FINAL catalogue sample (38,303)", name + "_final_catalogue", *a, **k)
    corner_multi.corner_side_by_side = renamed
    try:
        S.posterior(sym)
    finally:
        corner_multi.corner_side_by_side = orig


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ("build", "check", "integrate", "rescore", "merge", "jitter", "sym_jitter", "posterior", "sym"):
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
