"""Why does the final catalogue's sample flip the plain chi2 between design points 47 (Omega 27.4, bar_frac 0.59: the slow / weak mode) and
973 (Omega 32.1, bar_frac 1.04)? Found 2026-12-17 23:20 in the final-catalogue re-score.
- Yesterday's sample (37,447; library + DR4-readmitted): 973 best, 47 at +16.7.
- Final sample (38,303): 47 best, 973 at +20.3.

The two points are scored (plain library, scheme B, 0.3 kpc rings and geo20, the pipeline's score_traj) on a chain of samples going from
yesterday's to the final one, one change at a time:
  A  yesterday's 37,447 (its own sigma_DM 0.2658);
  B  A minus the 1,686 stars the final catalogue lost -> the 35,761 common stars with their OLD 6D;
  C  the 35,761 with their FINAL 6D (761 v3 velocities, 84 moved by the period / distance fix);
  C' C but only the 84 moved stars updated (the 761 velocity changes kept old);
  D  C plus the 2,542 new stars = the final 38,303.
B-D use the final sigma_DM 0.2661 (A uses its own, as its re-score did). Trajectories: stored library rows; final-sample rows from
dr4_h24_bar4_vc_final_catalogue_sample.traj_point.
Usage: python diagnose_final_sample_chi2_swing.py   -> results/diagnose_final_sample_chi2_swing.json
"""
import json
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import h5py

import dr4_h24_bar4_vc_search as S
import dr4_h24_bar4_vc_final_catalogue_sample as FC
from common import RESULTS_DIR

COLS = ("x", "y", "z", "vx", "vy", "vz", "l", "b", "d")
PTS = (47, 973)


def write_subset(path, src, rows, sigma, override=None):
    """hdf5 with the columns Data() needs; override = {col: array} replaces columns (already subset)."""
    with h5py.File(src, "r") as f, h5py.File(path, "w") as g:
        for c in COLS:
            g[c] = (override[c] if override and c in override else f[c][:][rows])
        g.attrs["sigma_DM"] = sigma
    np.save(str(path) + ".mask.npy", np.ones(len(rows), bool))


def score(path, traj_by_pt, design):
    S.MOCK, S.MASK = Path(path), Path(str(path) + ".mask.npy")
    Dd = S.Data()
    out = {}
    for i in PTS:
        p = design.loc[i].to_dict()
        r = S.score_traj(Dd, traj_by_pt[i], p, sym=False)
        out[i] = {k: float(r[k]) for k in ("chi2_B_r0.3_z2_dz2", "chi2_B_geo20_z2_dz2")}
    return out


def main():
    design = pd.read_csv(FC.OLD_OUT / "design.csv").set_index("idx")
    with h5py.File(FC.LIB_MOCK, "r") as f:
        lid, sig_A = f["source_id"][:], float(f.attrs["sigma_DM"])
    maskA = np.load(S.ROOT / "results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8_plus_dr4_readmitted__logp_le_2p6.npy")
    with h5py.File(FC.NEW_MOCK, "r") as f:
        fid, lr, ir, sig_F = f["source_id"][:], f["library_row"][:], f["integration_row"][:], float(f.attrs["sigma_DM"])
        FX = {c: f[c][:] for c in COLS}
    pos = {int(v): k for k, v in enumerate(lid)}
    lib_of_final = np.array([pos.get(int(v), -1) for v in fid])               # library row of each final star (any 6D), -1 = new
    common = lib_of_final >= 0
    rowsA = np.flatnonzero(maskA)                                              # yesterday's 37,447 library rows
    rowsB = lib_of_final[common]                                               # the 35,761 common, library rows (old 6D)
    print(f"A {len(rowsA):,}; common {common.sum():,} (all in A: {np.isin(rowsB, rowsA).all()}); new {np.sum(~common):,}; "
          f"changed {np.sum(common & (lr < 0)):,}", flush=True)
    lib = {i: FC.lib_traj(i) for i in PTS}
    fin = {i: FC.traj_point(i, lr, ir) for i in PTS}
    with h5py.File(FC.LIB_MOCK, "r") as f:
        oldX = {c: f[c][:] for c in COLS}
    moved = np.zeros(len(fid), bool)
    moved[common] = np.abs(FX["x"][common] - oldX["x"][lib_of_final[common]]) + np.abs(FX["y"][common] - oldX["y"][lib_of_final[common]]) > 1e-6
    res = {}
    with tempfile.TemporaryDirectory() as td:
        steps = []
        p = Path(td) / "A.h5"; write_subset(p, FC.LIB_MOCK, rowsA, sig_A)
        steps.append(("A yesterday 37,447", p, {i: lib[i][rowsA] for i in PTS}))
        p = Path(td) / "B.h5"; write_subset(p, FC.LIB_MOCK, rowsB, sig_F)
        steps.append(("B common 35,761, old 6D", p, {i: lib[i][rowsB] for i in PTS}))
        cf = np.flatnonzero(common)
        p = Path(td) / "C.h5"; write_subset(p, FC.NEW_MOCK, cf, sig_F)
        steps.append(("C common 35,761, final 6D", p, {i: fin[i][cf] for i in PTS}))
        # C': only the moved stars updated: old rows everywhere except the moved ones
        ov = {c: np.where(moved[cf], FX[c][cf], oldX[c][rowsB]) for c in COLS}
        p = Path(td) / "Cp.h5"; write_subset(p, FC.NEW_MOCK, cf, sig_F, override=ov)
        steps.append(("C' common, only the 84 moved updated", p, {i: np.where(moved[cf][:, None, None], fin[i][cf], lib[i][rowsB]) for i in PTS}))
        allf = np.arange(len(fid))
        p = Path(td) / "D.h5"; write_subset(p, FC.NEW_MOCK, allf, sig_F)
        steps.append(("D final 38,303", p, {i: fin[i] for i in PTS}))
        for lab, path, tr in steps:
            r = score(path, tr, design)
            d03 = r[47]["chi2_B_r0.3_z2_dz2"] - r[973]["chi2_B_r0.3_z2_dz2"]
            dg = r[47]["chi2_B_geo20_z2_dz2"] - r[973]["chi2_B_geo20_z2_dz2"]
            res[lab] = dict(r, delta_47_minus_973_r03=d03, delta_47_minus_973_geo20=dg, n=int(len(tr[47])))
            print(f"{lab:40s} n {len(tr[47]):6,d} | r0.3: chi2(47) {r[47]['chi2_B_r0.3_z2_dz2']:7.2f}, chi2(973) {r[973]['chi2_B_r0.3_z2_dz2']:7.2f}, "
                  f"47 - 973 = {d03:+7.2f} | geo20: 47 - 973 = {dg:+7.2f}", flush=True)
    json.dump(res, open(RESULTS_DIR / "diagnose_final_sample_chi2_swing.json", "w"), indent=1)


if __name__ == "__main__":
    main()
