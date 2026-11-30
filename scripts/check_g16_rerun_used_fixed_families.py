"""Did the G < 16 re-run integrate its orbits in the REBUILT trial families? (user, 2026-11-30)

The re-run's Auriga posteriors put bar_frac well below 1 (0.58-0.71 for six of seven), which the old runs did not.
Test, per galaxy: restart 400 of the run's own saved orbits (runs/<run>/traj_NNN.npy, bar-frame phase space every
50 Myr from t = 0) from their t = 0 snapshot and integrate 4 saved steps (200 Myr) in
  (a) the family files the driver checked and used (mock/<g>_potential, axi files rebuilt 2026-11-26), and
  (b) the defective cluster-built family kept beside it (mock/<g>_potential_defective_2026-11),
both through steady_state_likelihood.bar_aligned_potential, exactly as the search builds the potential. The median
position offset from the saved snapshots is integration accuracy (float32 storage included) for the family the run
used, and of order a kpc for the other. Design points: the two with bar_frac furthest from 1 (where (a) and (b)
differ most) and the one nearest bar_frac = 1, S = 1 as a control (there both families are the same potential).
(Adapted from which_files_did_the_auriga_runs_use.py, 2026-11-26.)

Usage: MIRA_DR4_RUNS=<drive>/runs python check_g16_rerun_used_fixed_families.py --galaxies au17 au9 nbody_t4
Output: results/g16_rerun_family_replay.csv
"""
import argparse

import numpy as np
import pandas as pd
import agama

import galaxies
import steady_state_likelihood as ssl
import test1_nbody_qmc as old
from common import RESULTS_DIR, RUNS_DIR, MOCK_DIR
from test2b_qmc_distance_error_run import scaled_design

N_STARS, N_STEP = 400, 4


def short(g):
    return "t7" if g == "nbody" else g.replace("nbody_", "")


def replay(pot, ic, Omega_abs, dt):
    orbs = agama.orbit(potential=pot, ic=ic, time=N_STEP * dt, trajsize=N_STEP + 1, Omega=-abs(Omega_abs),
                       accuracy=old.ACCURACY, **ssl.ORBIT_KW)
    return np.stack(orbs[:, 1])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--galaxies", nargs="+", default=["au17", "au9", "au10"])
    args = ap.parse_args()
    agama.setUnits(mass=1, length=1, velocity=1)
    rows = []
    for g in args.galaxies:
        run_dir = RUNS_DIR / f"test2_{short(g)}_sf_12p5pct_g16_axifix"
        design = scaled_design(g)[0].set_index("idx")
        far = (design.bar_frac - 1).abs().sort_values(ascending=False).index[:2].tolist()
        ctrl = int(((design.bar_frac - 1) ** 2 + (design.S - 1) ** 2).idxmin())
        fixed_dir = galaxies.galaxy(g)["pot_dir"]
        defect_dir = MOCK_DIR / f"{fixed_dir.name}_defective_2026-11"
        for i in far + [ctrl]:
            p = design.loc[i]
            saved = np.load(run_dir / f"traj_{i:03d}.npy", mmap_mode="r")
            dt = ssl.T_GYR / (saved.shape[1] - 1) / ssl.TIME_UNIT_GYR
            sel = np.linspace(0, saved.shape[0] - 1, N_STARS).astype(int)
            ic = np.asarray(saved[sel, 0], dtype=np.float64)
            ref = np.asarray(saved[sel, 1:N_STEP + 1, :3], dtype=np.float64)
            r = dict(galaxy=g, idx=i, Omega_abs=p.Omega_abs, phi_b=p.phi_b_deg, S=p.S, bar_frac=p.bar_frac,
                     saved_cadence_myr=1000 * ssl.T_GYR / (saved.shape[1] - 1))
            for lab, d in (("rebuilt_family", fixed_dir), ("defective_family", defect_dir)):
                galaxies.GALAXIES[g]["pot_dir"] = d
                ssl._CACHE.pop(g, None)
                tr = replay(ssl.bar_aligned_potential(p.bar_frac, p.S, g), ic, p.Omega_abs, dt)
                off = np.linalg.norm(tr[:, 1:, :3] - ref, axis=2)
                for k in range(N_STEP):
                    r[f"{lab}_median_offset_kpc_step{k + 1}"] = float(np.median(off[:, k]))
            galaxies.GALAXIES[g]["pot_dir"] = fixed_dir
            ssl._CACHE.pop(g, None)
            rows.append(r)
            print(f"{g:9s} idx {i:3d} (S {p.S:.2f}, bar_frac {p.bar_frac:.2f}): median |x - saved| after 1-4 steps of "
                  f"{r['saved_cadence_myr']:.0f} Myr [kpc]: rebuilt "
                  + " ".join(f"{r[f'rebuilt_family_median_offset_kpc_step{k + 1}']:.1e}" for k in range(N_STEP))
                  + " | defective " + " ".join(f"{r[f'defective_family_median_offset_kpc_step{k + 1}']:.1e}"
                                               for k in range(N_STEP)), flush=True)
    pd.DataFrame(rows).to_csv(RESULTS_DIR / "g16_rerun_family_replay.csv", index=False)


if __name__ == "__main__":
    main()
