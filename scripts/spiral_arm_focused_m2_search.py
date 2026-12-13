"""Focused search with a SINGLE m = 2 spiral mode (no m = 3) and the adopted bar (user, 2026-12-10: "Yes, go ahead with these two tests").
Follows spiral_arm_parameter_search_with_adopted_bar.py (same evaluate(): adopted bar slowing, rigid spiral with constant pattern speed,
switched on one spiral rotation before today; backward integration; local A(v_phi) and disc median v_R, sigma_R 40 and 25), whose
Sirius/Horn solutions were carried by a slow m = 2 mode (mode ablation, 2026-12-10) and sat at the lower edge of its box (Omega_s 10).
Box (4-d scrambled Sobol, 256 points):
    Omega_s 8.9-14 km/s/kpc (8.87 = the lowest pattern speed whose ILR cut-off leaves the Sun 0.3 kpc inside the spiral),
    contrast 0.05-0.40, arm phase at R0 -30 ... +60 deg ahead of the Sun (stored modulo 180), pitch 6-22 deg.
Questions: how tightly do the inward Sirius/Horn solutions cluster in pattern speed and arm phase (e.g. around Reid et al.'s Local arm at
11.8 deg)? Does any of them also improve the disc median-v_R map?
Usage: python spiral_arm_focused_m2_search.py --run [--model hunter24_vcfit_vc1]   (same 256 Sobol points and seed for every model)
Output: $MIRA_DR4_RUNS/spiral_arm_focused_m2_search_adopted_bar/{evals/NNNN.npz, evals.csv, run.log}
"""
import argparse
import time

import numpy as np
import pandas as pd
from scipy.stats import qmc

import solar_neighbourhood_resonances_test_particles as tp
import spiral_arm_parameter_search_with_adopted_bar as SS

OUT = tp.OUT.parent / "spiral_arm_focused_m2_search_adopted_bar"
LO = np.array([8.9, 0.05, -30.0, 6.0])
HI = np.array([14.0, 0.40, 60.0, 22.0])
N = 256


def designs():
    u = qmc.Sobol(4, scramble=True, seed=20261211).random(N)
    th4 = LO + u * (HI - LO)
    out = []
    for i, (om, c, ph, p) in enumerate(th4):
        out.append((f"m2_{i:03d}", np.array([om, c, ph % 180.0, p, 20.0, 0.0, 0.0, 10.0])))   # m = 3 off (contrast 0)
    return out


def run(OUT=OUT):
    (OUT / "evals").mkdir(parents=True, exist_ok=True)
    logf = open(OUT / "run.log", "a")

    def log(msg):
        line = f"{time.strftime('%F %T')} {msg}"
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()
    ctx = SS.setup()
    log(f"model {SS.KEY}: Omega_b {ctx['b']['Omega']:.3f}, v_c scale {ctx['b']['vc']:.4f}")
    log(f"start: m = 2 only, {N} points; box Omega_s {LO[0]}-{HI[0]}, contrast {LO[1]}-{HI[1]}, phase {LO[2]}-{HI[2]}, pitch {LO[3]}-{HI[3]}")
    for idx, (name, th) in enumerate(designs()):
        fn = OUT / "evals" / f"{idx:04d}.npz"
        if fn.exists():
            continue
        row, arr = SS.evaluate(th, ctx)
        row.update(dict(idx=idx, name=name, **dict(zip(SS.NAMES, th))))
        np.savez(fn, theta=th, row=np.array([str(row)]), **(arr or {}))
        pd.DataFrame([row]).to_csv(OUT / "evals.csv", mode="a", header=not (OUT / "evals.csv").exists(), index=False)
        if row["valid"]:
            log(f"{idx:4d} Om {th[0]:5.2f} c {th[1]:.2f} ph {th[2]:5.1f} p {th[3]:4.1f} | A_Sirius/Horn {row['A_sirius_horn_40']:+.3f} "
                f"(sigma_R 25 {row['A_sirius_horn_25']:+.3f}) A_Herc {row['A_hercules_40']:+.3f} r_local {row['r_local_40']:+.2f} "
                f"r_disc {row['r_disc_40']:+.2f} rms_disc {row['rms_disc_40']:.1f} [{row['minutes']:.1f} min]")
        else:
            log(f"{idx:4d} INVALID: {row['reason']}")
    log("ALL DONE")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", action="store_true")
    # the bar / rotation-curve model (user, 2026-12-13: "launch another spiral arm search ... at the better rotation curve"); the default is the
    # adopted v_c x 1.026 model of the 2026-12-10 search; any other model writes to its own folder
    ap.add_argument("--model", default=SS.KEY)
    a = ap.parse_args()
    out = OUT if a.model == SS.KEY else OUT.with_name(OUT.name + f"_{a.model}")
    SS.KEY = a.model
    if a.run:
        run(out)


if __name__ == "__main__":
    main()
