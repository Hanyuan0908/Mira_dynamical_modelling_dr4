"""Where does the time of one library re-score go, plain vs symmetrised? (user, 2026-12-16: "Why does the symmetrised re-score take so
long? ... That's 20 s per point!")

One point (idx 973 of the adopted run) is scored on the OLD sample (41,107 stars, log P <= 2.6 mask) exactly as dr4_h24_bar4_vc_search.score_traj,
once plain and once symmetrised. The steps of rescore_symmetrized.library_fit are wrapped with wall-clock timers:
- symmetrise;
- selection.observed_library (the K = 10 distance draws and the observables);
- selection.ratio_tables (rho_obs / rho_lib per HEALPix x distance cell);
- selection.evaluate_ratio;
- fs.prepare (binning into rings);
- fs.fit (Fourier coefficients).
Also the number of library samples and the peak memory. Then cProfile of the symmetrised call (top 25 by cumulative time).
Usage: OMP_NUM_THREADS=4 python profile_library_scoring_plain_vs_symmetrised.py
"""
import cProfile
import io
import pstats
import resource
import time

import numpy as np
import pandas as pd

import dr4_h24_bar4_vc_search as S
import rescore_symmetrized as RS
import selection
import test1_nbody_qmc_focused_fourier_stars as fs

TIMES = {}


def timed(mod, name):
    f = getattr(mod, name)

    def w(*a, **k):
        t0 = time.time()
        r = f(*a, **k)
        TIMES[name] = TIMES.get(name, 0.0) + time.time() - t0
        if name == "observed_library":
            TIMES["n_samples"] = len(r[1][0])
        return r
    setattr(mod, name, w)


for mod, name in ((RS, "symmetrise"), (selection, "observed_library"), (selection, "ratio_tables"), (selection, "evaluate_ratio"),
                  (fs, "prepare"), (fs, "fit")):
    timed(mod, name)


def main():
    design = pd.read_csv(S.OUT / "design.csv").set_index("idx")
    p = design.loc[973].to_dict()
    t0 = time.time()
    Dd = S.Data()
    print(f"Data() (data fit, 300 bootstraps, two grids): {time.time() - t0:.1f} s", flush=True)
    tr = np.load(S.RUNS / "traj_0973.npy")
    print(f"trajectory {tr.shape} ({tr.nbytes / 2**30:.2f} GB); kept stars {Dd.keep.sum():,}", flush=True)
    for sym in (False, True):
        TIMES.clear()
        t0 = time.time()
        S.score_traj(Dd, tr, p, sym=sym)
        tot = time.time() - t0
        parts = ", ".join(f"{k} {v:.1f} s" for k, v in TIMES.items() if k != "n_samples")
        print(f"{'symmetrised' if sym else 'plain'}: total {tot:.1f} s | {parts} | library samples {TIMES.get('n_samples', 0):,} | "
              f"peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**30:.2f} GB", flush=True)
    pr = cProfile.Profile()
    pr.enable()
    S.score_traj(Dd, tr, p, sym=True)
    pr.disable()
    s = io.StringIO()
    pstats.Stats(pr, stream=s).sort_stats("cumulative").print_stats(25)
    print(s.getvalue())


if __name__ == "__main__":
    main()
