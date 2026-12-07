"""R0 bias, mechanism test 1 (2026-12-07; user: "consider why R0 is very biased ... 7.6 is very unacceptable"): in the 8-parameter
runs the DATA vector and its bootstrap covariance are recomputed in each trial frame. If the data are noisier (or carry less signal)
at small R0, every model's chi2 differences shrink there and the fit drifts to small R0 for no physical reason (hypothesis).

Frames along the measured ridge V_sun / R0 = 30.2 km/s/kpc (U 11.1, W 7.25 km/s; z_sun 20.8 pc), R0 = 7.6 ... 8.6 kpc. Per frame and
grid (geo20 and 0.3 kpc rings, |z| < 2; log P <= 2.6 Miras, 300 bootstraps -- dr4_h24_bar_and_frame_search.Observed.frame):
  S = chi2 of the data against a ZERO model with the scheme-B components and the data's own covariance (the data's signal-to-noise),
  N_data, the number of usable blocks, the number of stars inside R < 6 kpc, and the median bootstrap sigma of the components used.
Usage: python r0_bias_data_vector_vs_frame.py -> results/r0_bias_data_vector_vs_frame.csv
"""
import numpy as np
import pandas as pd

import dr4_h24_bar_and_frame_search as fr
import test1_nbody_qmc_focused_fourier_stars as fs
from common import RESULTS_DIR

R0S = [7.6, 7.8, 8.0, 8.178, 8.4, 8.6]


def main():
    O = fr.Observed()
    rows = []
    for R0 in R0S:
        stars, dat, data, grids = O.frame(R0, 11.1, 30.2 * R0, 7.25)
        R = np.hypot(stars[O.keep, 0], stars[O.keep, 1])
        for tag, D in data.items():
            fs.set_grid(*D["gargs"])
            cd = D["cd0f"].reshape(D["nb"], 6, -1)
            valid = D["ok"] & np.all(np.isfinite(cd), axis=(1, 2))
            S, nd = fs.scheme_chi2(cd, np.zeros_like(cd), D["cov0"], valid, fs.SCHEMES[fr.B])
            sig = np.sqrt(np.einsum("bii->bi", D["cov0"])[valid])
            fs.set_grid()
            rows.append(dict(R0=R0, V_sun=30.2 * R0, grid=tag, S_zero_model=float(S), N_data=float(nd), n_blocks=int(valid.sum()),
                             n_stars_R_lt_6=int((R < 6).sum()), median_sigma=float(np.median(sig[sig > 0]))))
            r = rows[-1]
            print(f"R0 {R0:5.3f} V {r['V_sun']:6.1f} {tag:14s}: S (data vs zero model) {r['S_zero_model']:8.1f}, N_data {r['N_data']:.0f}, "
                  f"blocks {r['n_blocks']}, stars R < 6 {r['n_stars_R_lt_6']:,}, median bootstrap sigma {r['median_sigma']:.3f}", flush=True)
    pd.DataFrame(rows).to_csv(RESULTS_DIR / "r0_bias_data_vector_vs_frame.csv", index=False)


if __name__ == "__main__":
    main()
