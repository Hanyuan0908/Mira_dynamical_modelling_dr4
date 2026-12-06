"""Catch-up / literature check (2026-12-06): Zhang et al. (2024, Sec. 4) take "the FFT of the time series in R and X coordinates"
(REAL coordinates) for Omega_R/Omega_x; our pipeline used the complex signals R + i v_R, x + i v_x (the _withv columns, km/s with
kpc). Both are in the saved freq tables (bare: Omega_R, Omega_x). At the 11 design points within dlnL < 2 of the best (geo20,
kinematics + stationarity tau 0.1) of gaia_dr4_mira_lmcw0686_hunter24_frame8, log P <= 2.6 Miras: n of "bar stars"
(|Omega_R/Omega_x - 2| <= 0.2, r_apo < 7 kpc), their overlap, p99.5 of R_apo (all, and with the second apocentre peak removed),
and the same with Zhang et al.'s Milky Way apocentre cut (6 kpc) instead of 7.
Usage: python x1_real_vs_complex_frequencies.py
"""
import json

import numpy as np
import pandas as pd

import dr4_h24_bar_and_frame_search as fr
from x1_main_body import main_body_cut


def main():
    keep = np.load(fr.MASK)
    res = json.load(open(fr.OUT / "dynamical_length_main_body_posterior.json"))
    idxs = [r for r in res if r["grid"] == "_geo20_z2_dz2" and "idx" in r][0]["idx"]
    print("idx | n bar stars complex / real / both | p99.5 R_apo complex / real | second peak removed: complex / real | real, r_apo < 6: n, p99.5, peak removed")
    rows = []
    for i in idxs:
        d = np.load(fr.RUNS / f"freq_{i:04d}.npz")
        c, T = list(d["cols"]), d["table"][keep].astype(float)
        g = lambda k: T[:, c.index(k)]
        with np.errstate(invalid="ignore", divide="ignore"):
            rc = g("Omega_R_withv") / g("Omega_x_withv")
            rr = g("Omega_R") / g("Omega_x")
        Ra = g("R_apo")
        mc = (np.abs(rc - 2) <= 0.2) & (g("r_apo") < 7)
        mr = (np.abs(rr - 2) <= 0.2) & (g("r_apo") < 7)
        m6 = (np.abs(rr - 2) <= 0.2) & (g("r_apo") < 6)
        main = lambda m: np.percentile(Ra[m][Ra[m] < main_body_cut(Ra[m])[0]], 99.5)
        r = dict(idx=i, n_complex=int(mc.sum()), n_real=int(mr.sum()), n_both=int((mc & mr).sum()),
                 L_complex=np.percentile(Ra[mc], 99.5), L_real=np.percentile(Ra[mr], 99.5), Lm_complex=main(mc), Lm_real=main(mr),
                 n_real6=int(m6.sum()), L_real6=np.percentile(Ra[m6], 99.5), Lm_real6=main(m6))
        rows.append(r)
        print(f"{i:4d} | {r['n_complex']} / {r['n_real']} / {r['n_both']} | {r['L_complex']:.2f} / {r['L_real']:.2f} | "
              f"{r['Lm_complex']:.2f} / {r['Lm_real']:.2f} | {r['n_real6']}, {r['L_real6']:.2f}, {r['Lm_real6']:.2f}")
    df = pd.DataFrame(rows)
    df.to_csv(fr.OUT / "x1_real_vs_complex_frequencies.csv", index=False)
    print("median over the points: " + ", ".join(f"{k} {df[k].median():.2f}" for k in df.columns if k != "idx"))


if __name__ == "__main__":
    main()
