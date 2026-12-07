"""R = R_CR / R_bar of the FINAL posterior: slow or fast bar? (user, 2026-12-07: "get the R = R_CR / R_bar and tell me whether we see
a slow or a fast bar").

Final posterior: DR4 Miras (log P <= 2.6), solar frame fixed, symmetrised chi2 on the regular grid, +-30% potential-bar prior
(chains potential_bar_prior_chain_<case>_potbar_prior_0p7_to_1p3.npy).
R_CR: Omega_c(R) = v_c / R = Omega_b in the family's axisymmetric potential (bar_frac 0; the same for every bar_frac, S).
R_bar, two definitions:
  (a) L_dyn: the adopted dynamical length (p99 of the filtered x1 apocentres) of each finished final-posterior draw
      (bar_dynamical_length_final_posterior.py), with that draw's own R_CR -> R per draw;
  (b) the potential's density bar: the radius outside the peak where the baryon-Sigma |A2/A0| falls to half its maximum (0.1 kpc rings
      to 10 kpc), tabulated on (bar_frac, S) and interpolated onto the posterior samples.
Classes (Debattista & Sellwood 2000): fast 1.0 <= R <= 1.4, slow R > 1.4, ultrafast R < 1.0.
Usage: python corotation_ratio_final_posterior.py -> results/corotation_ratio_final_posterior.{csv,txt}
"""
import numpy as np
import pandas as pd
import agama
from scipy.interpolate import RegularGridInterpolator

import steady_state_likelihood as ssl
import stacked_orbit_bar_by_mode as so
import bar_x1_regular_and_shape_filter_dr4_frame8 as bx
import bar_dynamical_length_final_posterior as fp
from x1_main_body import main_body_cut
from common import RESULTS_DIR

RG = np.arange(0.1, 10.0001, 0.1)
F_GRID = np.linspace(0.25, 1.5, 14)
S_GRID = np.linspace(0.5, 1.8, 12)


def a2_profile(pot):
    ph = np.linspace(0, 2 * np.pi, 72, endpoint=False)
    RR, PP = np.meshgrid(RG, ph, indexing="ij")
    z = 0.05 * np.sinh(np.linspace(-np.arcsinh(3.0 / 0.05), np.arcsinh(3.0 / 0.05), 61))
    X, Y = (RR * np.cos(PP)).ravel(), (RR * np.sin(PP)).ravel()
    pts = np.column_stack([np.repeat(X, len(z)), np.repeat(Y, len(z)), np.tile(z, len(X))])
    sig = np.trapezoid(pot.density(pts).reshape(len(X), len(z)), z, axis=1).reshape(RR.shape)
    return np.abs((sig * np.exp(2j * PP)).sum(1)) / sig.sum(1)


def omega_c_inverse(gal):
    pot = ssl.bar_aligned_potential(0.0, 1.0, gal)
    R = np.linspace(1.0, 15.0, 2801)
    Oc = np.sqrt(-R * pot.force(np.column_stack([R, 0 * R, 0 * R]))[:, 0]) / R
    o = np.argsort(Oc)
    return lambda om: np.interp(om, Oc[o], R[o])


def classes(r):
    return f"fast (1.0-1.4) {np.mean((r >= 1.0) & (r <= 1.4)):.2f}, slow (> 1.4) {np.mean(r > 1.4):.2f}, ultrafast (< 1) {np.mean(r < 1.0):.2f}"


def main():
    agama.setUnits(mass=1, length=1, velocity=1)
    rows = []
    for case, (gal, lab) in fp.CASES.items():
        rcr = omega_c_inverse(gal)
        ch = np.load(RESULTS_DIR / f"potential_bar_prior_chain_{case}_potbar_prior_0p7_to_1p3.npy")
        Rc = rcr(ch[:, 0])
        qc = np.percentile(Rc, [16, 50, 84])
        print(f"\n=== {lab}: final posterior Omega_b {np.median(ch[:, 0]):.2f} ({np.percentile(ch[:, 0], 16):.2f}-{np.percentile(ch[:, 0], 84):.2f}) "
              f"-> R_CR {qc[1]:.2f} ({qc[0]:.2f}-{qc[2]:.2f}) kpc")
        # (a) L_dyn per finished draw
        d = fp.draws(case)
        per = []
        for k in range(fp.N_DRAW):
            f = fp.RUNS / f"{case}_draw_{k:02d}.npz"
            if not f.exists():
                continue
            z = np.load(f)
            _, _, x1, g = bx.classify(z["table"], list(z["cols"]))
            Ra = g("R_apo")[x1]
            cut, _ = main_body_cut(Ra)
            L = float(np.percentile(Ra[Ra < cut], 99))
            rc = float(rcr(d.loc[k, "Omega_abs"]))
            per.append((k, rc, L, rc / L))
            rows.append(dict(family=lab, definition="L_dyn (x1 p99)", draw=k, Omega=d.loc[k, "Omega_abs"], R_CR=rc, R_bar=L, R=rc / L))
        if per:
            P = np.array(per)
            qL, qR = np.percentile(P[:, 2], [16, 50, 84]), np.percentile(P[:, 3], [16, 50, 84])
            print(f"  (a) L_dyn, {len(P)} of {fp.N_DRAW} draws: L_dyn {qL[1]:.2f} ({qL[0]:.2f}-{qL[2]:.2f}) kpc; R = {qR[1]:.2f} ({qR[0]:.2f}-{qR[2]:.2f}); "
                  f"per draw " + ", ".join(f"{r:.2f}" for r in P[:, 3]) + f" | {classes(P[:, 3])}")
        else:
            print("  (a) L_dyn: no final-posterior draw finished yet")
        # (b) the potential's A2 half-maximum length
        T = np.full((len(F_GRID), len(S_GRID)), np.nan)
        for i, fb in enumerate(F_GRID):
            for j, S in enumerate(S_GRID):
                p = a2_profile(so.baryons(gal, fb, S))
                jm = int(np.argmax(p))
                out = np.flatnonzero(p[jm:] < 0.5 * p[jm])
                T[i, j] = RG[jm + out[0]] if len(out) else np.nan
        print(f"  (b) A2 half-max length table: {np.isnan(T).sum()} of {T.size} cells without a crossing inside 10 kpc")
        it = RegularGridInterpolator((F_GRID, S_GRID), T)
        Lh = it(np.column_stack([np.clip(ch[:, 3], F_GRID[0], F_GRID[-1]), np.clip(ch[:, 2], S_GRID[0], S_GRID[-1])]))
        ok = np.isfinite(Lh)
        Rr = Rc[ok] / Lh[ok]
        qL, qR = np.percentile(Lh[ok], [16, 50, 84]), np.percentile(Rr, [16, 50, 84])
        print(f"  (b) potential A2 half-max length {qL[1]:.2f} ({qL[0]:.2f}-{qL[2]:.2f}) kpc [{ok.mean():.0%} of samples defined] -> R = {qR[1]:.2f} "
              f"({qR[0]:.2f}-{qR[2]:.2f}) | {classes(Rr)}")
        rows.append(dict(family=lab, definition="potential A2 half-max", draw=-1, Omega=float(np.median(ch[:, 0])), R_CR=float(qc[1]), R_bar=float(qL[1]),
                         R=float(qR[1]), R_p16=float(qR[0]), R_p84=float(qR[2])))
    pd.DataFrame(rows).to_csv(RESULTS_DIR / "corotation_ratio_final_posterior.csv", index=False)


if __name__ == "__main__":
    main()
