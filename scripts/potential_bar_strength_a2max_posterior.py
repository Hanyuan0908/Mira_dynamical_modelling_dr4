"""|A2/A0|_max of the fitted Milky Way potentials, with its posterior uncertainty (user, 2026-12-07: "what's the |A2/A0|_max bar strength
and its uncertainty of both potentials?").

Definition: the m = 2 Fourier amplitude |sum Sigma e^{2 i phi}| / sum Sigma of the trial potential's BARYON surface density (|z| < 3 kpc;
stacked_orbit_bar_by_mode.baryons, the scaled family: bar_frac x bar of the published model, stretched by S), in 0.1 kpc rings over
0.1-6 kpc; |A2/A0|_max = its maximum over R, and R(A2_max) where it peaks. Phase-free, so the bar orientation of the files does not
matter. Tabulated on a 14 x 12 grid in (bar_frac, S) over the DR4 box and interpolated onto the posterior samples.
Posteriors: DR4 Miras (log P <= 2.6), solar frame fixed, symmetrised chi2 on the regular grid (0.3 kpc rings, one |z| < 2 layer):
chi2 only, and with the +-30% potential-bar prior (potential_bar_prior_posteriors.py chains). Also the published models (bar_frac 1, S 1).
Usage: python potential_bar_strength_a2max_posterior.py -> results/potential_bar_strength_a2max_posterior.{csv,txt}
"""
import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator

import stacked_orbit_bar_by_mode as so
from common import RESULTS_DIR

FAMS = {"dr4_h24": ("mw", "Hunter+24"), "dr4_s22": ("sormani22", "Sormani+22")}
RG = np.arange(0.1, 6.0001, 0.1)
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


def main():
    rows = []
    for case, (galaxy, lab) in FAMS.items():
        A = np.zeros((len(F_GRID), len(S_GRID)))
        Rm = np.zeros_like(A)
        for i, f in enumerate(F_GRID):
            for j, S in enumerate(S_GRID):
                prof = a2_profile(so.baryons(galaxy, f, S))
                A[i, j], Rm[i, j] = prof.max(), RG[np.argmax(prof)]
        iA = RegularGridInterpolator((F_GRID, S_GRID), A)
        iR = RegularGridInterpolator((F_GRID, S_GRID), Rm)
        p0 = a2_profile(so.baryons(galaxy, 1.0, 1.0))
        print(f"{lab}: published model (bar_frac 1, S 1): |A2/A0|_max {p0.max():.3f} at R {RG[np.argmax(p0)]:.1f} kpc", flush=True)
        rows.append(dict(family=lab, variant="published model (bar_frac 1, S 1)", A2max_p50=float(p0.max()), R_at_max_p50=float(RG[np.argmax(p0)])))
        for vtag, vlab in (("chi2_only", "chi2 only"), ("potbar_prior", "+ potential-bar prior +-30%")):
            ch = np.load(RESULTS_DIR / f"potential_bar_prior_chain_{case}_{vtag}_0p7_to_1p3.npy")
            fs = np.column_stack([np.clip(ch[:, 3], F_GRID[0], F_GRID[-1]), np.clip(ch[:, 2], S_GRID[0], S_GRID[-1])])
            a, r = iA(fs), iR(fs)
            qa, qr = np.percentile(a, [16, 50, 84]), np.percentile(r, [16, 50, 84])
            rows.append(dict(family=lab, variant=vlab, A2max_p16=qa[0], A2max_p50=qa[1], A2max_p84=qa[2], R_at_max_p16=qr[0], R_at_max_p50=qr[1],
                             R_at_max_p84=qr[2], bar_frac_p50=float(np.median(ch[:, 3])), S_p50=float(np.median(ch[:, 2])), Omega_p50=float(np.median(ch[:, 0]))))
            print(f"{lab}, {vlab}: |A2/A0|_max {qa[1]:.3f} (16-84% {qa[0]:.3f}-{qa[2]:.3f}; +{qa[2] - qa[1]:.3f} / -{qa[1] - qa[0]:.3f}) at R "
                  f"{qr[1]:.1f} ({qr[0]:.1f}-{qr[2]:.1f}) kpc | posterior bar_frac {np.median(ch[:, 3]):.2f}, S {np.median(ch[:, 2]):.2f}, "
                  f"Omega {np.median(ch[:, 0]):.1f}", flush=True)
    pd.DataFrame(rows).to_csv(RESULTS_DIR / "potential_bar_strength_a2max_posterior.csv", index=False)


if __name__ == "__main__":
    main()
