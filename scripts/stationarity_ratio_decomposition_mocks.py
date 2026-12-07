"""Why is the stationarity ratio below 1 at the TRUTH (0.78 on t = 7, 0.84 on Au18)? Selection or distance errors? (user,
2026-12-07: "why would requiring stationarity in density bias our results? Is it a distance-error problem or a selection-function
problem?")

At the TRUE parameters (own family, bar_frac 1, S 1, phi_b 27 deg, Omega_b = the truth), the G < 16 mocks' tracers are integrated
for 1 Gyr (ssl.integrate, accuracy 1e-5, kept at 50 Myr as the runs), and the statistic of the term -- bar-aligned A2/A0 of
four-fold symmetrised positions, |z| < 3, mean of the 1-4 kpc rings (stationarity_reward_test.a2_weighted, SEL) -- is compared
between the tracers and their stacked orbits (t >= 0.25 Gyr), switching the two effects on one at a time:
  0  no selection, no errors: 36,000 parent star particles with true R < 8 kpc drawn with probability ~ mass, true 6D;
     library = their orbits, unobserved                                     -> checks the machinery / steady state
  A  selection, no errors: the mock tracers' TRUE 6D; library = orbits from the true 6D, unobserved
  B  + distance errors in the observation: tracers' OBSERVED positions; library = orbits from the TRUE 6D, observed with
     K = 2 distance-modulus draws (sigma_DM 0.271), as selection.observed_library
  C  the pipeline: tracers' observed positions; library = orbits from the OBSERVED 6D (distance errors in the initial
     conditions), observed with K = 2 draws (= the term as applied)
  and A / B / C with the library weighted by the mock's TRUE selection function S = S_sky(l, b) S_dist(d) S_R(R) (R < 8),
     min(S, 1), normalised per orbit (as stationarity_reward_test's 'selection' variant, but with the exact S the mock was
     built with; for A the true d and R are used, an approximation since the mock selected on the observed d).
Usage: python stationarity_ratio_decomposition_mocks.py -> results/stationarity_ratio_decomposition_mocks.csv
"""
import numpy as np
import pandas as pd
import h5py
import healpy as hp
import agama

import observe
import steady_state_likelihood as ssl
import selection
import stacked_orbit_bar_by_mode as so
from stationarity_reward_test import a2_weighted, SEL
from common import MOCK_DIR, RESULTS_DIR

CASES = {"t7": dict(mock="nbody_mock_selection_g16_sigmaDM0.271_N36k.hdf5", parent="nbody_stars_mwframe.hdf5", galaxy="nbody", Omega=25.20),
         "au18": dict(mock="au18_mock_selection_g16_sigmaDM0.271_N36k.hdf5", parent="au18_stars_mwframe.hdf5", galaxy="au18",
                      Omega=36.27154723331446)}
PHI, K, SEED, N_PARENT = 27.0, 2, 11, 36000


def a2(x, y, w=None):
    return float(np.nanmean(a2_weighted(x, y, np.ones(len(x)) if w is None else w)[SEL]))


def integrate(pot, stars_mw, Om):
    _, tr = ssl.integrate(pot, ssl.rotate_z(stars_mw, np.radians(PHI)), -abs(Om))
    return np.ascontiguousarray(tr[:, ::2])                      # 50 Myr, as the runs (cadence_step 2)


class TrueS:
    def __init__(self, f):
        self.sky, self.sd, self.sr = f["S_sky"][:], f["S_dist"][:], f["S_R"][:]
        self.de, self.re = f["dist_edges"][:], f["R_edges"][:]
        self.nside = int(f.attrs["healpix_nside"])

    def __call__(self, l, b, d, R):
        s = self.sky[hp.ang2pix(self.nside, l, b, lonlat=True, nest=False)]
        i, j = np.digitize(d, self.de) - 1, np.digitize(R, self.re) - 1
        ok = (i >= 0) & (i < len(self.sd)) & (j >= 0) & (j < len(self.sr)) & (R < 8.0)
        out = np.zeros(len(l))
        out[ok] = s[ok] * self.sd[i[ok]] * self.sr[j[ok]]
        return np.clip(out, 0, 1)


def per_orbit_norm(S, n_orbit, nk, k):
    tau = np.clip(S.reshape(k, n_orbit, nk).mean(axis=(0, 2)), selection.TAU_FLOOR, None)
    return S * np.tile(np.repeat(1.0 / tau, nk), k)


def unobserved(tr, Strue=None):
    t = ssl.times_for_traj(tr)
    keep = t >= ssl.T_MIN_GYR - 1e-9
    nk = int(keep.sum())
    w = tr[:, keep].reshape(-1, 6).astype(float)
    m = np.abs(w[:, 2]) < so.ZMAX
    if Strue is None:
        return a2(w[m, 0], w[m, 1])
    g = observe.to_galactic(*ssl.rotate_z(w, -np.radians(PHI)).T)
    S = Strue(g["l"], g["b"], g["d"], np.hypot(w[:, 0], w[:, 1]))
    ws = per_orbit_norm(S, len(tr), nk, 1)
    return a2(w[m, 0], w[m, 1], ws[m])


def observed(tr, sigma, Strue=None):
    t = ssl.times_for_traj(tr)
    ob, (L, B, D, R), nk = selection.observed_library(tr, t, PHI, sigma, seed=SEED, n_draw=K)
    m = np.abs(ob[:, 2]) < so.ZMAX
    if Strue is None:
        return a2(ob[m, 0], ob[m, 1])
    ws = per_orbit_norm(Strue(L, B, D, R), len(tr), nk, K)
    return a2(ob[m, 0], ob[m, 1], ws[m])


def main():
    agama.setUnits(mass=1, length=1, velocity=1)
    ssl.ACCURACY = 1e-5
    rows = []
    for case, c in CASES.items():
        with h5py.File(MOCK_DIR / c["mock"], "r") as f:
            obs = np.column_stack([f[k][:] for k in ("x", "y", "z", "vx", "vy", "vz")]).astype(float)
            tru = np.column_stack([f[k + "_true"][:] for k in ("x", "y", "z", "vx", "vy", "vz")]).astype(float)
            sigma = float(f.attrs["sigma_DM"])
            Strue = TrueS(f)
        with h5py.File(MOCK_DIR / c["parent"], "r") as f:
            P = np.column_stack([f[k][:] for k in ("x", "y", "z", "vx", "vy", "vz")]).astype(float)
            mass = f["mass"][:].astype(float)
        inR = np.flatnonzero(np.hypot(P[:, 0], P[:, 1]) < 8.0)
        pick = np.random.default_rng(5).choice(inR, N_PARENT, replace=False, p=mass[inR] / mass[inR].sum())
        pot = ssl.bar_aligned_potential(1.0, 1.0, c["galaxy"])
        tr_par, tr_true, tr_obs = (integrate(pot, s, c["Omega"]) for s in (P[pick], tru, obs))
        bar = lambda s: ssl.rotate_z(s, np.radians(PHI))
        d_par = a2(*bar(P[pick])[np.abs(P[pick][:, 2]) < so.ZMAX][:, :2].T)
        d_true = a2(*bar(tru)[np.abs(tru[:, 2]) < so.ZMAX][:, :2].T)
        d_obs = a2(*bar(obs)[np.abs(obs[:, 2]) < so.ZMAX][:, :2].T)
        res = {
            "0 no selection, no errors (parent sample)": (unobserved(tr_par), d_par),
            "A selection only (true 6D, unobserved library)": (unobserved(tr_true), d_true),
            "A + true-S weights": (unobserved(tr_true, Strue), d_true),
            "B + distance errors in the observation (true-6D orbits, observed)": (observed(tr_true, sigma), d_obs),
            "B + true-S weights": (observed(tr_true, sigma, Strue), d_obs),
            "C pipeline (orbits from observed 6D, observed)": (observed(tr_obs, sigma), d_obs),
            "C + true-S weights": (observed(tr_obs, sigma, Strue), d_obs),
        }
        print(f"\n=== {case} (truth: own family, bar_frac 1, S 1, phi_b {PHI:g}, Omega_b {c['Omega']:.2f}); data A2: parent {d_par:.4f}, "
              f"tracers true {d_true:.4f}, tracers observed {d_obs:.4f}")
        for k, (al, ad) in res.items():
            rows.append(dict(case=case, test=k, A_lib=al, A_data=ad, ratio=al / ad))
            print(f"  {k:68s} A_lib {al:.4f} / A_data {ad:.4f} = ratio {al / ad:.3f}", flush=True)
    pd.DataFrame(rows).to_csv(RESULTS_DIR / "stationarity_ratio_decomposition_mocks.csv", index=False)


if __name__ == "__main__":
    main()
