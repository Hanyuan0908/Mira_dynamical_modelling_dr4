"""HWR's alternative to the tempered likelihood (comment on the 2026-12-26 draft: "is that correct? Perhaps add the model covariance to C
instead"; user, 2026-12-31: "try the covariance method HWR proposed. What exactly is that implementation and how can that capture the model
noise?").

Idea. The library's model vector m-hat(theta) = m(theta) + eps(theta) carries Monte Carlo noise eps (a finite set of orbits, integrated
chaotically) that the data covariance C_d does not include. If eps ~ N(0, C_m), independent of the data, marginalising over it gives
d - m-hat ~ N(0, C_d + C_m), so chi2 = sum_rings (d - m-hat)^T (C_d + C_m)^-1 (d - m-hat) and ln L = -chi2 / 2, with no temperature.

Implementation (final-catalogue run, 38,303 Miras; symmetrised library; scheme B; 0.3 kpc rings inside 6 kpc, one |z| < 2 layer):
1. C_m per ring from the 41 jitter runs at the best design point (idx 47; dr4_h24_bar4_vc_final_catalogue_sample.py --sym-jitter): the 17
   fitted model terms of runs 1-40 (run 0 = the unperturbed point), each run with parameters offset by N(0, JITTER) (0.25 km/s/kpc in
   Omega_b, 0.15 deg in phi_b, 0.7% in S and bar_frac, 0.1% in S_Vc). The offsets are recomputed with the run's seed (2123).
   - "detrended": the terms regressed on [1, the five offsets] per ring; C_m = residual covariance / (40 - 6). This removes the smooth,
     real response of the model to the offsets, which is not noise.
   - "raw": the plain covariance of the 40 runs (an upper bound).
   - "diagonal": the detrended variances only (robust against the noise of a 17 x 17 covariance from 34 degrees of freedom).
   C_m is in the library's (bar) frame, like the model vector; the data and C_d are rotated to each design point's frame as in
   dr4_h24_bar4_vc_search.chi2_schemes. The Hartlap factor multiplies the inverse, as there.
2. chi2 of every design point (stored symmetrised library coefficients, sym_NNNN.npz) and of the 41 jitter runs (for the jitter scale of
   the new chi2, T1_new = std(chi2[1:] - chi2[0]) as the pipeline).
3. Posteriors with the pipeline's emulator and sampler (solar_frame_feasibility_t7.emulator; emcee 48 walkers x 4000 steps, discard
   1500, thin 5), ln L = -(chi2 - min) / 2 (T = 1), for S_Vc = 1 and S_Vc free, both with the potential-bar prior, and S_Vc = 1 without
   the prior; compared with the current tempered ones (T1 = 6.59, C_d only).
Usage: python model_covariance_in_chi2_instead_of_tempering.py
Output: results/model_covariance_in_chi2_instead_of_tempering.{txt,json}, chains results/<run>_final_catalogue/chain_sym_r0.3_B_modelcov_*.npy
"""
import json

import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator

import dr4_h24_bar4_vc_final_catalogue_sample as FC
import dr4_h24_bar4_vc_search as S
import steady_state_likelihood as ssl
import stacked_orbit_bar_by_mode as so
import test1_nbody_qmc_focused_fourier_stars as fs
from test1_nbody_qmc_focused_fourier_stars import rotation
from stationarity_reward_test import a2_weighted, SEL
from solar_frame_feasibility_t7 import emulator
from common import ROOT

TAG = "_r0.3_z2_dz2"
OUT = ROOT / "results" / "model_covariance_in_chi2_instead_of_tempering"
IDX = [f * fs.NK + k for f, t in S.SCHEMES["B"].items() for k in t]
H = (fs.N_BOOT - len(IDX) - 2) / (fs.N_BOOT - 1)


def jitter_offsets(best):
    rng = np.random.default_rng(2123)
    pts = []
    for rr in range(41):
        p = {k: float(best[k]) for k in S.PARS}
        if rr:
            for k in S.PARS:
                p[k] += S.JITTER[k] * rng.standard_normal()
        pts.append(p)
    return pts


def chi2(D, cl, phi, Cm):
    T = rotation(phi - S.BAR_ANGLE_DEG)
    cd = (D["cd0f"] @ T.T).reshape(D["nb"], 6, -1)
    cov = np.einsum("ij,bjk,lk->bil", T, D["cov0"], T)
    valid = D["ok"] & np.all(np.isfinite(cd), axis=(1, 2)) & np.all(np.isfinite(cl), axis=(1, 2))
    x2, nd = 0.0, 0
    for r in range(D["n_ring"]):
        if not valid[r]:
            continue
        dv = (cd[r] - cl[r]).reshape(-1)[IDX]
        C = cov[r][np.ix_(IDX, IDX)] + (Cm[r] if Cm is not None else 0.0)
        x2 += H * float(dv @ np.linalg.solve(C, dv))
        nd += len(IDX)
    return x2, nd


def main():
    FC.use_new()
    L = []
    Dd = S.Data()
    D = Dd.data[TAG]
    ev = pd.read_csv(FC.NEW_OUT / "evals_sym.csv")
    evp = pd.read_csv(FC.NEW_OUT / "evals.csv")
    best = evp.loc[evp[f"chi2_B{TAG}"].idxmin()]                  # the jitter runs sit at the plain-chi2 best point (as FC.jitter)
    pts = jitter_offsets(best)
    J = np.array([np.load(FC.NEW_RUNS / f"jitter_sym_{rr:02d}.npz")[f"coef{TAG}"].astype(float) for rr in range(41)])   # (41, nb, 6, 5)
    off = np.array([[pts[rr][k] - pts[0][k] for k in S.PARS] for rr in range(1, 41)])
    X = np.column_stack([np.ones(40), off])
    n_ring = D["n_ring"]
    Cm = {"raw": [], "detrended": [], "diagonal": []}
    ratio_rows = []
    T47 = rotation(float(best.phi_b_deg) - S.BAR_ANGLE_DEG)
    covd = np.einsum("ij,bjk,lk->bil", T47, D["cov0"], T47)
    for r in range(n_ring):
        Y = J[1:, r].reshape(40, -1)[:, IDX]
        Cm["raw"].append(np.cov(Y, rowvar=False))
        beta, *_ = np.linalg.lstsq(X, Y, rcond=None)
        res = Y - X @ beta
        Cd_ = res.T @ res / (40 - X.shape[1])
        Cm["detrended"].append(Cd_)
        Cm["diagonal"].append(np.diag(np.diag(Cd_)))
        ratio_rows.append(np.sqrt(np.diag(Cd_) / np.diag(covd[r][np.ix_(IDX, IDX)])))
    rat = np.array(ratio_rows)                                     # (rings, 17): sigma_model / sigma_data
    names = [f"{['vR', 'vphi', 'vz', 'sigR2', 'sigphi2', 'sigz2'][f]} {fs.TERMS[k]}" for f, t in S.SCHEMES["B"].items() for k in t]
    L.append(f"model noise from {len(J) - 1} jitter runs at idx {int(best.idx)} (detrended on the offsets): sigma_model / sigma_data per term, "
             f"median over the {n_ring} rings:")
    L.append("  " + ", ".join(f"{n} {np.median(rat[:, i]):.2f}" for i, n in enumerate(names)))
    L.append(f"  all terms: median {np.median(rat):.2f}, 16-84% {np.percentile(rat, 16):.2f}-{np.percentile(rat, 84):.2f}, max {rat.max():.2f}; "
             f"raw (not detrended) median {np.median([np.sqrt(np.diag(Cm['raw'][r]) / np.diag(covd[r][np.ix_(IDX, IDX)])) for r in range(n_ring)]):.2f}")

    # chi2 for every design point and jitter run, current and with C_m
    coefs = {int(i): np.load(FC.NEW_RUNS / f"sym_{int(i):04d}.npz")[f"coef{TAG}"].astype(float) for i in ev.idx}
    summary = {}
    for var in [None, "diagonal", "detrended", "raw"]:
        cm = None if var is None else Cm[var]
        x = np.array([chi2(D, coefs[int(i)], float(ph), cm)[0] for i, ph in zip(ev.idx, ev.phi_b_deg)])
        xj = np.array([chi2(D, J[rr], pts[rr]["phi_b_deg"], cm)[0] for rr in range(41)])
        T1 = float(np.std(xj[1:] - xj[0], ddof=1))
        lab = "C_d only (current)" if var is None else f"C_d + C_m ({var})"
        b = int(np.argmin(x))
        ev[f"chi2_{var or 'current'}"] = x
        summary[lab] = dict(best_idx=int(ev.idx[b]), chi2_min=float(x[b]), T1=T1, chi2_idx973=float(x[ev.idx.values == 973][0]),
                            chi2_idx90=float(x[ev.idx.values == 90][0]))
        L.append(f"{lab}: best idx {int(ev.idx[b])} chi2 {x[b]:.2f} for 340 terms; idx 90 {summary[lab]['chi2_idx90']:.2f}, idx 973 "
                 f"{summary[lab]['chi2_idx973']:.2f}; jitter scale of this chi2 T1 = {T1:.2f}")
    # posteriors: current (tempered, check) and C_d + C_m (detrended) at T = 1
    import emcee
    F = np.linspace(0.25, 1.5, 14)
    Sg = np.linspace(0.5, 1.8, 12)
    Tab = np.array([[float(np.mean(so.model_a2(so.baryons(S.GALAXY, f, s), so.files_bar_angle_deg(S.GALAXY))[SEL])) for s in Sg] for f in F])
    a2pot = RegularGridInterpolator((F, Sg), Tab)
    w = Dd.stars[Dd.keep]
    phig = np.linspace(15, 30, 61)
    a2m = np.array([np.nanmean(a2_weighted(*(lambda s: (s[:, 0], s[:, 1]))(ssl.rotate_z(w, np.radians(ph))[np.abs(w[:, 2]) < so.ZMAX]),
                                           np.ones(int((np.abs(w[:, 2]) < so.ZMAX).sum())))[SEL]) for ph in phig])

    def potbar_ok(q):
        p = S.from_unit(np.atleast_2d(q))
        fS = np.column_stack([np.clip(np.exp(p[:, 3]), F[0], F[-1]), np.clip(np.exp(p[:, 2]), Sg[0], Sg[-1])])
        r = a2pot(fS) / np.interp(p[:, 1], phig, a2m)
        return (r >= 0.7) & (r <= 1.3)

    u = S.to_unit(ev)
    uf = (1.0 - S.BOX["vc_scale"][0]) / (S.BOX["vc_scale"][1] - S.BOX["vc_scale"][0])
    post = {}
    for lab, col, T in [("current: C_d only, T1 6.59 (check)", "chi2_current", 6.59), ("HWR: C_d + C_m (detrended), T = 1", "chi2_detrended", 1.0),
                        ("C_d + C_m (detrended), tempered at its own T1", "chi2_detrended", summary["C_d + C_m (detrended)"]["T1"])]:
        y = -(ev[col].values - ev[col].min()) / (2 * T)
        emu = emulator(u, y)
        for vlab, prior, fix in [("S_Vc = 1 + prior", potbar_ok, True), ("S_Vc free + prior", potbar_ok, False), ("S_Vc = 1, no prior", None, True)]:
            nd = 4 if fix else 5

            def full(Q):
                Q = np.atleast_2d(Q)
                return np.column_stack([Q, np.full(len(Q), uf)]) if fix else Q

            def lp(Q):
                Qf = full(Q)
                o = np.asarray(emu(Qf), dtype=float).ravel()
                bad = np.any(Qf < 0, axis=1) | np.any(Qf > 1, axis=1)
                if prior is not None:
                    bad |= ~prior(np.clip(Qf, 0, 1))
                o[bad] = -np.inf
                return o

            start = u[np.argsort(-y)][:, :nd]
            start = start[np.isfinite(lp(start))][:8]
            smp = emcee.EnsembleSampler(48, nd, lp, vectorize=True)
            smp.random_state = np.random.RandomState(2).get_state()
            p0 = np.clip(start[np.arange(48) % len(start)] + 1e-3 * np.random.default_rng(1).standard_normal((48, nd)), 0, 1)
            p0 = np.array([q if np.isfinite(lp(q)[0]) else start[0] for q in p0])
            smp.run_mcmc(p0, 4000, progress=False)
            ch = S.from_unit(full(smp.get_chain(discard=1500, thin=5, flat=True)))
            ch[:, 2:4] = np.exp(ch[:, 2:4])
            q = np.percentile(ch, [16, 50, 84], axis=0)
            key = f"{lab} | {vlab}"
            post[key] = {k: [float(v) for v in q[:, i]] for i, k in enumerate(["Omega_b", "phi_b", "S_L", "S_A", "S_Vc"])}
            post[key]["slow_share"] = float(np.mean(ch[:, 0] < 30))
            if col == "chi2_detrended" and T == 1.0:
                np.save(FC.NEW_OUT / f"chain_sym_r0.3_B_modelcov_T1_{vlab.replace(' ', '_').replace('=', 'eq').replace('+', 'plus').replace(',', '')}.npy", ch)
            o_ = post[key]["Omega_b"]
            L.append(f"{key}: Omega_b {o_[1]:.2f} ({o_[0]:.2f}-{o_[2]:.2f}; half-width {(o_[2] - o_[0]) / 2:.2f}); phi_b {post[key]['phi_b'][1]:.1f}; "
                     f"S_L {post[key]['S_L'][1]:.3f}; S_A {post[key]['S_A'][1]:.3f} ({post[key]['S_A'][0]:.2f}-{post[key]['S_A'][2]:.2f}); "
                     f"S_Vc {post[key]['S_Vc'][1]:.4f}; share Omega_b < 30 {post[key]['slow_share']:.2f}")
    json.dump(dict(model_noise_ratio_median=float(np.median(rat)), chi2=summary, posteriors=post), open(OUT.with_suffix(".json"), "w"), indent=1)
    txt = "\n".join(L)
    OUT.with_suffix(".txt").write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
