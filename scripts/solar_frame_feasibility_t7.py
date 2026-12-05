"""Can the method also constrain the Sun's Galactocentric distance R0 and velocity (U, V, W)_sun? Feasibility test on the
t = 7 N-body mock (user, 2026-12-05: "add these four as free parameters ... a preliminary small-scale test (~500 libraries)").

The data are heliocentric observables (l, b, d_obs, pm_l, pm_b, v_los). Their Galactocentric phase-space coordinates, and so
the orbits' initial conditions AND the data's Fourier moments, depend on the solar frame. AGAMA's
getGalactocentricFromGalactic / getGalacticFromGalactocentric take galcen_distance (R0), galcen_v_sun = (U, V, W) and z_sun;
observe.py wraps them with the module-level observe.FRAME, which is set here for each trial point, so the data conversion
AND the library's "observation" (selection.observed_library: distance-error draws and the sfratio selection, done from the
trial Sun) use the same trial frame. z_sun stays at 20.8 pc.

Parameters (8): |Omega_b|, phi_b, S, bar_frac (the focused t = 7 box) + R0, U_sun, V_sun, W_sun (boxes with the truth
off-centre). Truth: 26.02, 27, 1, 1 | 8.122 kpc, (12.9, 245.6, 7.78) km/s (the mock's attrs). Design: 512 scrambled Sobol
points (seed 5101). Mock: nbody_mock_selection_sigmaDM0.271_N50k.hdf5 (50,218 stars, 12.5% distance errors, DR3-like
selection), family nbody (check_family: 1.5e-16). Per point: convert the observables with the trial frame; fit the data
(27 deg, 300 bootstraps) on each grid; integrate 1 Gyr in the trial potential (stars rotated by +phi_b, frame at
-|Omega_b|), keep 50 Myr; library sfratio K = 10 (plain, rescore_symmetrized.library_fit with sym=False); scheme B chi2 on
the default grid and geo20 |z| < 2. Trajectories are saved (25 MB each) so the library can be re-scored later.
Caveat: the data vector itself changes with the trial frame, so chi2 at different points compares slightly different
data vectors (the binning of the same stars moves); this is a feasibility test, not yet a likelihood in observable space.

Modes: --design | (workers) --stride N --offset k | --merge | --check | --jitter (T1 at the best point) | --posterior
Usage: see run_solar_frame_feasibility_t7.sh. Results: results/solar_frame_feasibility_t7/, figures/solar_frame_feasibility_t7_*.png
"""
import argparse
import json
import os
import resource
import time
from pathlib import Path

import numpy as np
import pandas as pd
import h5py
from scipy.stats import qmc

from common import MOCK_DIR, RESULTS_DIR, BAR_ANGLE_DEG
import observe
import steady_state_likelihood as ssl
import test1_nbody_qmc_focused_fourier_stars as fs
import test1_nbody_qmc as old
from test2b_qmc_distance_error_run import claim
from rescore_symmetrized import library_fit, score

RUN = "solar_frame_feasibility_t7"
OUT = RESULTS_DIR / RUN
RUNS = Path(os.environ.get("MIRA_DR4_RUNS", Path.home() / "mira_dr4_runs")) / RUN
MOCK = MOCK_DIR / "nbody_mock_selection_sigmaDM0.271_N50k.hdf5"
GALAXY = "nbody"
B = "fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024"
Z_SUN = 0.0208
PARS = ["Omega_abs", "phi_b_deg", "lnS", "lnf", "R0", "U_sun", "V_sun", "W_sun"]
BOX = {"Omega_abs": (20.0, 32.0), "phi_b_deg": (15.0, 39.0), "lnS": (np.log(0.6), np.log(1.65)), "lnf": (np.log(0.45), np.log(2.0)),
       "R0": (7.5, 8.5), "U_sun": (0.0, 30.0), "V_sun": (220.0, 260.0), "W_sun": (0.0, 20.0)}
TRUTH = {"Omega_abs": 26.02, "phi_b_deg": 27.0, "lnS": 0.0, "lnf": 0.0, "R0": 8.122, "U_sun": 12.9, "V_sun": 245.6, "W_sun": 7.78}
GRIDS = [(0.3, 3.0, 1.0, None), (0.3, 2.0, 2.0, "geo20")]
JITTER = {"Omega_abs": 0.25, "phi_b_deg": 0.15, "lnS": 0.007, "lnf": 0.007, "R0": 0.005, "U_sun": 0.1, "V_sun": 0.1, "W_sun": 0.1}
N_DESIGN, SEED = 512, 5101


def to_unit(df):
    return np.column_stack([(df[k].values - BOX[k][0]) / (BOX[k][1] - BOX[k][0]) for k in PARS])


def from_unit(u):
    return np.column_stack([BOX[k][0] + u[:, i] * (BOX[k][1] - BOX[k][0]) for i, k in enumerate(PARS)])


def make_design():
    u = qmc.Sobol(d=len(PARS), scramble=True, seed=SEED).random(N_DESIGN)
    df = pd.DataFrame(from_unit(u), columns=PARS)
    df.insert(0, "idx", np.arange(N_DESIGN))
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / "design.csv", index=False)
    json.dump(dict(box={k: list(map(float, v)) for k, v in BOX.items()}, truth=TRUTH, n=N_DESIGN, seed=SEED, z_sun=Z_SUN,
                   mock=MOCK.name, galaxy=GALAXY, grids=[list(g) for g in GRIDS]), open(OUT / "design_meta.json", "w"), indent=1)
    print(f"design: {N_DESIGN} points -> {OUT / 'design.csv'}")


class Observed:
    """The mock's heliocentric observables, converted to any trial frame."""
    def __init__(self):
        with h5py.File(MOCK, "r") as f:
            self.obs = {k: f[k][:].astype(np.float64) for k in ("l", "b", "d", "pml", "pmb", "vlos")}
            self.stored = np.column_stack([f[k][:] for k in ("x", "y", "z", "vx", "vy", "vz")])
            self.sigma_dm = float(f.attrs["sigma_DM"])
        n = len(self.obs["l"])
        self.boot = np.random.default_rng(fs.SEED).multinomial(n, np.full(n, 1 / n), size=fs.N_BOOT).astype(float)

    def frame(self, R0, U, V, W):
        observe.FRAME = dict(galcen_distance=float(R0), z_sun=Z_SUN, galcen_v_sun=(float(U), float(V), float(W)))
        o = self.obs
        stars = np.column_stack(observe.to_galactocentric(o["l"], o["b"], o["d"], o["pml"], o["pmb"], o["vlos"]))
        dat = (o["l"], o["b"], o["d"], np.hypot(stars[:, 0], stars[:, 1]))
        data, grids = {}, {}
        for ga in GRIDS:
            tag = fs.set_grid(*ga) or "default"
            cd0, cov0, _, ok = fs.data_fit(stars, BAR_ANGLE_DEG, self.boot)
            data[tag] = dict(cd0f=cd0.reshape(fs.NB, -1), cov0=cov0, ok=ok, nb=fs.NB, gargs=ga)
            grids[tag] = (ga, ok)
        fs.set_grid()
        return stars, dat, data, grids


def evaluate(O, p, save=None):
    """chi2, N_data per grid at one 8-parameter point (dict with PARS keys)."""
    stars, dat, data, grids = O.frame(p["R0"], p["U_sun"], p["V_sun"], p["W_sun"])
    ssl.ACCURACY = old.ACCURACY
    pot = ssl.bar_aligned_potential(float(np.exp(p["lnf"])), float(np.exp(p["lnS"])), GALAXY)
    _, traj = ssl.integrate(pot, ssl.rotate_z(stars, np.radians(p["phi_b_deg"])), -abs(p["Omega_abs"]))
    traj = np.ascontiguousarray(traj[:, ::2]).astype(np.float32)
    if save is not None:
        np.save(save, traj)
    cls = library_fit(traj, float(p["phi_b_deg"]), O.sigma_dm, dat, grids, sym=False)
    res = {}
    for tag, cl in cls.items():
        x2, nd = score(cl, data[tag], float(p["phi_b_deg"]))
        g = "" if tag == "default" else tag
        res[f"chi2_{B}_sfratio{g}"], res[f"ndata_{B}_sfratio{g}"] = x2, nd
    return res


def emulator(u, y):
    """The pipeline's emulator (quadratic mean + Matern-5/2 ARD + white noise), in any dimension."""
    from sklearn.gaussian_process import GaussianProcessRegressor
    from sklearn.gaussian_process.kernels import ConstantKernel, Matern, WhiteKernel
    d = u.shape[1]

    def qf(v):
        v = np.atleast_2d(v)
        return np.column_stack([np.ones(len(v))] + [v[:, i] for i in range(d)] + [v[:, i] * v[:, j] for i in range(d) for j in range(i, d)])

    ymax = y.max()
    beta, *_ = np.linalg.lstsq(qf(u), y - ymax, rcond=None)
    r = y - ymax - qf(u) @ beta
    kern = (ConstantKernel(np.var(r), (1e-3 * np.var(r) + 1e-6, 1e3 * np.var(r) + 1)) *
            Matern(length_scale=[0.3] * d, length_scale_bounds=(0.02, 10), nu=2.5) + WhiteKernel(100.0, (1e-2, 1e5)))
    gp = GaussianProcessRegressor(kern, normalize_y=False, n_restarts_optimizer=10, random_state=0).fit(u, r)
    return lambda v: qf(v) @ beta + gp.predict(np.atleast_2d(v)) + ymax


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--design", action="store_true")
    ap.add_argument("--stride", type=int, default=1)
    ap.add_argument("--offset", type=int, default=0)
    ap.add_argument("--merge", action="store_true")
    ap.add_argument("--check", action="store_true", help="frame round trip + one evaluation at the truth (timing, memory)")
    ap.add_argument("--jitter", action="store_true", help="T1: 41 runs at the best point, all 8 parameters perturbed")
    ap.add_argument("--posterior", action="store_true")
    args = ap.parse_args()
    if args.design:
        make_design()
        return
    RUNS.mkdir(parents=True, exist_ok=True)
    design = pd.read_csv(OUT / "design.csv")

    if args.merge:
        rows = []
        for i in design.idx:
            f = RUNS / f"point_{i:03d}.npz"
            if f.exists():
                s = np.load(f)
                rows.append(dict(idx=int(i), **{k: float(s[k]) for k in s.files if k.startswith(("chi2_", "ndata_"))}))
        ev = design.merge(pd.DataFrame(rows), on="idx", how="inner")
        ev.to_csv(OUT / "evals.csv", index=False)
        print(f"merged {len(ev)} points -> {OUT / 'evals.csv'}")
        return

    if args.posterior:
        import emcee
        import corner
        import matplotlib.pyplot as plt
        from common import set_style, savefig, ACCENT, BLUE_RAMP
        ev = pd.read_csv(OUT / "evals.csv")
        jit = pd.read_csv(OUT / "chi2_jitter.csv")
        u = to_unit(ev)
        names = [r"$|\Omega_b|$", r"$\phi_b$", r"$S$", "bar_frac", r"$R_0$ [kpc]", r"$U_\odot$", r"$V_\odot$", r"$W_\odot$"]
        tv = [TRUTH[k] if not k.startswith("ln") else 1.0 for k in PARS]
        rows = []
        set_style()
        for g, lab in (("", "default grid (0.3 kpc rings, 3 layers)"), ("_geo20_z2_dz2", "geometric 20 rings, |z| < 2")):
            col = f"chi2_{B}_sfratio{g}"
            j = jit[jit.grid == (g or "default")]
            T1 = float(np.std(j.chi2.values[1:] - j.chi2.values[0], ddof=1))
            y = -(ev[col].values - ev[col].min()) / (2 * T1)
            emu = emulator(u, y)
            best = u[np.argsort(-y)[:8]]
            s = emcee.EnsembleSampler(48, len(PARS), lambda q: -np.inf if np.any(q < 0) | np.any(q > 1) else float(emu(q)[0]))
            s.random_state = np.random.RandomState(2).get_state()
            p0 = np.clip(best[np.arange(48) % 8] + 1e-3 * np.random.default_rng(1).standard_normal((48, len(PARS))), 0, 1)
            s.run_mcmc(p0, 4000, progress=False)
            ch = from_unit(s.get_chain(discard=1500, thin=5, flat=True))
            ch[:, 2:4] = np.exp(ch[:, 2:4])
            np.save(OUT / f"chain{g or '_default'}.npy", ch)
            q = np.percentile(ch, [16, 50, 84], axis=0)
            bi = ev.loc[ev[col].idxmin()]
            r = dict(grid=g or "default", T1=T1, best_chi2=float(ev[col].min()), n_points=len(ev),
                     best_point={k: float(bi[k]) for k in PARS})
            for i, k in enumerate(["Omega_abs", "phi_b_deg", "S", "bar_frac", "R0", "U_sun", "V_sun", "W_sun"]):
                r[k] = dict(p16=float(q[0, i]), p50=float(q[1, i]), p84=float(q[2, i]), truth=float(tv[i]),
                            box=[float(np.exp(BOX[PARS[i]][0])), float(np.exp(BOX[PARS[i]][1]))] if PARS[i].startswith("ln") else list(BOX[PARS[i]]),
                            truth_inside_68=bool(q[0, i] <= tv[i] <= q[2, i]))
            rows.append(r)
            print(f"== {lab}: T1 {T1:.2f}, {len(ev)} points, best chi2 {ev[col].min():.1f}")
            for k in ["Omega_abs", "phi_b_deg", "S", "bar_frac", "R0", "U_sun", "V_sun", "W_sun"]:
                v = r[k]
                print(f"   {k:10s} {v['p50']:8.3f} ({v['p16']:.3f}-{v['p84']:.3f})  truth {v['truth']:.3f}  box {v['box'][0]:.2f}-{v['box'][1]:.2f}"
                      f"  {'inside' if v['truth_inside_68'] else 'OUTSIDE'} 68%")
            rng = [(np.exp(BOX[k][0]), np.exp(BOX[k][1])) if k.startswith("ln") else BOX[k] for k in PARS]
            fig = corner.corner(ch, labels=names, range=rng, truths=tv, truth_color=ACCENT, color=BLUE_RAMP[5],
                                quantiles=[0.16, 0.5, 0.84], show_titles=True, title_fmt=".2f", bins=25, smooth=1.0,
                                title_kwargs=dict(fontsize=9), label_kwargs=dict(fontsize=10))
            fig.suptitle(f"t = 7 mock: bar AND solar frame free (8 parameters), {len(ev)} libraries, T1 = {T1:.1f}, {lab}; "
                         f"orange = truth", fontsize=11, y=1.01)
            savefig(fig, f"solar_frame_feasibility_t7_corner{g or '_default_grid'}")
            plt.close(fig)
        json.dump(rows, open(OUT / "posterior_summary.json", "w"), indent=1)
        return

    O = Observed()
    if args.check:
        observe.FRAME = dict(galcen_distance=8.122, z_sun=Z_SUN, galcen_v_sun=(12.9, 245.6, 7.78))
        o = O.obs
        st = np.column_stack(observe.to_galactocentric(o["l"], o["b"], o["d"], o["pml"], o["pmb"], o["vlos"]))
        print(f"frame round trip with the true frame: max |recomputed - stored| position {np.abs(st[:, :3] - O.stored[:, :3]).max():.2e} kpc, "
              f"velocity {np.abs(st[:, 3:] - O.stored[:, 3:]).max():.2e} km/s")
        for lab, p in (("truth", TRUTH), ("truth bar, R0 8.4 & V_sun 235", dict(TRUTH, R0=8.4, V_sun=235.0))):
            t0 = time.time()
            r = evaluate(O, p)
            print(f"{lab}: " + ", ".join(f"{k.split('sfratio')[-1] or 'default'} chi2 {v:.1f}" for k, v in r.items() if k.startswith("chi2_"))
                  + f"  ({time.time() - t0:.0f} s, peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**30:.2f} GB)", flush=True)
        return

    if args.jitter:
        ev = pd.read_csv(OUT / "evals.csv")
        col = f"chi2_{B}_sfratio_geo20_z2_dz2"
        best = ev.loc[ev[col].idxmin()]
        rng = np.random.default_rng(2123)
        pts = []
        for r in range(41):                       # the perturbations are drawn in run order, whatever the worker split
            p = {k: float(best[k]) for k in PARS}
            if r:
                for k in PARS:
                    p[k] += JITTER[k] * rng.standard_normal()
            pts.append(p)
        for r in range(41):
            f = RUNS / f"jitter_{r:02d}.npz"
            if r % args.stride != args.offset % args.stride or f.exists() or not claim(str(f.with_suffix(".lock"))):
                continue
            np.savez(f, idx=int(best.idx), **evaluate(O, pts[r]))
            print(f"  jitter run {r} done", flush=True)
        if not all((RUNS / f"jitter_{r:02d}.npz").exists() for r in range(41)):
            print("jitter: this worker is done; merge once all 41 runs exist (--jitter with --stride 1)")
            return
        rows = []
        for r in range(41):
            s_ = np.load(RUNS / f"jitter_{r:02d}.npz")
            for g in ("", "_geo20_z2_dz2"):
                rows.append(dict(grid=g or "default", run=r, chi2=float(s_[f"chi2_{B}_sfratio{g}"]), ndata=float(s_[f"ndata_{B}_sfratio{g}"])))
        df = pd.DataFrame(rows)
        df.to_csv(OUT / "chi2_jitter.csv", index=False)
        for g, t in df.groupby("grid"):
            print(f"T1 {g}: point idx {int(best.idx)}, chi2 {t.chi2.iloc[0]:.1f}, T1 {np.std(t.chi2.values[1:] - t.chi2.iloc[0], ddof=1):.2f}")
        return

    todo = [int(i) for i in design.idx if int(i) % args.stride == args.offset % args.stride]
    t0, done = time.time(), 0
    for i in todo:
        out = RUNS / f"point_{i:03d}.npz"
        if out.exists() or not claim(str(out.with_suffix(".lock"))):
            continue
        p = design.set_index("idx").loc[i].to_dict()
        res = evaluate(O, p, save=RUNS / f"traj_{i:03d}.npy")
        np.savez(out, **res)
        done += 1
        if done % 5 == 0 or done == 1:
            print(f"  [{done}/{len(todo)}] idx {i} ({(time.time() - t0) / 60:.1f} min; peak RSS "
                  f"{resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**30:.2f} GB)", flush=True)
    print(f"done: {done} points in {(time.time() - t0) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
