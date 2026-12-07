"""Overnight 2026-12-07 (user): a bigger Hunter+24 library for the DR4 Miras with the 4 bar parameters, phi_b extended to 15-30 deg,
1024 points -- plus a free CIRCULAR-SPEED SCALE as a nuisance ("add a free circular-speed scaling as a nuisance parameter ... if that
doesn't work out, we can always remove that dimension by taking A = 1").

Parameters (5): |Omega_b| 15-45, phi_b 15-30, ln S (S 0.5-1.8), ln bar_frac (0.25-1.5) -- the DR4 box with phi_b widened -- and
vc_scale 0.85-1.15: the whole trial potential multiplied by vc_scale^2 (AGAMA scale modifier [q, 1]), so v_c -> vc_scale v_c (checked:
v_c ratio exact; A2/A0 of the density unchanged). 1024 scrambled Sobol points (seed 8101). vc_scale = 1 is inside the box, so the
4-parameter answer is the posterior conditioned on vc_scale = 1 (emulator slice).
Data: the log P <= 2.6 Miras (34,990), solar frame FIXED at the project default (the stored 6D of gaia_dr4_mira_lmcw0686_observed_R8.hdf5,
R0 8.122, as the 832-point DR4 libraries and the current final posterior), data fitted once per grid (300 bootstraps).
Per point: all 41,107 stars integrated by the dense pass (1001 snapshots; 50 Myr trajectory saved; freq_NNNN.npz with the 20 orbit
columns incl. r_peri -- integrate_orbit_frequencies.COLS); PLAIN library sfratio K = 10; on geometric 20 rings and 0.3 kpc rings (one
|z| < 2 layer): chi2 of scheme B AND of scheme B without <v_phi> m0 (user, 2026-12-07), and the library coefficients (so any metric can
be re-scored without integration).
Modes: --design | --check | (workers) --stride N --offset k | --merge | --jitter [--stride/--offset] | --posterior [--sym]
       --sym (with --stride/--offset): re-score every point with the four-fold SYMMETRISED library (rescore_symmetrized.library_fit,
       sym=True), saving sym_NNNN.npz; --sym-jitter: the same for the 41 jitter trajectories (T1 of the symmetrised chi2).
Results: results/<RUN>/, bulky files ~/mira_dr4_runs/<RUN>/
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
import agama
from scipy.stats import qmc

from common import ROOT, MOCK_DIR, RESULTS_DIR, BAR_ANGLE_DEG
import steady_state_likelihood as ssl
import test1_nbody_qmc_focused_fourier_stars as fs
import test1_nbody_qmc as old
from test2b_qmc_distance_error_run import claim
from rescore_symmetrized import library_fit, rotation
from rescore_empirical_selection import data_lbdR
from integrate_orbit_frequencies import dense_pass, COLS as FREQ_COLS

RUN = "gaia_dr4_mira_lmcw0686_hunter24_bar4_vc_phib15to30"
OUT = RESULTS_DIR / RUN
RUNS = Path(os.environ.get("MIRA_DR4_RUNS", Path.home() / "mira_dr4_runs")) / RUN
MOCK = MOCK_DIR / "gaia_dr4_mira_lmcw0686_observed_R8.hdf5"
MASK = ROOT / "results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8__logp_le_2p6.npy"
GALAXY = "mw"
PARS = ["Omega_abs", "phi_b_deg", "lnS", "lnf", "vc_scale"]
BOX = {"Omega_abs": (15.0, 45.0), "phi_b_deg": (15.0, 30.0), "lnS": (np.log(0.5), np.log(1.8)), "lnf": (np.log(0.25), np.log(1.5)),
       "vc_scale": (0.85, 1.15)}
GRIDS = {"_geo20_z2_dz2": (0.3, 2.0, 2.0, "geo20"), "_r0.3_z2_dz2": (0.3, 2.0, 2.0, None)}
SCHEMES = {"B": {0: fs.NO_M0, 1: fs.ALL, 3: fs.NO_M0, 4: fs.NO_M0},             # fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024
           "noM0": {0: fs.NO_M0, 1: fs.NO_M0, 3: fs.NO_M0, 4: fs.NO_M0}}       # the same without <v_phi> m0
JITTER = {"Omega_abs": 0.25, "phi_b_deg": 0.15, "lnS": 0.007, "lnf": 0.007, "vc_scale": 0.001}
N_DESIGN, SEED = 1024, 8101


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
    json.dump(dict(box={k: list(map(float, v)) for k, v in BOX.items()}, n=N_DESIGN, seed=SEED, mock=MOCK.name, galaxy=GALAXY,
                   frame="fixed: stored 6D (project default, R0 8.122)", keep_mask=str(MASK.relative_to(ROOT)), grids=GRIDS,
                   schemes={k: {str(f): t for f, t in v.items()} for k, v in SCHEMES.items()}, freq_cols=FREQ_COLS,
                   vc_scale="whole potential x vc_scale^2 (agama scale modifier)"), open(OUT / "design_meta.json", "w"), indent=1)
    print(f"design: {N_DESIGN} points -> {OUT / 'design.csv'}")


class Data:
    def __init__(self):
        with h5py.File(MOCK, "r") as f:
            self.stars = np.column_stack([f[c][:] for c in ("x", "y", "z", "vx", "vy", "vz")]).astype(np.float64)
            self.sigma_dm = float(f.attrs["sigma_DM"])
        self.keep = np.load(MASK)
        w = self.stars[self.keep]
        self.dat = tuple(np.asarray(a)[self.keep] for a in data_lbdR(MOCK))
        boot = np.random.default_rng(fs.SEED).multinomial(len(w), np.full(len(w), 1 / len(w)), size=fs.N_BOOT).astype(float)
        self.data, self.grids = {}, {}
        for tag, ga in GRIDS.items():
            fs.set_grid(*ga)
            cd0, cov0, _, ok = fs.data_fit(w, BAR_ANGLE_DEG, boot)
            self.data[tag] = dict(cd0f=cd0.reshape(fs.NB, -1), cov0=cov0, ok=ok, nb=fs.NB, gargs=ga, n_ring=fs.N_RING_DEFAULT)
            self.grids[tag] = (ga, ok)
        fs.set_grid()


def chi2_schemes(cl, D, phi_deg):
    """chi2 and N_data of each SCHEMES entry (rings inside 6 kpc, joint covariance, Hartlap), data rotated to the trial frame -- as
    rescore_symmetrized.score for scheme B."""
    T = rotation(phi_deg - BAR_ANGLE_DEG)
    cd = (D["cd0f"] @ T.T).reshape(D["nb"], 6, -1)
    cov = np.einsum("ij,bjk,lk->bil", T, D["cov0"], T)
    valid = D["ok"] & np.all(np.isfinite(cd), axis=(1, 2)) & np.all(np.isfinite(cl), axis=(1, 2))
    nl = len(np.arange(0.0, D["gargs"][1] + 1e-9, D["gargs"][2])) - 1
    out = {}
    for name, spec in SCHEMES.items():
        idx = [f * fs.NK + k for f, t in spec.items() for k in t]
        h = (fs.N_BOOT - len(idx) - 2) / (fs.N_BOOT - 1)
        chi, nd = 0.0, 0
        for r in range(D["n_ring"]):
            for zl in range(nl):
                i = r * nl + zl
                if not valid[i]:
                    continue
                d = (cd[i] - cl[i]).reshape(-1)
                chi += h * float(d[idx] @ np.linalg.solve(cov[i][np.ix_(idx, idx)], d[idx]))
                nd += len(idx)
        out[name] = (chi, nd)
    return out


def potential(p):
    ssl.ACCURACY = old.ACCURACY
    pot = ssl.bar_aligned_potential(float(np.exp(p["lnf"])), float(np.exp(p["lnS"])), GALAXY)
    return agama.Potential(potential=pot, scale=[float(p["vc_scale"]) ** 2, 1.0])


def score_traj(Dd, traj, p, sym):
    cls = library_fit(np.ascontiguousarray(traj[Dd.keep]), float(p["phi_b_deg"]), Dd.sigma_dm, Dd.dat, Dd.grids, sym=sym)
    res = {}
    for tag, cl in cls.items():
        for name, (x2, nd) in chi2_schemes(cl, Dd.data[tag], float(p["phi_b_deg"])).items():
            res[f"chi2_{name}{tag}"], res[f"ndata_{name}{tag}"] = x2, nd
        res[f"coef{tag}"] = np.asarray(cl, dtype=np.float32)
    return res


def evaluate(Dd, p, save_stem=None):
    agama.setUnits(mass=1, length=1, velocity=1)
    traj, tab = dense_pass(potential(p), ssl.rotate_z(Dd.stars, np.radians(p["phi_b_deg"])), abs(p["Omega_abs"]), n_snap=1001, thin_to=21)
    if save_stem is not None:
        np.save(f"{save_stem[0]}", traj)
        np.savez(f"{save_stem[1]}", table=tab, cols=np.array(FREQ_COLS), params=np.array([p[k] for k in PARS]))
    return score_traj(Dd, traj, p, sym=False)


def posterior(sym):
    import emcee
    import matplotlib.pyplot as plt
    from solar_frame_feasibility_t7 import emulator
    import stacked_orbit_bar_by_mode as so
    from stationarity_reward_test import a2_weighted, SEL
    from scipy.interpolate import RegularGridInterpolator
    from common import set_style, savefig
    from corner_multi import corner_side_by_side
    set_style()
    sfx = "_sym" if sym else ""
    ev = pd.read_csv(OUT / f"evals{sfx}.csv")
    jit = pd.read_csv(OUT / f"chi2_jitter{sfx}.csv")
    u = to_unit(ev)
    # potential-bar prior: A2 of the potential's baryons (mass scaling leaves A2/A0 unchanged) over A2 of the Miras at phi_b
    F = np.linspace(0.25, 1.5, 14)
    Sg = np.linspace(0.5, 1.8, 12)
    T = np.array([[float(np.mean(so.model_a2(so.baryons(GALAXY, f, s), so.files_bar_angle_deg(GALAXY))[SEL])) for s in Sg] for f in F])
    a2pot = RegularGridInterpolator((F, Sg), T)
    Dd = Data()
    w = Dd.stars[Dd.keep]
    phig = np.linspace(15, 30, 61)
    a2m = np.array([np.nanmean(a2_weighted(*(lambda s: (s[:, 0], s[:, 1]))(ssl.rotate_z(w, np.radians(ph))[np.abs(w[:, 2]) < so.ZMAX]),
                                           np.ones(int((np.abs(w[:, 2]) < so.ZMAX).sum())))[SEL]) for ph in phig])

    def potbar_ok(q):
        p = from_unit(np.atleast_2d(q))
        fS = np.column_stack([np.clip(np.exp(p[:, 3]), F[0], F[-1]), np.clip(np.exp(p[:, 2]), Sg[0], Sg[-1])])   # exp(ln edge) can overshoot
        r = a2pot(fS) / np.interp(p[:, 1], phig, a2m)
        return (r >= 0.7) & (r <= 1.3)

    SLUG = {"vc free": "vc_scale_free", "vc free + potential-bar prior": "vc_scale_free_with_potential_bar_prior",
            "vc = 1": "vc_scale_fixed_at_1", "vc = 1 + potential-bar prior": "vc_scale_fixed_at_1_with_potential_bar_prior"}
    rows, figs = [], {}
    for g in ("_r0.3_z2_dz2", "_geo20_z2_dz2"):
        for scheme in ("B", "noM0"):
            col = f"chi2_{scheme}{g}"
            j = jit[(jit.grid == g) & (jit.scheme == scheme)]
            T1 = float(np.std(j.chi2.values[1:] - j.chi2.values[0], ddof=1))
            y = -(ev[col].values - ev[col].min()) / (2 * T1)
            emu = emulator(u, y)
            variants = [("vc free", None, False)]
            if g == "_r0.3_z2_dz2":
                variants += [("vc free + potential-bar prior", potbar_ok, False), ("vc = 1", None, True), ("vc = 1 + potential-bar prior", potbar_ok, True)]
            for vlab, prior, fix in variants:
                nd = 4 if fix else 5
                uf = (1.0 - BOX["vc_scale"][0]) / (BOX["vc_scale"][1] - BOX["vc_scale"][0])

                def full(Q):
                    Q = np.atleast_2d(Q)
                    return np.column_stack([Q, np.full(len(Q), uf)]) if fix else Q

                def lp(Q):
                    Qf = full(Q)
                    out = np.asarray(emu(Qf), dtype=float).ravel()
                    bad = np.any(Qf < 0, axis=1) | np.any(Qf > 1, axis=1)
                    if prior is not None:
                        bad |= ~prior(np.clip(Qf, 0, 1))
                    out[bad] = -np.inf
                    return out

                start = u[np.argsort(-y)][:, :nd]
                start = start[np.isfinite(lp(start))][:8]
                smp = emcee.EnsembleSampler(48, nd, lp, vectorize=True)
                smp.random_state = np.random.RandomState(2).get_state()
                p0 = np.clip(start[np.arange(48) % len(start)] + 1e-3 * np.random.default_rng(1).standard_normal((48, nd)), 0, 1)
                p0 = np.array([q if np.isfinite(lp(q)[0]) else start[0] for q in p0])
                smp.run_mcmc(p0, 4000, progress=False)
                ch = from_unit(full(smp.get_chain(discard=1500, thin=5, flat=True)))
                ch[:, 2:4] = np.exp(ch[:, 2:4])
                tag = f"{g}_{scheme}_{SLUG[vlab]}"
                np.save(OUT / f"chain{sfx}{tag}.npy", ch)
                q = np.percentile(ch, [16, 50, 84], axis=0)
                r = dict(grid=g, scheme=scheme, variant=vlab, library="symmetrised" if sym else "plain", T1=T1, n=len(ev),
                         slow_share=float(np.mean(ch[:, 0] < 30)), weak_share=float(np.mean(ch[:, 3] < 0.7)))
                for i, k in enumerate(["Omega_abs", "phi_b_deg", "S", "bar_frac", "vc_scale"]):
                    r[k] = [float(q[0, i]), float(q[1, i]), float(q[2, i])]
                rows.append(r)
                print(f"{'sym' if sym else 'plain'} {g} {scheme:4s} {vlab:30s} T1 {T1:5.2f}: " +
                      " | ".join(f"{k} {r[k][1]:.2f} ({r[k][0]:.2f}-{r[k][2]:.2f})" for k in ["Omega_abs", "phi_b_deg", "S", "bar_frac", "vc_scale"]) +
                      f" | Omega<30 {r['slow_share']:.2f}, f<0.7 {r['weak_share']:.2f}", flush=True)
                if g == "_r0.3_z2_dz2":
                    figs.setdefault(vlab, []).append((f"{'scheme B' if scheme == 'B' else 'WITHOUT <v_φ> m0'}, T1 {T1:.1f}", ch))
    json.dump(rows, open(OUT / f"posterior_summary{sfx}.json", "w"), indent=1)
    names = [r"$|\Omega_b|$", r"$\phi_b$", r"$S$", "bar_frac", r"$v_c$ scale"]
    for vlab, chains in figs.items():
        name = f"dr4_mira_hunter24_bar4_vc_{'symmetrised' if sym else 'plain'}_library_corner_regular_grid_{SLUG[vlab]}"
        corner_side_by_side(chains, names, f"Gaia DR4 Miras, log P ≤ 2.6, Hunter+24, frame fixed, φ_b 15–30, {len(ev)} libraries "
                            f"({'symmetrised' if sym else 'plain'} library), regular grid — {vlab}", name)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ("design", "check", "merge", "jitter", "posterior", "sym", "sym_jitter"):
        ap.add_argument(f"--{k.replace('_', '-')}", action="store_true")
    ap.add_argument("--stride", type=int, default=1)
    ap.add_argument("--offset", type=int, default=0)
    a = ap.parse_args()
    if a.design:
        make_design()
        return
    RUNS.mkdir(parents=True, exist_ok=True)
    if a.posterior:
        posterior(sym=a.sym)
        return
    design = pd.read_csv(OUT / "design.csv")
    if a.merge:
        for sfx, pre in (("", "point"), ("_sym", "sym")):
            rows = []
            for i in design.idx:
                f = RUNS / f"{pre}_{i:04d}.npz"
                if f.exists():
                    s = np.load(f)
                    rows.append(dict(idx=int(i), **{k: float(s[k]) for k in s.files if k.startswith(("chi2_", "ndata_"))}))
            if rows:
                ev = design.merge(pd.DataFrame(rows), on="idx", how="inner")
                ev.to_csv(OUT / f"evals{sfx}.csv", index=False)
                print(f"merged {len(ev)} points -> evals{sfx}.csv; N_data: " + ", ".join(f"{c.replace('ndata_', '')} {ev[c].unique().tolist()}"
                                                                                         for c in ev.columns if c.startswith("ndata_")))
        return
    Dd = Data()
    if a.check:
        p = dict(Omega_abs=33.0, phi_b_deg=23.0, lnS=np.log(1.2), lnf=0.0, vc_scale=1.0)
        t0 = time.time()
        r = evaluate(Dd, p, save_stem=(RUNS / "check_traj.npy", RUNS / "check_freq.npz"))
        from rescore_symmetrized import score
        for tag in GRIDS:
            x2, nd = score(r[f"coef{tag}"].astype(float), Dd.data[tag], p["phi_b_deg"])
            print(f"check {tag}: scheme B {r[f'chi2_B{tag}']:.3f} (pipeline score() {x2:.3f}, N {nd}) | without <v_phi> m0 {r[f'chi2_noM0{tag}']:.3f} "
                  f"(N {r[f'ndata_noM0{tag}']})")
        p2 = dict(p, vc_scale=1.05)
        r2 = evaluate(Dd, p2)
        print(f"check vc_scale 1.05: chi2 B r0.3 {r2['chi2_B_r0.3_z2_dz2']:.1f}, noM0 {r2['chi2_noM0_r0.3_z2_dz2']:.1f} | "
              f"{(time.time() - t0) / 2:.0f} s per point, peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**30:.2f} GB")
        return
    if a.jitter or a.sym_jitter:
        sfx = "_sym" if a.sym_jitter else ""
        ev = pd.read_csv(OUT / "evals.csv")
        best = ev.loc[ev["chi2_B_r0.3_z2_dz2"].idxmin()]
        rng = np.random.default_rng(2123)
        pts = []
        for rr in range(41):
            p = {k: float(best[k]) for k in PARS}
            if rr:
                for k in PARS:
                    p[k] += JITTER[k] * rng.standard_normal()
            pts.append(p)
        for rr in range(41):
            f = RUNS / f"jitter{sfx}_{rr:02d}.npz"
            if rr % a.stride != a.offset % a.stride or f.exists() or not claim(str(f.with_suffix(".lock"))):
                continue
            tpath = RUNS / f"jitter_traj_{rr:02d}.npy"
            if a.sym_jitter:
                res = score_traj(Dd, np.load(tpath), pts[rr], sym=True)
            else:
                agama.setUnits(mass=1, length=1, velocity=1)
                traj, _ = dense_pass(potential(pts[rr]), ssl.rotate_z(Dd.stars, np.radians(pts[rr]["phi_b_deg"])), abs(pts[rr]["Omega_abs"]),
                                     n_snap=1001, thin_to=21)
                np.save(tpath, traj)
                res = score_traj(Dd, traj, pts[rr], sym=False)
            np.savez(f, idx=int(best.idx), **res)
            print(f"  jitter{sfx} run {rr} done", flush=True)
        if not all((RUNS / f"jitter{sfx}_{rr:02d}.npz").exists() for rr in range(41)):
            print("jitter: this worker is done; merge once all 41 runs exist")
            return
        rows = []
        for rr in range(41):
            s = np.load(RUNS / f"jitter{sfx}_{rr:02d}.npz")
            for g in GRIDS:
                for sc in SCHEMES:
                    rows.append(dict(grid=g, scheme=sc, run=rr, chi2=float(s[f"chi2_{sc}{g}"])))
        df = pd.DataFrame(rows)
        df.to_csv(OUT / f"chi2_jitter{sfx}.csv", index=False)
        for (g, sc), t in df.groupby(["grid", "scheme"]):
            print(f"T1{sfx} {g} {sc}: point idx {int(best.idx)}, chi2 {t.chi2.iloc[0]:.1f}, T1 {np.std(t.chi2.values[1:] - t.chi2.iloc[0], ddof=1):.2f}")
        return
    todo = [int(i) for i in design.idx if int(i) % a.stride == a.offset % a.stride]
    t0, done = time.time(), 0
    for i in todo:
        p = design.set_index("idx").loc[i].to_dict()
        if a.sym:
            out = RUNS / f"sym_{i:04d}.npz"
            if out.exists() or not claim(str(out.with_suffix(".lock"))):
                continue
            np.savez(out, **score_traj(Dd, np.load(RUNS / f"traj_{i:04d}.npy"), p, sym=True))
        else:
            out = RUNS / f"point_{i:04d}.npz"
            if out.exists() or not claim(str(out.with_suffix(".lock"))):
                continue
            np.savez(out, **evaluate(Dd, p, save_stem=(RUNS / f"traj_{i:04d}.npy", RUNS / f"freq_{i:04d}.npz")))
        done += 1
        if done % 5 == 0 or done == 1:
            print(f"  [{done}/{len(todo)}] idx {i} ({(time.time() - t0) / 60:.1f} min; peak RSS "
                  f"{resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**30:.2f} GB)", flush=True)
    print(f"done: {done} points in {(time.time() - t0) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
