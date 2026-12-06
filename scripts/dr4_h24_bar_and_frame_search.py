"""Gaia DR4 Miras in the Hunter+24 family with the bar AND the solar frame free (8 parameters), and the orbits' frequencies,
apo- and pericentres recorded (user, 2026-12-05: "redo the orbital integration overnight with Hunter+24 only, record the
orbital frequencies and r_apo, r_peri and z_max so we can calculate the bar dynamical length later, and expand the grid to
include R0 and UVW to constrain them all simultaneously").

Parameters: |Omega_b|, phi_b, S, bar_frac (the DR4 832-point box: 15-45, 20-30, 0.5-1.8, 0.25-1.5) and the solar frame
R0 7.6-8.6 kpc, (U, V, W)_sun 0-25, 225-265, 0-15 km/s -- the Sun's total Galactocentric velocity, AGAMA's galcen_v_sun
(V includes the circular speed); z_sun stays 20.8 pc. Design: 1024 scrambled Sobol points (seed 6101).
Per point (as solar_frame_feasibility_t7.py, which recovered R0 to +-0.13 kpc on the t = 7 mock):
  1. observe.FRAME <- the trial frame (AGAMA getGalactocentricFromGalactic / getGalacticFromGalactocentric); the DR4
     observables (l, b, d, pm, v_los) are converted to Galactocentric phase space in that frame;
  2. the data of the log P <= 2.6 sample (34,990) fitted at 27 deg with 300 bootstraps on geo20 and 0.3 kpc rings, one
     |z| < 2 layer;
  3. ALL 41,107 stars integrated for 1 Gyr in the trial Hunter+24 potential (stars rotated by +phi_b, frame at -|Omega_b|)
     by the dense pass (integrate_orbit_frequencies.dense_pass, 1001 snapshots): saved trajectory at 50 Myr (21 snapshots;
     bitwise the same as the pipeline's coarse integration) and the per-orbit table freq_NNN.npz with 20 columns -- bar-frame
     frequencies Omega_x, y, z, R and the four _withv versions plus Omega_phi, r_apo, R_apo, R_apo_mean, n_apo, x_max,
     y_max, z_max, R_ini, r_peri, R_peri, R_peri_mean;
  4. library of the log P <= 2.6 stars, sfratio K = 10 observed from the trial Sun, scheme B chi2 on both grids (plain
     library; the symmetrised re-score and the stationarity term can follow from the saved trajectories).
Modes: --design | --check | (workers) --stride N --offset k | --merge | --jitter [--stride/--offset] | --posterior
Results: results/gaia_dr4_mira_lmcw0686_hunter24_frame8/; bulky files ~/mira_dr4_runs/gaia_dr4_mira_lmcw0686_hunter24_frame8/
Family switch (2026-12-06 night): DR4_FRAME8_FAMILY=sormani22 runs the same 8-parameter space in Sormani+22 with phi_b 15-30
(run gaia_dr4_mira_lmcw0686_sormani22_frame8_phib15to30, chain run_dr4_s22_bar_and_frame.sh); default hunter24.
Caveat (as on t = 7): the data vector moves with the trial frame (stars change rings); check N_data per grid.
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

from common import ROOT, MOCK_DIR, RESULTS_DIR, BAR_ANGLE_DEG
import observe
import steady_state_likelihood as ssl
import test1_nbody_qmc_focused_fourier_stars as fs
import test1_nbody_qmc as old
from test2b_qmc_distance_error_run import claim
from rescore_symmetrized import library_fit, score
from integrate_orbit_frequencies import dense_pass, COLS as FREQ_COLS
from solar_frame_feasibility_t7 import emulator

# Family switch (2026-12-06 night, user: "redo the Sormani+22 library with the same 8-D space as Hunter+24 ... expand the
# phi_bar prior from 20-30 to 15-30"): environment variable DR4_FRAME8_FAMILY, default hunter24 (every existing importer
# unchanged). Same Sobol seed, so the unit-cube design is identical; only the phi_b box differs.
FAMILIES = {"hunter24": dict(run="gaia_dr4_mira_lmcw0686_hunter24_frame8", galaxy="mw", label="Hunter+24", phi_box=(20.0, 30.0)),
            "sormani22": dict(run="gaia_dr4_mira_lmcw0686_sormani22_frame8_phib15to30", galaxy="sormani22", label="Sormani+22",
                              phi_box=(15.0, 30.0))}
FAMILY = os.environ.get("DR4_FRAME8_FAMILY", "hunter24")
FAM = FAMILIES[FAMILY]
RUN = FAM["run"]
OUT = RESULTS_DIR / RUN
RUNS = Path(os.environ.get("MIRA_DR4_RUNS", Path.home() / "mira_dr4_runs")) / RUN
MOCK = MOCK_DIR / "gaia_dr4_mira_lmcw0686_observed_R8.hdf5"
MASK = ROOT / "results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8__logp_le_2p6.npy"
GALAXY = FAM["galaxy"]
B = "fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024"
Z_SUN = 0.0208
PARS = ["Omega_abs", "phi_b_deg", "lnS", "lnf", "R0", "U_sun", "V_sun", "W_sun"]
BOX = {"Omega_abs": (15.0, 45.0), "phi_b_deg": FAM["phi_box"], "lnS": (np.log(0.5), np.log(1.8)), "lnf": (np.log(0.25), np.log(1.5)),
       "R0": (7.6, 8.6), "U_sun": (0.0, 25.0), "V_sun": (225.0, 265.0), "W_sun": (0.0, 15.0)}
GRIDS = [(0.3, 2.0, 2.0, "geo20"), (0.3, 2.0, 2.0, None)]
JITTER = {"Omega_abs": 0.25, "phi_b_deg": 0.15, "lnS": 0.007, "lnf": 0.007, "R0": 0.005, "U_sun": 0.1, "V_sun": 0.1, "W_sun": 0.1}
N_DESIGN, SEED = 1024, 6101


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
    json.dump(dict(box={k: list(map(float, v)) for k, v in BOX.items()}, n=N_DESIGN, seed=SEED, z_sun=Z_SUN, mock=MOCK.name,
                   galaxy=GALAXY, keep_mask=str(MASK.relative_to(ROOT)), grids=[list(g) for g in GRIDS], freq_cols=FREQ_COLS),
              open(OUT / "design_meta.json", "w"), indent=1)
    print(f"design: {N_DESIGN} points -> {OUT / 'design.csv'}")


class Observed:
    def __init__(self):
        with h5py.File(MOCK, "r") as f:
            self.obs = {k: f[k][:].astype(np.float64) for k in ("l", "b", "d", "pml", "pmb", "vlos")}
            self.sigma_dm = float(f.attrs["sigma_DM"])
        self.keep = np.load(MASK)
        n = int(self.keep.sum())
        self.boot = np.random.default_rng(fs.SEED).multinomial(n, np.full(n, 1 / n), size=fs.N_BOOT).astype(float)

    def frame(self, R0, U, V, W):
        observe.FRAME = dict(galcen_distance=float(R0), z_sun=Z_SUN, galcen_v_sun=(float(U), float(V), float(W)))
        o = self.obs
        stars = np.column_stack(observe.to_galactocentric(o["l"], o["b"], o["d"], o["pml"], o["pmb"], o["vlos"]))
        k = self.keep
        dat = (o["l"][k], o["b"][k], o["d"][k], np.hypot(stars[k, 0], stars[k, 1]))
        data, grids = {}, {}
        for ga in GRIDS:
            tag = fs.set_grid(*ga) or "default"
            cd0, cov0, _, ok = fs.data_fit(stars[k], BAR_ANGLE_DEG, self.boot)
            data[tag] = dict(cd0f=cd0.reshape(fs.NB, -1), cov0=cov0, ok=ok, nb=fs.NB, gargs=ga)
            grids[tag] = (ga, ok)
        fs.set_grid()
        return stars, dat, data, grids


def evaluate(O, p, save_stem=None):
    stars, dat, data, grids = O.frame(p["R0"], p["U_sun"], p["V_sun"], p["W_sun"])
    ssl.ACCURACY = old.ACCURACY
    pot = ssl.bar_aligned_potential(float(np.exp(p["lnf"])), float(np.exp(p["lnS"])), GALAXY)
    traj, tab = dense_pass(pot, ssl.rotate_z(stars, np.radians(p["phi_b_deg"])), abs(p["Omega_abs"]), n_snap=1001, thin_to=21)
    if save_stem is not None:
        np.save(f"{save_stem[0]}", traj)
        np.savez(f"{save_stem[1]}", table=tab, cols=np.array(FREQ_COLS), params=np.array([p[k] for k in PARS]))
    cls = library_fit(np.ascontiguousarray(traj[O.keep]), float(p["phi_b_deg"]), O.sigma_dm, dat, grids, sym=False)
    res = {}
    for tag, cl in cls.items():
        res[f"chi2_{B}_sfratio{tag}"], res[f"ndata_{B}_sfratio{tag}"] = score(cl, data[tag], float(p["phi_b_deg"]))
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--design", action="store_true")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--stride", type=int, default=1)
    ap.add_argument("--offset", type=int, default=0)
    ap.add_argument("--merge", action="store_true")
    ap.add_argument("--jitter", action="store_true")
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
            f = RUNS / f"point_{i:04d}.npz"
            if f.exists():
                s = np.load(f)
                rows.append(dict(idx=int(i), **{k: float(s[k]) for k in s.files if k.startswith(("chi2_", "ndata_"))}))
        ev = design.merge(pd.DataFrame(rows), on="idx", how="inner")
        ev.to_csv(OUT / "evals.csv", index=False)
        for c in [c for c in ev.columns if c.startswith("ndata_")]:
            print(f"{c.split('sfratio')[-1]}: N_data values {ev[c].value_counts().to_dict()}")
        print(f"merged {len(ev)} points -> {OUT / 'evals.csv'}")
        return

    if args.posterior:
        import emcee
        import corner
        import matplotlib.pyplot as plt
        from common import set_style, savefig, BLUE_RAMP
        set_style()
        ev = pd.read_csv(OUT / "evals.csv")
        jit = pd.read_csv(OUT / "chi2_jitter.csv")
        u = to_unit(ev)
        names = [r"$|\Omega_b|$", r"$\phi_b$", r"$S$", "bar_frac", r"$R_0$ [kpc]", r"$U_\odot$", r"$V_\odot$", r"$W_\odot$"]
        rows = []
        for g, lab in (("_geo20_z2_dz2", "geometric 20 rings, |z| < 2"), ("_r0.3_z2_dz2", "0.3 kpc rings, |z| < 2")):
            col = f"chi2_{B}_sfratio{g}"
            j = jit[jit.grid == g]
            T1 = float(np.std(j.chi2.values[1:] - j.chi2.values[0], ddof=1))
            y = -(ev[col].values - ev[col].min()) / (2 * T1)
            emu = emulator(u, y)
            best = u[np.argsort(-y)[:8]]
            smp = emcee.EnsembleSampler(48, len(PARS), lambda q: -np.inf if np.any(q < 0) | np.any(q > 1) else float(emu(q)[0]))
            smp.random_state = np.random.RandomState(2).get_state()
            smp.run_mcmc(np.clip(best[np.arange(48) % 8] + 1e-3 * np.random.default_rng(1).standard_normal((48, len(PARS))), 0, 1), 4000, progress=False)
            ch = from_unit(smp.get_chain(discard=1500, thin=5, flat=True))
            ch[:, 2:4] = np.exp(ch[:, 2:4])
            np.save(OUT / f"chain{g}.npy", ch)
            q = np.percentile(ch, [16, 50, 84], axis=0)
            r = dict(grid=g, T1=T1, n_points=len(ev), best_chi2=float(ev[col].min()))
            for i, k in enumerate(["Omega_abs", "phi_b_deg", "S", "bar_frac", "R0", "U_sun", "V_sun", "W_sun"]):
                r[k] = [float(q[0, i]), float(q[1, i]), float(q[2, i])]
            rows.append(r)
            print(f"== {lab}: T1 {T1:.2f}, {len(ev)} points, best chi2 {ev[col].min():.1f}")
            for k in ["Omega_abs", "phi_b_deg", "S", "bar_frac", "R0", "U_sun", "V_sun", "W_sun"]:
                print(f"   {k:10s} {r[k][1]:8.3f} ({r[k][0]:.3f}-{r[k][2]:.3f})")
            rng = [(np.exp(BOX[k][0]), np.exp(BOX[k][1])) if k.startswith("ln") else BOX[k] for k in PARS]
            fig = plt.figure(figsize=(17, 17))
            corner.corner(ch, fig=fig, labels=names, range=rng, color=BLUE_RAMP[5], quantiles=[0.16, 0.5, 0.84], show_titles=True,
                          title_fmt=".2f", bins=25, smooth=1.0, plot_datapoints=False, fill_contours=True, levels=(0.393, 0.865),
                          title_kwargs=dict(fontsize=9), label_kwargs=dict(fontsize=10))
            fig.text(0.55, 0.97, f"Gaia DR4 Miras, log P ≤ 2.6, {FAM['label']}\nbar and solar frame free (8 parameters; φ_b box "
                                 f"{BOX['phi_b_deg'][0]:g}–{BOX['phi_b_deg'][1]:g}°)\n"
                                 f"{len(ev)} libraries, plain library, T1 = {T1:.1f}\n{lab}", fontsize=13, ha="left", va="top", linespacing=1.5)
            savefig(fig, f"dr4_mira_{FAMILY}_bar_and_solar_frame_corner{g}")
            plt.close(fig)
        json.dump(rows, open(OUT / "posterior_summary.json", "w"), indent=1)
        return

    O = Observed()
    if args.check:
        p = dict(Omega_abs=33.0, phi_b_deg=23.0, lnS=np.log(1.2), lnf=0.0, R0=8.122, U_sun=12.9, V_sun=245.6, W_sun=7.78)
        t0 = time.time()
        r = evaluate(O, p, save_stem=(RUNS / "check_traj.npy", RUNS / "check_freq.npz"))
        f = np.load(RUNS / "check_freq.npz")
        tab = f["table"]
        print(f"check point: {r} | {time.time() - t0:.0f} s, peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**30:.2f} GB")
        print("freq table", tab.shape, "| medians:", {c: round(float(np.nanmedian(tab[:, i])), 2) for i, c in enumerate(f['cols'])})
        return

    if args.jitter:
        ev = pd.read_csv(OUT / "evals.csv")
        best = ev.loc[ev[f"chi2_{B}_sfratio_geo20_z2_dz2"].idxmin()]
        rng = np.random.default_rng(2123)
        pts = []
        for r in range(41):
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
            s = np.load(RUNS / f"jitter_{r:02d}.npz")
            for g in ("_geo20_z2_dz2", "_r0.3_z2_dz2"):
                rows.append(dict(grid=g, run=r, chi2=float(s[f"chi2_{B}_sfratio{g}"]), ndata=float(s[f"ndata_{B}_sfratio{g}"])))
        df = pd.DataFrame(rows)
        df.to_csv(OUT / "chi2_jitter.csv", index=False)
        for g, t in df.groupby("grid"):
            print(f"T1 {g}: point idx {int(best.idx)}, chi2 {t.chi2.iloc[0]:.1f}, T1 {np.std(t.chi2.values[1:] - t.chi2.iloc[0], ddof=1):.2f}")
        return

    todo = [int(i) for i in design.idx if int(i) % args.stride == args.offset % args.stride]
    t0, done = time.time(), 0
    for i in todo:
        out = RUNS / f"point_{i:04d}.npz"
        if out.exists() or not claim(str(out.with_suffix(".lock"))):
            continue
        p = design.set_index("idx").loc[i].to_dict()
        res = evaluate(O, p, save_stem=(RUNS / f"traj_{i:04d}.npy", RUNS / f"freq_{i:04d}.npz"))
        np.savez(out, **res)
        done += 1
        if done % 5 == 0 or done == 1:
            print(f"  [{done}/{len(todo)}] idx {i} ({(time.time() - t0) / 60:.1f} min; peak RSS "
                  f"{resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**30:.2f} GB)", flush=True)
    print(f"done: {done} points in {(time.time() - t0) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
