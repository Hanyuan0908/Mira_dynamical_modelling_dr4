"""Why do the DR4 Miras prefer a bar longer than Sormani+22 (S ~ 1.2-1.3)? What is the signal? (user, 2026-12-04)

In the trial family S stretches the Sormani+22 bar in length (S = 1: the published bar). Three tests, all integrated and
scored exactly as the pipeline (data fitted at 27 deg with the 300-bootstrap covariance; library sfratio, K = 10;
scheme B), on the default grid and on geo20 |z| < 2:
  1. S SCAN with (|Omega_b|, phi_b, bar_frac) fixed, S = 0.8 ... 1.6, at two settings:
       FAST: the fast-mode maximum (36.35, 22.3, bar_frac 1.12)
       S22 : the Sormani+22-bar solution (31.2, 23.1, bar_frac 1.0) (bar_prior_effect_dr4.py, fixed S = f = 1)
     chi2 in total, by field and by radius band.
  2. REPLICATES: S = 1.274 vs S = 1.0 at FAST, N_REP runs each (the point plus tiny perturbations of the other three
     parameters, as bimodality_spatial_origin.py): Delta chi2 (S 1.0 - S 1.274) by radius band and field, with errors.
  3. THE SIGNAL: the data's Fourier profiles against R on geo20 |z| < 2 (<v_R> m=2 amplitude and phase, <v_phi> m=0 and
     m=2 amplitude) with the libraries at S = 0.8, 1.0, 1.274, 1.6 (FAST) overlaid.
Usage: python bar_length_signal_dr4.py [--n-rep 8]
Output: results/bar_length_signal_dr4_mira.{csv,json}, figures/dr4_mira_bar_length_signal.png
"""
import argparse
import json

import numpy as np
import pandas as pd
import h5py
import matplotlib.pyplot as plt

from common import MOCK_DIR, RESULTS_DIR, BAR_ANGLE_DEG, set_style, savefig, INK, INK_2, ACCENT, BLUE_RAMP
import steady_state_likelihood as ssl
import test1_nbody_qmc_focused_fourier_stars as fs
import test1_nbody_qmc as old
from rescore_empirical_selection import data_lbdR, library_fit_empirical
from bimodality_spatial_origin import block_terms, FIELDS
from chi2_jitter_small_perturbations import RANDOM_WIDTH

B = "fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024"
MOCK = MOCK_DIR / "gaia_dr4_mira_lmcw0686_observed_R8.hdf5"
SETTINGS = {"FAST": dict(Omega=36.35, phi=22.26, f=1.120), "S22": dict(Omega=31.22, phi=23.10, f=1.0)}
S_SCAN = [0.8, 0.9, 1.0, 1.1, 1.2, 1.274, 1.4, 1.5, 1.6]
GRIDS = [((0.3, 3.0, 1.0, None), "default"), ((0.3, 2.0, 2.0, "geo20"), "geo20")]
R_BANDS = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 6)]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--n-rep", type=int, default=8)
    args = ap.parse_args()
    with h5py.File(MOCK, "r") as f:
        w = np.column_stack([f[k][:] for k in ("x", "y", "z", "vx", "vy", "vz")])
        sigma_dm = float(f.attrs["sigma_DM"])
    dat = data_lbdR(MOCK)
    boot = np.random.default_rng(fs.SEED).multinomial(len(w), np.full(len(w), 1 / len(w)), size=fs.N_BOOT).astype(float)
    ssl.ACCURACY = old.ACCURACY
    data = {}
    for gargs, gl in GRIDS:
        fs.set_grid(*gargs)
        cd, cov, nstar, ok = fs.data_fit(w, BAR_ANGLE_DEG, boot)
        data[gl] = dict(cd=cd.reshape(fs.NB, 6, fs.NK), cov=cov, ok=ok, edges=fs.RING_EDGES.copy(), nl=fs.NL, nb=fs.NB)
    fs.set_grid()
    spec = fs.SCHEMES[B][1]

    def integrate(Om, phi, S, f):
        pot = ssl.bar_aligned_potential(f, S, "sormani22")
        _, traj = ssl.integrate(pot, ssl.rotate_z(w, np.radians(phi)), -abs(Om))
        return np.ascontiguousarray(traj[:, ::2])

    def score(traj, phi):
        out = {}
        for gargs, gl in GRIDS:
            fs.set_grid(*gargs)
            D = data[gl]
            cl, _ = library_fit_empirical(traj, phi, sigma_dm, dat, D["ok"])
            cl = (cl.reshape(D["nb"], -1) @ fs.rotation(BAR_ANGLE_DEG - phi).T).reshape(D["nb"], 6, fs.NK)
            valid = D["ok"] & np.all(np.isfinite(D["cd"]), axis=(1, 2)) & np.all(np.isfinite(cl), axis=(1, 2))
            bt = block_terms(D["cd"], cl, D["cov"], valid, spec)
            out[gl] = dict(bt=bt, cl=cl)
        fs.set_grid()
        return out

    def summarise(bt, gl):
        D = data[gl]
        rc = 0.5 * (D["edges"][:-1] + D["edges"][1:])
        ring = np.arange(D["nb"]) // D["nl"]
        r = dict(chi2=float(np.nansum(bt)))
        for k, fl in enumerate(spec):
            r[FIELDS[fl]] = float(np.nansum(bt[:, k]))
        for lo, hi in R_BANDS:
            sel = (rc[ring] >= lo) & (rc[ring] < hi)
            r[f"R{lo}-{hi}"] = float(np.nansum(bt[sel]))
        return r

    # 1. S scans
    rows, libs = [], {}
    for sname, p in SETTINGS.items():
        for S in S_SCAN:
            sc = score(integrate(p["Omega"], p["phi"], S, p["f"]), p["phi"])
            for gl in sc:
                rows.append(dict(setting=sname, S=S, grid=gl, **summarise(sc[gl]["bt"], gl)))
            if sname == "FAST" and S in (0.8, 1.0, 1.274, 1.6):
                libs[S] = sc["geo20"]["cl"]
            print(f"  {sname} S {S:5.3f}: chi2 default {rows[-2]['chi2']:7.1f}, geo20 {rows[-1]['chi2']:6.1f}", flush=True)
    df = pd.DataFrame(rows)
    for (sname, gl), g in df.groupby(["setting", "grid"]):
        df.loc[g.index, "dchi2"] = g.chi2 - g.chi2.min()
    df.to_csv(RESULTS_DIR / "bar_length_signal_dr4_mira.csv", index=False)

    # 2. replicates at FAST: S 1.274 vs 1.0
    p = SETTINGS["FAST"]
    per = {}
    for S, seed in ((1.274, 11), (1.0, 22)):
        rng = np.random.default_rng(seed)
        per[S] = {gl: [] for _, gl in GRIDS}
        for r in range(args.n_rep):
            q = dict(Omega_abs=p["Omega"], phi_b_deg=p["phi"], bar_frac=p["f"])
            if r:
                for k in q:
                    q[k] += RANDOM_WIDTH[k] * rng.standard_normal()
            sc = score(integrate(q["Omega_abs"], q["phi_b_deg"], S, q["bar_frac"]), q["phi_b_deg"])
            for gl in sc:
                per[S][gl].append(sc[gl]["bt"])
        print(f"  replicates done for S {S}", flush=True)
    res = {}
    for _, gl in GRIDS:
        A, Bm = np.array(per[1.274][gl]), np.array(per[1.0][gl])
        common = np.all(np.isfinite(A), axis=(0, 2)) & np.all(np.isfinite(Bm), axis=(0, 2))
        D = data[gl]
        rc = 0.5 * (D["edges"][:-1] + D["edges"][1:])
        ring = np.arange(D["nb"]) // D["nl"]
        tA, tB = A[:, common].sum(axis=(1, 2)), Bm[:, common].sum(axis=(1, 2))
        g = dict(delta=float(tB.mean() - tA.mean()), se=float(np.sqrt(tA.var(ddof=1) / len(tA) + tB.var(ddof=1) / len(tB))),
                 by_band={}, by_field={})
        for lo, hi in R_BANDS:
            sel = common & (rc[ring] >= lo) & (rc[ring] < hi)
            a, b = A[:, sel].sum(axis=(1, 2)), Bm[:, sel].sum(axis=(1, 2))
            g["by_band"][f"{lo}-{hi}"] = (float(b.mean() - a.mean()), float(np.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))))
        for k, fl in enumerate(spec):
            a, b = A[:, common, k].sum(axis=1), Bm[:, common, k].sum(axis=1)
            g["by_field"][FIELDS[fl]] = (float(b.mean() - a.mean()), float(np.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b))))
        res[gl] = g
        print(f"\n== {gl}: Delta chi2 (S 1.0 - S 1.274) = {g['delta']:+.1f} +- {g['se']:.1f}  [positive: the data prefer the longer bar]")
        print("   by R band: " + ", ".join(f"{b} kpc {v[0]:+.1f}+-{v[1]:.1f}" for b, v in g["by_band"].items()))
        print("   by field:  " + ", ".join(f"{b} {v[0]:+.1f}+-{v[1]:.1f}" for b, v in g["by_field"].items()))
    json.dump(res, open(RESULTS_DIR / "bar_length_signal_dr4_mira.json", "w"), indent=1)

    # 3. figure: chi2(S) and the Fourier profiles on geo20
    set_style()
    fig, ax = plt.subplots(2, 3, figsize=(17, 9.5), layout="constrained")
    for k, (sname, gl) in enumerate([("FAST", "default"), ("FAST", "geo20"), ("S22", "geo20")]):
        g = df[(df.setting == sname) & (df.grid == gl)].sort_values("S")
        a = ax[0, k]
        a.plot(g.S, g.dchi2, "o-", color=INK, lw=2, label="total")
        for fld, col in zip(["<v_R> m2,4", "<v_phi> m0,2,4", "sigma_R^2 m2,4", "sigma_phi^2 m2,4"], [BLUE_RAMP[6], ACCENT, BLUE_RAMP[3], "#8e44ad"]):
            a.plot(g.S, g[fld] - g[fld].min(), "--", color=col, lw=1.3, label=fld)
        a.axvline(1.0, color=INK_2, ls=":", lw=1)
        a.set(xlabel="S (bar length; 1 = Sormani+22)", ylabel="Δχ² from each curve's minimum",
              title=f"{sname} (Ω_b {SETTINGS[sname]['Omega']}, bar_frac {SETTINGS[sname]['f']}), {gl} grid")
        a.legend(frameon=False, fontsize=7.5)
    D = data["geo20"]
    rc = 0.5 * (D["edges"][:-1] + D["edges"][1:])
    sig = np.sqrt(np.einsum("bii->bi", D["cov"])).reshape(D["nb"], 6, fs.NK)
    panels = [("<v_R> m=2 amplitude [km/s]", lambda c: np.hypot(c[:, 0, 1], c[:, 0, 2])),
              ("<v_φ> m=0 [km/s]", lambda c: c[:, 1, 0]),
              ("<v_φ> m=2 amplitude [km/s]", lambda c: np.hypot(c[:, 1, 1], c[:, 1, 2]))]
    cols = {0.8: BLUE_RAMP[2], 1.0: INK_2, 1.274: ACCENT, 1.6: BLUE_RAMP[6]}
    for k, (lab, fn) in enumerate(panels):
        a = ax[1, k]
        ok = D["ok"]
        e = {0: np.hypot(sig[:, 0, 1], sig[:, 0, 2]) / np.sqrt(2), 1: sig[:, 1, 0], 2: np.hypot(sig[:, 1, 1], sig[:, 1, 2]) / np.sqrt(2)}[k]
        a.errorbar(rc[ok], fn(D["cd"])[ok], yerr=e[ok], fmt="o", color=INK, ms=4, label="DR4 Miras")
        for S, cl in libs.items():
            a.plot(rc[ok], fn(cl)[ok], "-", color=cols[S], lw=1.8, label=f"model S = {S:g}")
        a.set(xlabel="R [kpc] (geo20 rings, |z| < 2)", ylabel=lab, xscale="linear")
        a.legend(frameon=False, fontsize=7.5)
    fig.suptitle("DR4 Miras, Sormani+22 family: what prefers a longer bar? χ²(S) at fixed Ω_b, φ_b, bar_frac (top) and the "
                 "Fourier profiles behind it (bottom; FAST setting)", fontsize=11, x=0.01, ha="left")
    savefig(fig, "dr4_mira_bar_length_signal")


if __name__ == "__main__":
    main()
