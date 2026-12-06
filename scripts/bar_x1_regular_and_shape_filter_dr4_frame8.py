"""x1 orbits with a regularity and a shape filter, at the design points that carry the posterior (user, 2026-12-06: "stay in the
imaginary space" -- complex signals R + i v_R, x + i v_x; "the regularity and shape filter is good ... do it for the best
libraries that matter most for the posterior"; "tolerance +-0.1 was what I preferred all the time").

Run gaia_dr4_mira_lmcw0686_hunter24_frame8, log P <= 2.6 Miras. Points: the 11 design points within dlnL < 2 of the best on
geometric 20 rings with the stationarity term (tau 0.1); they include all 8 such points of the 0.3 kpc grid.
Per point, every star whose 1 Gyr r_apo < 7 kpc (a longer integration can only raise r_apo) is RE-INTEGRATED from the run's own
initial condition (observe.FRAME = the point's frame, rotated by +phi_b, Omega = -|Omega_b|, the run's accuracy) for 10 Gyr at
1 Myr, in chunks. Per orbit:
  1. BAR CANDIDATE (Zhang et al. 2024 "bar stars", complex signals): our estimator (integrate_orbit_frequencies._peak: Hann-
     windowed FFT peak, log-parabola refined; agrees with NAFF to 0.1-0.7%, 2026-12-06) on the full 10 Gyr of R + i v_R and
     x + i v_x;  |Omega_R/Omega_x - 2| <= 0.1  and  r_apo(10 Gyr) < 7 kpc.
  2. REGULAR (Valluri et al. 2010, 2016, App. A): frequencies on the two 5 Gyr halves; log10 Delta f = log10 |Omega(t1) -
     Omega(t2)| / |Omega(t1)| for Omega_x and Omega_R; chaotic if either > -1.2 (their threshold, set for frozen N-body
     potentials; variants -2).
  3. SHAPE, x1 (Petersen et al. 2021, App. A, Table 2 -- the method Zhang et al. 2024 use for their x1): apocentres = maxima
     of R(t); consecutive windows of N = 20 apocentres; per window k = 2 k-means (Lloyd, farthest-point initialisation) on the
     apocentre (x, y) in the bar frame; metrics <phi_bar> = max over the 2 clusters of the mean angular separation of the
     apocentres from the bar major axis, <sigma_R> = mean over clusters of the std of apocentre radius, <sigma_phi> = mean over
     clusters of the std of apocentre angle about the cluster centre. x1 window: <phi_bar> <= pi/6, <sigma_R> <= 0.1 a,
     <sigma_phi> <= pi/16 ("other bar": pi/16 < <sigma_phi> <= pi/8). a = disc scale length, taken as 2.6 kpc for the
     Milky Way (ASSUMPTION; Petersen et al. work in model units) -> 0.26 kpc. Orbit is x1 if >= 90% of its windows pass.
     Variants: <phi_bar> <= pi/8 (Petersen et al. 2024), sigma_R 0.2 / 0.5 kpc, all windows / first window only (as Zhang et
     al. 2024 with 20 consecutive apocentres), "x1 or other bar".
  Also: R_apo (10 Gyr), y_max/x_max, apocentre alignment <cos 2 phi>, leading-line amplitude ratio A_y/A_x (Gajda et al.
  2016 use A_y/A_x < 0.15 for their very elongated x1).
ADOPTED LENGTH (user, 2026-12-06 evening): p99 of the x1 R_apo after the second-peak rule (L_PCT).
Lengths per point: max R_apo of the x1 orbits (Petersen et al., Zhang et al.: "radius spanned by x1 orbits"), p99.5 / p99 /
p95 of their R_apo (the user's definition), and the same for bar candidates and regular candidates.
Usage: python bar_x1_regular_and_shape_filter_dr4_frame8.py --point IDX [--threads 4]   (one point; resumable)
       python bar_x1_regular_and_shape_filter_dr4_frame8.py --summary                  (table + figures)
Output: ~/mira_dr4_runs/<run>/x1_filter_NNNN.npz (per-orbit table), results/<run>/x1_filter_summary.csv,
        figures/dr4_mira_hunter24_x1_regularity_and_shape_filter_*.png
"""
import argparse
import json
import time

import numpy as np
import pandas as pd
import agama
from scipy.signal import find_peaks

import observe
import steady_state_likelihood as ssl
import test1_nbody_qmc as old
import dr4_h24_bar_and_frame_search as fr
from integrate_orbit_frequencies import _peak

T_LONG, DT, CHUNK = 10.0, 0.001, 1000
TOL, RAPO_MAX = 0.1, 7.0
L_PCT = 99                        # adopted percentile of the x1 R_apo for the dynamical length (user, 2026-12-06 evening)
DRIFT_MAX = -1.2
N_APO, A_DISC = 20, 2.6
PHI_BAR, SIG_R, SIG_PHI, SIG_PHI_OTHER = np.pi / 6, 0.1 * A_DISC, np.pi / 16, np.pi / 8
COLS = ["star", "Om_x", "Om_y", "Om_R", "Om_x_h1", "Om_x_h2", "Om_R_h1", "Om_R_h2", "r_apo", "R_apo", "y_over_x", "apo_align",
        "A_y_over_A_x", "n_apo", "n_win", "f_win_x1", "f_win_x1_phi8", "f_win_x1_sR02", "f_win_x1_sR05", "f_win_x1_or_other",
        "first_win_x1", "med_phi_bar", "med_sig_R", "med_sig_phi", "R_apo_1gyr"]


def points():
    res = json.load(open(fr.OUT / "dynamical_length_main_body_posterior.json"))
    return [r for r in res if r["grid"] == "_geo20_z2_dz2" and "idx" in r][0]["idx"]


def amp_peak(t, y):
    n = len(t)
    p = np.abs(np.fft.fft((y - y.mean()) * np.hanning(n)))[1:n // 2]
    return float(p.max()) if len(p) else np.nan


def kmeans2(P, iters=12):
    """Batch k = 2 Lloyd k-means. P (W, N, 2) -> labels (W, N). Initialisation: point 0 and the point farthest from it."""
    W = len(P)
    c0 = P[:, 0]
    far = np.argmax(((P - c0[:, None]) ** 2).sum(-1), axis=1)
    C = np.stack([c0, P[np.arange(W), far]], axis=1)                       # (W, 2, 2)
    lab = np.zeros(P.shape[:2], dtype=int)
    for _ in range(iters):
        d = ((P[:, :, None, :] - C[:, None, :, :]) ** 2).sum(-1)          # (W, N, 2)
        lab = np.argmin(d, axis=2)
        for k in (0, 1):
            m = (lab == k)[..., None]
            cnt = m.sum(1)
            C[:, k] = np.where(cnt > 0, (P * m).sum(1) / np.maximum(cnt, 1), C[:, k])
    return lab, C


def window_metrics(xa, ya):
    """Petersen et al. (2021) metrics for consecutive windows of N_APO apocentres. Returns arrays per window."""
    nw = len(xa) // N_APO
    if nw == 0:
        return None
    P = np.stack([xa[:nw * N_APO], ya[:nw * N_APO]], -1).reshape(nw, N_APO, 2)
    lab, C = kmeans2(P)
    R = np.hypot(P[..., 0], P[..., 1])
    ang = np.arctan2(P[..., 1], P[..., 0])
    sep = np.abs(ang)
    sep = np.minimum(sep, np.pi - sep)                                     # angular separation from the bar major axis
    phi_bar, sR, sphi = np.zeros(nw), np.zeros(nw), np.zeros(nw)
    for k in (0, 1):
        m = lab == k
        cnt = np.maximum(m.sum(1), 1)
        mean_sep = (sep * m).sum(1) / cnt
        phi_bar = np.maximum(phi_bar, np.where(m.any(1), mean_sep, 0))
        Rm = (R * m).sum(1) / cnt
        sR += np.sqrt(((R - Rm[:, None]) ** 2 * m).sum(1) / cnt) / 2
        cang = np.arctan2(C[:, k, 1], C[:, k, 0])
        dang = np.angle(np.exp(1j * (ang - cang[:, None])))
        sphi += np.sqrt((dang ** 2 * m).sum(1) / cnt) / 2
    return phi_bar, sR, sphi


def analyse_chunk(tr, t, stars):
    n1 = int(round(1.0 / DT)) + 1
    nh = len(t) // 2
    out = np.full((len(tr), len(COLS)), np.nan)
    out[:, 0] = stars
    for i in range(len(tr)):
        x, y, z, vx, vy, vz = tr[i].T
        R = np.hypot(x, y)
        vR = (x * vx + y * vy) / np.where(R > 0, R, 1)
        sx, sy, sR = x + 1j * vx, y + 1j * vy, R + 1j * vR
        o = out[i]
        o[1], o[2], o[3] = _peak(t, sx), _peak(t, sy), _peak(t, sR)
        o[4], o[5] = _peak(t[:nh], sx[:nh]), _peak(t[nh:], sx[nh:])
        o[6], o[7] = _peak(t[:nh], sR[:nh]), _peak(t[nh:], sR[nh:])
        o[8] = np.sqrt(x ** 2 + y ** 2 + z ** 2).max()
        o[9] = R.max()
        o[10] = np.abs(y).max() / np.abs(x).max()
        ap, _ = find_peaks(R)
        phi = np.arctan2(y[ap], x[ap])
        o[11] = np.mean(np.cos(2 * phi)) if len(ap) else np.nan
        o[12] = amp_peak(t, sy) / amp_peak(t, sx)
        o[13] = len(ap)
        o[24] = R[:n1].max()
        wm = window_metrics(x[ap], y[ap])
        if wm is None:
            o[14] = 0
            continue
        pb, sr, sp = wm
        o[14] = len(pb)
        base = (pb <= PHI_BAR) & (sr <= SIG_R)
        o[15] = np.mean(base & (sp <= SIG_PHI))
        o[16] = np.mean((pb <= np.pi / 8) & (sr <= SIG_R) & (sp <= SIG_PHI))
        o[17] = np.mean((pb <= PHI_BAR) & (sr <= 0.2) & (sp <= SIG_PHI))
        o[18] = np.mean((pb <= PHI_BAR) & (sr <= 0.5) & (sp <= SIG_PHI))
        o[19] = np.mean(base & (sp <= SIG_PHI_OTHER))
        o[20] = float(base[0] & (sp[0] <= SIG_PHI))
        o[21], o[22], o[23] = np.median(pb), np.median(sr), np.median(sp)
    return out


def run_point(idx, threads):
    out_file = fr.RUNS / f"x1_filter_{idx:04d}.npz"
    if out_file.exists():
        print(f"idx {idx}: {out_file.name} exists", flush=True)
        return
    agama.setUnits(mass=1, length=1, velocity=1)
    agama.setNumThreads(threads)
    p = pd.read_csv(fr.OUT / "design.csv").set_index("idx").loc[idx]
    O = fr.Observed()
    observe.FRAME = dict(galcen_distance=float(p.R0), z_sun=fr.Z_SUN, galcen_v_sun=(float(p.U_sun), float(p.V_sun), float(p.W_sun)))
    o = O.obs
    stars = np.column_stack(observe.to_galactocentric(o["l"], o["b"], o["d"], o["pml"], o["pmb"], o["vlos"]))
    ic = ssl.rotate_z(stars, np.radians(p.phi_b_deg))
    d = np.load(fr.RUNS / f"freq_{idx:04d}.npz")
    c = list(d["cols"])
    sel = np.flatnonzero(O.keep & (d["table"][:, c.index("r_apo")] < RAPO_MAX))
    ssl.ACCURACY = old.ACCURACY
    pot = ssl.bar_aligned_potential(float(np.exp(p.lnf)), float(np.exp(p.lnS)), fr.GALAXY)
    nt = int(round(T_LONG / DT)) + 1
    t = np.linspace(0, T_LONG, nt)
    t0 = time.time()
    rows = []
    for a in range(0, len(sel), CHUNK):
        s = sel[a:a + CHUNK]
        orbs = agama.orbit(potential=pot, ic=ic[s], time=T_LONG / ssl.TIME_UNIT_GYR, trajsize=nt, Omega=-abs(float(p.Omega_abs)),
                           accuracy=ssl.ACCURACY, **ssl.ORBIT_KW)
        tr = np.stack(orbs[:, 1])
        del orbs
        rows.append(analyse_chunk(tr, t, s))
        del tr
        if a == 0 or (a // CHUNK) % 5 == 4:
            print(f"idx {idx}: {a + len(s)}/{len(sel)} orbits, {time.time() - t0:.0f} s", flush=True)
    tab = np.vstack(rows).astype(np.float32)
    np.savez(out_file, table=tab, cols=np.array(COLS), params=np.array([p[k] for k in fr.PARS]), T_Gyr=T_LONG, dt_Gyr=DT,
             tol=TOL, rapo_max=RAPO_MAX, drift_max=DRIFT_MAX, n_apo=N_APO, a_disc=A_DISC)
    print(f"idx {idx}: done, {len(sel)} orbits in {time.time() - t0:.0f} s -> {out_file}", flush=True)


def classify(T, c, drift=DRIFT_MAX, fwin="f_win_x1", frac=0.9):
    g = lambda k: T[:, c.index(k)].astype(float)
    with np.errstate(invalid="ignore", divide="ignore"):
        cand = (np.abs(g("Om_R") / g("Om_x") - 2) <= TOL) & (g("r_apo") < RAPO_MAX)
        dx = np.log10(np.abs(g("Om_x_h1") - g("Om_x_h2")) / g("Om_x_h1"))
        dR = np.log10(np.abs(g("Om_R_h1") - g("Om_R_h2")) / g("Om_R_h1"))
    reg = cand & (np.nan_to_num(dx, nan=9) <= drift) & (np.nan_to_num(dR, nan=9) <= drift)
    x1 = reg & (np.nan_to_num(g(fwin)) >= frac) if fwin != "first_win_x1" else reg & (g(fwin) == 1)
    return cand, reg, x1, g


def lengths(Ra):
    if len(Ra) < 20:
        return dict(n=len(Ra), max=np.nan, p995=np.nan, p99=np.nan, p95=np.nan)
    return dict(n=len(Ra), max=float(Ra.max()), p995=float(np.percentile(Ra, 99.5)), p99=float(np.percentile(Ra, 99)),
                p95=float(np.percentile(Ra, 95)))


def summary():
    ev = pd.read_csv(fr.OUT / "dynamical_length_main_body_by_point.csv")
    jit = pd.read_csv(fr.OUT / "chi2_jitter.csv")
    g_ = "_geo20_z2_dz2"
    T1 = float(np.std(jit[jit.grid == g_].chi2.values[1:] - jit[jit.grid == g_].chi2.values[0], ddof=1))
    col = f"chi2_{fr.B}_sfratio{g_}"
    ev["lnL"] = -(ev[col] - ev[col].min()) / (2 * T1) - 0.5 * (np.log(ev.ratio) / 0.1) ** 2
    ev["dlnL"] = ev.lnL.max() - ev.lnL
    variants = {"default (drift -1.2, phi_bar pi/6, sigma_R 0.26, sigma_phi pi/16, >= 90% windows)": dict(),
                "drift -2": dict(drift=-2.0), "phi_bar pi/8": dict(fwin="f_win_x1_phi8"), "sigma_R 0.2 kpc": dict(fwin="f_win_x1_sR02"),
                "sigma_R 0.5 kpc": dict(fwin="f_win_x1_sR05"), "x1 or other bar (sigma_phi <= pi/8)": dict(fwin="f_win_x1_or_other"),
                "all windows pass": dict(frac=1.0), "first 20 apocentres only (as Zhang et al. 2024)": dict(fwin="first_win_x1")}
    rows = []
    for idx in points():
        f = fr.RUNS / f"x1_filter_{idx:04d}.npz"
        if not f.exists():
            continue
        d = np.load(f)
        T, c = d["table"], list(d["cols"])
        pr = ev.set_index("idx").loc[idx]
        for vname, kw in variants.items():
            cand, reg, x1, g = classify(T, c, **kw)
            Ra = g("R_apo")
            r = dict(idx=idx, dlnL=pr.dlnL, Omega=pr.Omega_abs, S=np.exp(pr.lnS), bar_frac=np.exp(pr.lnf), variant=vname,
                     n_integrated=len(T), n_cand=int(cand.sum()), n_regular=int(reg.sum()), n_x1=int(x1.sum()),
                     L995_1gyr_tol02=pr["L995_all_tol0.2"])
            for k, m in (("cand", cand), ("reg", reg), ("x1", x1)):
                for s, v in lengths(Ra[m]).items():
                    r[f"{k}_{s}"] = v
            rows.append(r)
    df = pd.DataFrame(rows)
    df.to_csv(fr.OUT / "x1_filter_summary.csv", index=False)
    d0 = df[df.variant.str.startswith("default")].sort_values("dlnL")
    print("default filter, per point: n candidates (tol 0.1, 10 Gyr) -> regular -> x1 | x1 R_apo max / p99.5 / p95 | regular-candidate p99.5 | "
          "before (1 Gyr, tol 0.2, no filter) p99.5")
    for _, r in d0.iterrows():
        print(f"idx {int(r.idx):4d} dlnL {r.dlnL:4.2f} Om {r.Omega:4.1f} S {r.S:.2f} f {r.bar_frac:.2f}: {r.n_cand} -> {r.n_regular} -> {r.n_x1} | "
              f"{r.x1_max:.2f} / {r.x1_p995:.2f} / {r.x1_p95:.2f} | {r.reg_p995:.2f} | {r.L995_1gyr_tol02:.2f}")
    w = np.exp(-d0.dlnL.values)
    for k in ("x1_max", "x1_p995", "x1_p95", "reg_p995", "cand_p995", "L995_1gyr_tol02"):
        v = d0[k].values
        o = np.argsort(v)
        cw = np.cumsum(w[o]) / w.sum()
        q = [float(v[o][np.searchsorted(cw, x)]) for x in (0.16, 0.5, 0.84)]
        print(f"  weighted by exp(-dlnL) over {len(v)} points: {k}: median {q[1]:.2f}, 16-84% {q[0]:.2f}-{q[2]:.2f}, range {v.min():.2f}-{v.max():.2f}")
    print("\nrobustness: per variant, median over the points of n_x1, x1 max R_apo, x1 p99.5, and the median |change| of p99.5 vs default")
    base = d0.set_index("idx")
    for vname, dv in df.groupby("variant", sort=False):
        dv = dv.set_index("idx")
        print(f"  {vname:80s} n_x1 {dv.n_x1.median():6.0f} | max {dv.x1_max.median():.2f} | p99.5 {dv.x1_p995.median():.2f} | "
              f"|d p99.5| {np.nanmedian(np.abs(dv.x1_p995 - base.x1_p995)):.2f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--point", type=int)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--summary", action="store_true")
    ap.add_argument("--list", action="store_true")
    args = ap.parse_args()
    if args.list:
        print(" ".join(str(i) for i in points()))
    if args.point is not None:
        run_point(args.point, args.threads)
    if args.summary:
        summary()


if __name__ == "__main__":
    main()
