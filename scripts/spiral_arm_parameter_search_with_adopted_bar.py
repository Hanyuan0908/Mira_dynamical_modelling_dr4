"""What spiral arms, together with our ADOPTED bar, can produce the inward Sirius/Horn v_R excess at the Sun? A search over the spiral
parameters (user, 2026-12-09: "Are we not running the spiral arm test for Sirius feature? If not, we should run it." and "I will not
worry about the strength of the feature ... the position and sign are fairly important").

Bar: the adopted v_c-rescaled Hunter+24 fit (Omega_b 32.91 today, v_c x 1.026; Decision (user) 2026-12-09), slowing as Dillamore et al.
(eta 0.003, Omega_i 60): the set-up that reproduces Hercules (169 km/s, A +0.244 vs DR4 +0.231).
Spirals: two Khalil et al. (2024) / Cox & Gomez modes, m = 2 and m = 3 (spiral_arms_with_final_bar_local_and_disc_vR.spiral_potential:
amplitude from the local surface-density contrast, here against Sigma_baryon(R0) x v_c^2; cut-offs max(bar CR, spiral ILR) to spiral
OLR; growth over one spiral rotation). 8 free parameters (each mode: pattern speed Omega_s, contrast, arm phase at R0 measured from the
Sun in the direction of rotation, pitch):
    m = 2: Omega_s 10-35, contrast 0-0.40, phase 0-180 deg, pitch 5-20 deg;
    m = 3: Omega_s 17-35 (below ~15.4 the m = 3 ILR lies outside R0 and the contrast at the Sun is undefined), contrast 0-0.30,
           phase 0-120 deg, pitch 5-25 deg.
A contrast below 0.005 switches the mode off. A point whose spiral cut-offs do not contain R0 +- 0.3 kpc is recorded as invalid.
Observables (backward integration, Dehnen 2000, in the full time-dependent bar + spiral potential, as the earlier spiral test):
  - the local fractional v_R asymmetry A(v_phi) at the Sun (3 km/s grid, 2x2 sub-samples);
  - the MEDIAN v_R at 30 disc points (R 6-11 kpc, phi - phi_sun = -20 ... +20 deg; 8 km/s grid).
  Both for two cold-disc DFs on the SAME orbits (Chiba et al. QuasiIsothermal, sigma_R(R0) = 40 [as before] and 25 km/s [colder,
  because Sirius/Horn lives in vertically cold stars: signature_dependence_on_vertical_action_dr4.py]).
Score (position and sign, amplitude-free; sigma_R 40 vs DR4 within 300 pc and the DR4 disc medians):
    score = (1 - r_local[130 < v_phi < 300]) + (1 - r_local[220 < v_phi < 300]) + (1 - r_disc)
r = Pearson correlations. Every evaluation's full profiles and medians are saved, so any other score can be applied afterwards.
Search: 2 baselines (bar only; Khalil's fiducial modes) + 512 scrambled-Sobol points over the box + 128 Sobol points in a box around the
8 best (expanded by 25% of each range each side; phases by circular mean +- 1.25 x max deviation + 10 deg). Resumable: an evaluation
whose file exists is skipped.
Usage: python spiral_arm_parameter_search_with_adopted_bar.py --test | --run | --summary
Output: $MIRA_DR4_RUNS/spiral_arm_parameter_search_adopted_bar/{evals/NNNN.npz, evals.csv, run.log}
"""
import argparse
import time

import numpy as np
import pandas as pd
import agama
from scipy.stats import qmc

import steady_state_likelihood as ssl
import solar_neighbourhood_resonances_test_particles as tp
import spiral_arms_with_final_bar_local_and_disc_vR as S

agama.setUnits(mass=1, length=1, velocity=1)
KEY = "hunter24_vcfit"
R0 = tp.R0
OUT = tp.OUT.parent / "spiral_arm_parameter_search_adopted_bar"
NAMES = ["Om2", "c2", "ph2", "p2", "Om3", "c3", "ph3", "p3"]
LO = np.array([10.0, 0.0, 0.0, 5.0, 17.0, 0.0, 0.0, 5.0])
HI = np.array([35.0, 0.40, 180.0, 20.0, 35.0, 0.30, 120.0, 25.0])
PERIOD = {2: 180.0, 6: 120.0}                                   # phase columns and their periods
SIGMAS = (40.0, 25.0)
N_STAGE1, N_STAGE2, N_TOP = 512, 128, 8
BASELINES = {"bar only": [0, 0, 0, 10, 20, 0, 0, 10],
             "Khalil fiducial m=2 + m=3": [13.1, 0.249, 47.8, 8.1, 16.4, 0.093, 81.7, 13.7]}


def cold_df(axi, sig):
    return agama.DistributionFunction(type="QuasiIsothermal", potential=axi, Sigma0=1.0, Rdisk=2.5, Hdisk=0.3, sigmar0=sig * np.e, Rsigmar=R0)


def setup():
    axi, bar, pot, H, b = tp.potentials(KEY, "slowing")
    return dict(axi=axi, pot_bar=pot, H=H, b=b, af=agama.ActionFinder(axi), dfs={s: cold_df(axi, s) for s in SIGMAS},
                dpts=S.data_points(), Ad=S.local_profile_data())


def backward_actions(pot, ctx, points_xy, vr, vp, nsub):
    H = ctx["H"]
    dv = vr[1] - vr[0]
    off = (np.arange(nsub) + 0.5) / nsub - 0.5
    oR, oP = np.meshgrid(off * dv, off * dv, indexing="ij")
    VRm, VPm = np.meshgrid(vr, vp, indexing="ij")
    vR = (VRm.ravel()[:, None] + oR.ravel()[None, :]).ravel()
    vP = (VPm.ravel()[:, None] + oP.ravel()[None, :]).ravel()
    ics = []
    for (x, y) in points_xy:
        ps = np.arctan2(y, x)
        c, s = np.cos(ps), np.sin(ps)
        n = len(vR)
        ics.append(np.column_stack([np.full(n, x), np.full(n, y), np.zeros(n), vR * c - vP * s, vR * s + vP * c, np.zeros(n)]))
    o = agama.orbit(potential=pot, ic=np.vstack(ics), timestart=H["tf"], time=-H["tf"], trajsize=2, accuracy=tp.ACC, **ssl.ORBIT_KW)
    return ctx["af"](np.stack([z[-1] for z in o[:, 1]]), actions=True)


def to_f(ctx, J, npts, nvr, nvp, nsub):
    return {s: ctx["dfs"][s](J).reshape(npts, -1, nsub * nsub).mean(2).reshape(npts, nvr, nvp) for s in SIGMAS}


def corr(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    return float(np.corrcoef(a[ok], b[ok])[0, 1]) if ok.sum() > 3 and np.std(a[ok]) > 0 else np.nan


def evaluate(theta, ctx):
    b, axi = ctx["b"], ctx["axi"]
    modes = [dict(m=m, Om=float(th[0]), contrast=float(th[1]), phase=float(th[2]), pitch=float(th[3]))
             for m, th in ((2, theta[0:4]), (3, theta[4:8])) if th[1] >= 0.005]
    pots, infos = [ctx["pot_bar"]], []
    for md in modes:
        sp_, unit, info = S.spiral_potential(axi, ctx["H"], b, md, b["Omega"], sig_scale=b["vc"] ** 2)
        info.update(Om=md["Om"])
        infos.append(info)
        if not (info["Rmin"] + 0.3 < R0 < info["Rmax"] - 0.3):
            return dict(valid=False, reason=f"m={md['m']}: Sun outside the cut-offs {info['Rmin']:.2f}-{info['Rmax']:.2f} kpc"), None
        pots.append(sp_)
    pot = agama.Potential(*pots) if len(pots) > 1 else ctx["pot_bar"]
    t0 = time.time()
    xs, ys = S.point_xy(b, R0, 0.0)
    fl = to_f(ctx, backward_actions(pot, ctx, [(xs, ys)], S.VR_G, S.VP_G, 2), 1, len(S.VR_G), len(S.VP_G), 2)
    pxy = [S.point_xy(b, R, d) for R, d in S.POINTS]
    fp = to_f(ctx, backward_actions(pot, ctx, pxy, S.VR_C, S.VP_C, 1), len(pxy), len(S.VR_C), len(S.VP_C), 1)
    prof = {s: S.prof(fl[s][0]) for s in SIGMAS}
    med = {s: np.array([S.median_vR(fp[s][i], S.VR_C) for i in range(len(pxy))]) for s in SIGMAS}
    Ad, dmed = ctx["Ad"], ctx["dpts"].median_vR.values
    vp = S.VP_G
    w_all, w_sir = (vp > 130) & (vp < 300), (vp > 220) & (vp < 300)
    row = dict(valid=True, minutes=(time.time() - t0) / 60,
               spirals="; ".join(f"m={i['m']}: cut {i['Rmin']:.1f}-{i['Rmax']:.1f} kpc, amp {i['amp']:.0f} (km/s)^2, F_R ratio {i['vR_force_ratio']:.3f}"
                                 for i in infos))
    for s in SIGMAS:
        A = prof[s]
        big = np.abs(dmed) > 1.0
        row.update({f"r_local_{s:g}": corr(A[w_all], Ad[w_all]), f"r_sirius_{s:g}": corr(A[w_sir], Ad[w_sir]),
                    f"r_disc_{s:g}": corr(med[s], dmed),
                    f"sign_agree_disc_{s:g}": float(np.mean(np.sign(med[s][big]) == np.sign(dmed[big]))),
                    f"A_hercules_{s:g}": float(np.nanmean(A[(vp > 140) & (vp < 210)])),
                    f"A_sirius_horn_{s:g}": float(np.nanmean(A[(vp > 240) & (vp < 265)])),
                    f"rms_disc_{s:g}": float(np.sqrt(np.nanmean((med[s] - dmed) ** 2)))})
    row["score"] = (1 - row["r_local_40"]) + (1 - row["r_sirius_40"]) + (1 - row["r_disc_40"])
    arrays = dict({f"prof_{s:g}": prof[s] for s in SIGMAS}, **{f"med_{s:g}": med[s] for s in SIGMAS})
    return row, arrays


def stage2_box(df):
    top = df[df.valid & df.stage.eq(1)].nsmallest(N_TOP, "score")[NAMES].values
    lo, hi = LO.copy(), HI.copy()
    centre, half = np.zeros(8), np.zeros(8)
    for j in range(8):
        if j in PERIOD:
            P_ = PERIOD[j]
            ang = 2 * np.pi * top[:, j] / P_
            mu = np.angle(np.mean(np.exp(1j * ang)))
            dev = np.abs(np.angle(np.exp(1j * (ang - mu)))) * P_ / (2 * np.pi)
            centre[j], half[j] = mu * P_ / (2 * np.pi), min(1.25 * dev.max() + 10.0, P_ / 2)
        else:
            r = HI[j] - LO[j]
            lo[j] = max(LO[j], top[:, j].min() - 0.25 * r)
            hi[j] = min(HI[j], top[:, j].max() + 0.25 * r)
    return lo, hi, centre, half


def designs(df):
    rows = [("baseline", 0, name, np.array(th, float)) for name, th in BASELINES.items()]
    u = qmc.Sobol(8, scramble=True, seed=20261209).random(N_STAGE1)
    rows += [("sobol", 1, f"s1_{i:03d}", LO + u[i] * (HI - LO)) for i in range(N_STAGE1)]
    if df is not None and (df.stage == 1).sum() >= N_STAGE1:
        lo, hi, centre, half = stage2_box(df)
        u2 = qmc.Sobol(8, scramble=True, seed=20261210).random(N_STAGE2)
        th2 = lo + u2 * (hi - lo)
        for j in PERIOD:
            th2[:, j] = (centre[j] + (2 * u2[:, j] - 1) * half[j]) % PERIOD[j]
        rows += [("refine", 2, f"s2_{i:03d}", th2[i]) for i in range(N_STAGE2)]
    return rows


def load_table():
    p = OUT / "evals.csv"
    return pd.read_csv(p) if p.exists() else None


def run():
    (OUT / "evals").mkdir(parents=True, exist_ok=True)
    logf = open(OUT / "run.log", "a")

    def log(msg):
        line = f"{time.strftime('%F %T')} {msg}"
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()
    ctx = setup()
    log(f"start: bar {KEY} slowing (eta {tp.ETA}, Omega_i {tp.OMEGA_I}), Omega_b {ctx['b']['Omega']:.3f}, v_c scale {ctx['b']['vc']:.4f}")
    for stage_pass in (1, 2):
        df = load_table()
        todo = designs(df)
        for kind, stage, name, th in todo:
            idx = [r[2] for r in todo].index(name)
            fn = OUT / "evals" / f"{idx:04d}.npz"
            if fn.exists():
                continue
            row, arr = evaluate(th, ctx)
            row.update(dict(idx=idx, name=name, kind=kind, stage=stage, **dict(zip(NAMES, th))))
            np.savez(fn, theta=th, row=np.array([str(row)]), **(arr or {}))
            pd.DataFrame([row]).to_csv(OUT / "evals.csv", mode="a", header=not (OUT / "evals.csv").exists(), index=False)
            if row["valid"]:
                log(f"{idx:4d} {name:28s} score {row['score']:.3f} | r_local {row['r_local_40']:+.2f} r_sirius {row['r_sirius_40']:+.2f} "
                    f"r_disc {row['r_disc_40']:+.2f} | A_Sirius/Horn {row['A_sirius_horn_40']:+.3f} (sigma_R 25: {row['A_sirius_horn_25']:+.3f}) "
                    f"A_Herc {row['A_hercules_40']:+.3f} [{row['minutes']:.1f} min]")
            else:
                log(f"{idx:4d} {name:28s} INVALID: {row['reason']}")
    log("ALL DONE")


def summary():
    df = load_table()
    df = df[df.valid.astype(str) == "True"].copy()
    for c in df.columns:
        if c not in ("name", "kind", "spirals", "reason", "valid"):
            df[c] = pd.to_numeric(df[c], errors="coerce")
    cols = ["idx", "name", "score", "r_local_40", "r_sirius_40", "r_disc_40", "A_sirius_horn_40", "A_sirius_horn_25", "A_hercules_40"] + NAMES
    print(f"{len(df)} valid evaluations")
    print(df.nsmallest(10, "score")[cols].to_string(index=False, float_format=lambda v: f"{v:.3f}"))
    print("most negative Sirius/Horn (sigma_R 40):")
    print(df.nsmallest(5, "A_sirius_horn_40")[cols].to_string(index=False, float_format=lambda v: f"{v:.3f}"))


def test():
    ctx = setup()
    for name, th in BASELINES.items():
        row, arr = evaluate(np.array(th, float), ctx)
        print(name, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in row.items()}, flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--test", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--summary", action="store_true")
    a = ap.parse_args()
    if a.test:
        test()
    if a.run:
        run()
    if a.summary:
        summary()


if __name__ == "__main__":
    main()
