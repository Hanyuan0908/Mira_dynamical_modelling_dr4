"""Dynamical bar length (the adopted x1 pipeline) for an 8-parameter run, with the stars converted in the STANDARD solar frame,
not the run's fitted frame (user, 2026-12-07, on the Sormani+22 phi_b 15-30 run: "run the dynamical length measurement, but again
don't use the solar parameters obtained here"; standard frame of 2026-12-06: R0 8.178 kpc (GRAVITY 2019), (U, V, W)_sun =
(11.1, 247.4, 7.25) km/s (Schoenrich+10 U, W; Sgr A* proper motion v_phi, AGAMA galcen_v_sun), z_sun 20.8 pc).

Family: DR4_FRAME8_FAMILY (dr4_h24_bar_and_frame_search; sormani22 = run gaia_dr4_mira_lmcw0686_sormani22_frame8_phib15to30).

Bar parameters: the run's 8-D posterior CONDITIONED on the standard frame. ln L over the 1024 design points = -(chi2 - chi2_min) /
(2 T1) - 0.5 [ln(A_lib / A_data) / 0.1]^2 on geometric 20 rings |z| < 2 (the kinematic chi2 at T1 plus the stationarity term,
exactly as stationarity_reward_frame8.py); the same emulator (solar_frame_feasibility_t7.emulator), evaluated with (R0, U, V, W)
fixed at the standard values; emcee over (Omega_b, phi_b, ln S, ln bar_frac) inside the run's box. N_DRAW = 12 random draws of
that conditional posterior, equal weights.
Per draw (as bar_x1_regular_and_shape_filter_dr4_frame8.run_point; only the frame and the r_apo pre-selection differ): the DR4
observables converted in the standard frame, rotated by +phi_b; a 1 Gyr pass at 1 Myr gives each star's r_apo; the log P <= 2.6
stars with r_apo < 7 kpc re-integrated for 10 Gyr at 1 Myr (Omega = -|Omega_b|, the run's accuracy); analyse_chunk (complex-
signal frequencies, Valluri drift on the 5 Gyr halves, Petersen apocentre windows); classify with the default (adopted) cuts;
second-peak rule (x1_main_body.main_body_cut); L_dyn = p99 of the remaining x1 R_apo (also p99.5, p98, p95).
Usage: DR4_FRAME8_FAMILY=sormani22 python bar_dynamical_length_standard_frame_frame8.py --conditional
       DR4_FRAME8_FAMILY=sormani22 python bar_dynamical_length_standard_frame_frame8.py --draw K [--threads 4]   (K = 0..11, resumable)
       DR4_FRAME8_FAMILY=sormani22 python bar_dynamical_length_standard_frame_frame8.py --summary
Output: results/<run>/dynamical_length_standard_frame_{conditional_chain.npy,draws.csv,summary.csv},
        ~/mira_dr4_runs/<run>/x1_standard_frame_draw_KK.npz
"""
import argparse
import time

import numpy as np
import pandas as pd
import agama

import observe
import steady_state_likelihood as ssl
import test1_nbody_qmc as old
import dr4_h24_bar_and_frame_search as fr
import bar_x1_regular_and_shape_filter_dr4_frame8 as bx
from solar_frame_feasibility_t7 import emulator
from x1_main_body import main_body_cut

STANDARD = dict(R0=8.178, U_sun=11.1, V_sun=247.4, W_sun=7.25)
GRID = "_geo20_z2_dz2"
TAU = 0.1
N_DRAW, SEED = 12, 20261207
PCTS = (99.5, 99, 98, 95)
CHAIN = fr.OUT / "dynamical_length_standard_frame_conditional_chain.npy"
DRAWS = fr.OUT / "dynamical_length_standard_frame_draws.csv"


def lnL_design():
    ev = pd.read_csv(fr.OUT / "evals.csv").merge(pd.read_csv(fr.OUT / "stationarity_ratio.csv"), on="idx")
    jit = pd.read_csv(fr.OUT / "chi2_jitter.csv")
    j = jit[jit.grid == GRID]
    T1 = float(np.std(j.chi2.values[1:] - j.chi2.values[0], ddof=1))
    col = f"chi2_{fr.B}_sfratio{GRID}"
    y = -(ev[col].values - ev[col].min()) / (2 * T1) - 0.5 * (np.log(ev.ratio.values) / TAU) ** 2
    return ev, y, T1


def conditional():
    import emcee
    ev, y, T1 = lnL_design()
    u = fr.to_unit(ev)
    emu = emulator(u, y)
    uf = np.array([(STANDARD[k] - fr.BOX[k][0]) / (fr.BOX[k][1] - fr.BOX[k][0]) for k in fr.PARS[4:]])

    def lp(q):
        if np.any(q < 0) or np.any(q > 1):
            return -np.inf
        return float(emu(np.concatenate([q, uf]))[0])

    best = u[np.argsort(-y)[:8], :4]
    nw = 32
    smp = emcee.EnsembleSampler(nw, 4, lp)
    smp.random_state = np.random.RandomState(3).get_state()
    p0 = np.clip(best[np.arange(nw) % 8] + 1e-3 * np.random.default_rng(4).standard_normal((nw, 4)), 0, 1)
    smp.run_mcmc(p0, 4000, progress=False)
    cu = smp.get_chain(discard=1500, thin=5, flat=True)
    full = np.column_stack([cu, np.tile(uf, (len(cu), 1))])
    ch = fr.from_unit(full)[:, :4]
    np.save(CHAIN, ch)
    lab = ["Omega_abs", "phi_b_deg", "S", "bar_frac"]
    phys = ch.copy()
    phys[:, 2:4] = np.exp(phys[:, 2:4])
    q = np.percentile(phys, [16, 50, 84], axis=0)
    print(f"{fr.FAM['label']} run {fr.RUN}: T1 {T1:.2f} ({GRID}), tau {TAU}; conditional posterior at the standard frame {STANDARD} "
          f"({len(ch):,} samples; acceptance {np.mean(smp.acceptance_fraction):.2f}):")
    for i, k in enumerate(lab):
        print(f"   {k:10s} {q[1, i]:7.3f} ({q[0, i]:.3f}-{q[2, i]:.3f})")
    print(f"   share Omega < 30: {np.mean(phys[:, 0] < 30):.2f}; bar_frac < 0.7: {np.mean(phys[:, 3] < 0.7):.2f}")
    emu_max = max(lp(c) for c in cu[::50])
    print(f"   emulated ln L: max on the standard-frame slice {emu_max:.2f}; max over the design (any frame) {y.max():.2f}")
    rng = np.random.default_rng(SEED)
    pick = rng.choice(len(ch), N_DRAW, replace=False)
    d = pd.DataFrame(ch[pick], columns=["Omega_abs", "phi_b_deg", "lnS", "lnf"])
    d.insert(0, "draw", np.arange(N_DRAW))
    d["lnL_emulated"] = [lp(cu[i]) for i in pick]
    for k, v in STANDARD.items():
        d[k] = v
    d.to_csv(DRAWS, index=False)
    print(d.assign(S=np.exp(d.lnS), bar_frac=np.exp(d.lnf))[["draw", "Omega_abs", "phi_b_deg", "S", "bar_frac", "lnL_emulated"]].round(3).to_string(index=False))


def run_draw(k, threads):
    out_file = fr.RUNS / f"x1_standard_frame_draw_{k:02d}.npz"
    if out_file.exists():
        print(f"draw {k}: exists", flush=True)
        return
    agama.setUnits(mass=1, length=1, velocity=1)
    agama.setNumThreads(threads)
    p = pd.read_csv(DRAWS).set_index("draw").loc[k]
    O = fr.Observed()
    observe.FRAME = dict(galcen_distance=STANDARD["R0"], z_sun=fr.Z_SUN, galcen_v_sun=(STANDARD["U_sun"], STANDARD["V_sun"], STANDARD["W_sun"]))
    o = O.obs
    stars = np.column_stack(observe.to_galactocentric(o["l"], o["b"], o["d"], o["pml"], o["pmb"], o["vlos"]))
    ic = ssl.rotate_z(stars, np.radians(p.phi_b_deg))
    ssl.ACCURACY = old.ACCURACY
    pot = ssl.bar_aligned_potential(float(np.exp(p.lnf)), float(np.exp(p.lnS)), fr.GALAXY)
    Om = -abs(float(p.Omega_abs))
    t0 = time.time()
    keep = np.flatnonzero(O.keep)
    rapo1 = np.full(len(stars), np.inf)
    for a in range(0, len(keep), 5000):
        s = keep[a:a + 5000]
        orbs = agama.orbit(potential=pot, ic=ic[s], time=1.0 / ssl.TIME_UNIT_GYR, trajsize=1001, Omega=Om, accuracy=ssl.ACCURACY, **ssl.ORBIT_KW)
        rapo1[s] = [np.sqrt((tr[:, :3] ** 2).sum(1)).max() for tr in orbs[:, 1]]
    sel = keep[rapo1[keep] < bx.RAPO_MAX]
    print(f"draw {k}: Omega {p.Omega_abs:.2f}, phi_b {p.phi_b_deg:.2f}, S {np.exp(p.lnS):.3f}, bar_frac {np.exp(p.lnf):.3f}; "
          f"{len(sel):,} of {len(keep):,} stars with 1 Gyr r_apo < {bx.RAPO_MAX} ({time.time() - t0:.0f} s)", flush=True)
    nt = int(round(bx.T_LONG / bx.DT)) + 1
    t = np.linspace(0, bx.T_LONG, nt)
    rows = []
    for a in range(0, len(sel), bx.CHUNK):
        s = sel[a:a + bx.CHUNK]
        orbs = agama.orbit(potential=pot, ic=ic[s], time=bx.T_LONG / ssl.TIME_UNIT_GYR, trajsize=nt, Omega=Om, accuracy=ssl.ACCURACY, **ssl.ORBIT_KW)
        tr = np.stack(orbs[:, 1])
        del orbs
        tab = bx.analyse_chunk(tr, t, s)
        tab[:, bx.COLS.index("R_apo_1gyr")] = np.nan                        # not the run's 1 Gyr table here
        rows.append(tab)
        del tr
        if a == 0 or (a // bx.CHUNK) % 5 == 4:
            print(f"draw {k}: {a + len(s)}/{len(sel)} orbits, {time.time() - t0:.0f} s", flush=True)
    tab = np.vstack(rows).astype(np.float32)
    np.savez(out_file, table=tab, cols=np.array(bx.COLS), params=np.array([p.Omega_abs, p.phi_b_deg, p.lnS, p.lnf]),
             frame=np.array([STANDARD[k_] for k_ in ("R0", "U_sun", "V_sun", "W_sun")]), rapo1=rapo1[sel].astype(np.float32),
             T_Gyr=bx.T_LONG, dt_Gyr=bx.DT, tol=bx.TOL, rapo_max=bx.RAPO_MAX, drift_max=bx.DRIFT_MAX, n_apo=bx.N_APO, a_disc=bx.A_DISC)
    print(f"draw {k}: done, {len(sel)} orbits in {time.time() - t0:.0f} s -> {out_file}", flush=True)


def summary():
    d = pd.read_csv(DRAWS).set_index("draw")
    rows = []
    for k in d.index:
        f = fr.RUNS / f"x1_standard_frame_draw_{k:02d}.npz"
        if not f.exists():
            print(f"draw {k}: missing")
            continue
        z = np.load(f)
        cand, reg, x1, g = bx.classify(z["table"], list(z["cols"]))
        Ra = g("R_apo")[x1]
        cut, nrem = main_body_cut(Ra)
        Rm = Ra[Ra < cut]
        r = dict(draw=k, Omega=d.loc[k, "Omega_abs"], phi_b=d.loc[k, "phi_b_deg"], S=np.exp(d.loc[k, "lnS"]), bar_frac=np.exp(d.loc[k, "lnf"]),
                 n_integrated=len(z["table"]), n_cand=int(cand.sum()), n_regular=int(reg.sum()), n_x1=int(x1.sum()), second_peak_cut=cut,
                 n_removed=nrem, **{f"p{q:g}": float(np.percentile(Rm, q)) for q in PCTS}, x1_max=float(Rm.max()))
        rows.append(r)
        print(f"draw {k:2d}: Om {r['Omega']:5.2f} phi {r['phi_b']:5.2f} S {r['S']:.2f} f {r['bar_frac']:.2f} | {r['n_integrated']} -> cand {r['n_cand']} "
              f"-> regular {r['n_regular']} -> x1 {r['n_x1']} (second peak cut {cut:.1f}, removed {nrem}) | p99 {r['p99']:.2f}, p99.5 {r['p99.5']:.2f}, "
              f"p98 {r['p98']:.2f}, p95 {r['p95']:.2f}", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(fr.OUT / "dynamical_length_standard_frame_summary.csv", index=False)
    for q in PCTS:
        v = np.percentile(df[f"p{q:g}"], [16, 50, 84])
        print(f"over {len(df)} draws of the standard-frame conditional posterior: p{q:g} = {v[1]:.2f} (16-84% {v[0]:.2f}-{v[2]:.2f}); "
              f"range {df[f'p{q:g}'].min():.2f}-{df[f'p{q:g}'].max():.2f}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--conditional", action="store_true")
    ap.add_argument("--draw", type=int)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--summary", action="store_true")
    a = ap.parse_args()
    if a.conditional:
        conditional()
    if a.draw is not None:
        run_draw(a.draw, a.threads)
    if a.summary:
        summary()


if __name__ == "__main__":
    main()
