"""x1 orbits and the bar's dynamical length R_x1 of the ADOPTED final model (Hunter+24 bar4 + v_c scale, Decision (user) 2026-12-09), for
the final-model corner figure (user, 2026-12-11: "an x-y view of the classified x1 orbits that tells us the bar dynamical length").

Point: the design point of run gaia_dr4_mira_lmcw0686_hunter24_bar4_vc_phib15to30 closest to the adopted posterior median, distance measured
in units of each parameter's 16-84% half-width (chain chain_sym_r0.3_z2_dz2_B_vc_scale_free_with_potential_bar_prior.npy).
Pipeline: exactly the adopted dynamical-length pipeline (bar_x1_regular_and_shape_filter_dr4_frame8.py, user 2026-12-06): every log P <= 2.6
star whose 1 Gyr r_apo < 7 kpc (freq_NNNN.npz of the run) re-integrated for 10 Gyr at 1 Myr from the run's own initial condition (stored 6D of
the observed file rotated by +phi_b, Omega = -|Omega_b|) in the point's potential (dr4_h24_bar4_vc_search.potential: Hunter+24 trial family
x vc_scale^2); the same per-orbit analysis (analyse_chunk: complex-signal frequencies, Valluri drift on the 5 Gyr halves, Petersen k-means
shape windows), classify (tol 0.1, drift <= -1.2, >= 90% x1 windows), second-peak removal (x1_main_body.main_body_cut), R_x1 = p99 of the
x1 R_apo (L_PCT).
Output: ~/mira_dr4_runs/<run>/x1_filter_NNNN.npz (per-orbit table), results/<run>/x1_adopted_model_point.json
Run: python scripts/bar_x1_dynamical_length_adopted_hunter24_vc_model.py [--threads 6] [--vc-fixed-at-1]
     (--vc-fixed-at-1: the S_Vc = 1 chain -> results/<run>/x1_vc_fixed_at_1_model_point.json; user 2026-12-14)
"""
import argparse
import json
import time

import numpy as np
import pandas as pd
import agama

import steady_state_likelihood as ssl
import test1_nbody_qmc as old
import dr4_h24_bar4_vc_search as vc
from bar_x1_regular_and_shape_filter_dr4_frame8 import analyse_chunk, classify, lengths, COLS, T_LONG, DT, CHUNK, RAPO_MAX, L_PCT
from x1_main_body import main_body_cut

CHAIN = vc.OUT / "chain_sym_r0.3_z2_dz2_B_vc_scale_free_with_potential_bar_prior.npy"
# the same fit with S_Vc fixed at 1 (user, 2026-12-14: "another version of the corner plots and pattern speed/bar length comparison plot with
# our final version of the posterior without Vc rescaling")
CHAIN_VC1 = vc.OUT / "chain_sym_r0.3_z2_dz2_B_vc_scale_fixed_at_1_with_potential_bar_prior.npy"
POINT_JSON = {CHAIN.name: "x1_adopted_model_point.json", CHAIN_VC1.name: "x1_vc_fixed_at_1_model_point.json"}


def pick_point(chain=CHAIN, force_idx=None):
    ch = np.load(chain).astype(float)                                   # Omega, phi_b, S, bar_frac, vc_scale
    q = np.percentile(ch, [16, 50, 84], axis=0)
    half = 0.5 * (q[2] - q[0])
    if np.any(half <= 0):                  # a fixed column (S_Vc = 1): measure its distance in the free chain's half-width instead
        qf = np.percentile(np.load(CHAIN).astype(float), [16, 84], axis=0)
        half = np.where(half > 0, half, 0.5 * (qf[1] - qf[0]))
    d = pd.read_csv(vc.OUT / "design.csv")
    X = np.column_stack([d.Omega_abs, d.phi_b_deg, np.exp(d.lnS), np.exp(d.lnf), d.vc_scale])
    dist = np.sqrt(np.sum(((X - q[1]) / half) ** 2, axis=1))
    k = int(np.argmin(dist)) if force_idx is None else int(np.flatnonzero(d.idx.values == force_idx)[0])
    row = d.iloc[k]
    ev = pd.read_csv(vc.OUT / "evals_sym.csv")
    col = [c for c in ev.columns if c.startswith("chi2_B") and "r0.3_z2_dz2" in c][0]
    e = ev.set_index("idx")[col]
    return int(row.idx), row, float(dist[k]), float(e.loc[int(row.idx)] - e.min()), q


def x1_table(idx, p, threads):
    """10 Gyr re-integration + per-orbit analysis at design point idx (row p of design.csv); cached in x1_filter_NNNN.npz."""
    out_file = vc.RUNS / f"x1_filter_{idx:04d}.npz"
    if out_file.exists():
        return out_file
    agama.setUnits(mass=1, length=1, velocity=1)
    agama.setNumThreads(threads)
    D = vc.Data()
    ic = ssl.rotate_z(D.stars, np.radians(float(p.phi_b_deg)))
    f = np.load(vc.RUNS / f"freq_{idx:04d}.npz")
    c = list(f["cols"])
    sel = np.flatnonzero(D.keep & (f["table"][:, c.index("r_apo")] < RAPO_MAX))
    pot = vc.potential(dict(lnf=p.lnf, lnS=p.lnS, vc_scale=p.vc_scale))
    nt = int(round(T_LONG / DT)) + 1
    t = np.linspace(0, T_LONG, nt)
    t0 = time.time()
    rows = []
    for s0 in range(0, len(sel), CHUNK):
        s = sel[s0:s0 + CHUNK]
        orbs = agama.orbit(potential=pot, ic=ic[s], time=T_LONG / ssl.TIME_UNIT_GYR, trajsize=nt, Omega=-abs(float(p.Omega_abs)),
                           accuracy=old.ACCURACY, **ssl.ORBIT_KW)
        tr = np.stack(orbs[:, 1])
        del orbs
        rows.append(analyse_chunk(tr, t, s))
        del tr
        print(f"idx {idx}: {s0 + len(s)}/{len(sel)} orbits, {time.time() - t0:.0f} s", flush=True)
    np.savez(out_file, table=np.vstack(rows).astype(np.float32), cols=np.array(COLS),
             params=np.array([p.Omega_abs, p.phi_b_deg, p.lnS, p.lnf, p.vc_scale]), T_Gyr=T_LONG, dt_Gyr=DT)
    print(f"wrote {out_file} ({len(sel)} orbits, {time.time() - t0:.0f} s)")
    return out_file


def x1_length(out_file):
    """Classify the cached per-orbit table and return the x1 main body and its lengths (R_x1 = L['p99'])."""
    d = np.load(out_file)
    T, c = d["table"], list(d["cols"])
    cand, reg, x1, g = classify(T, c)
    Ra = g("R_apo")
    cut, nrem = main_body_cut(Ra[x1])
    keep_x1 = x1 & (Ra < cut)
    L = lengths(Ra[keep_x1])
    return T, c, cand, reg, x1, cut, nrem, keep_x1, L


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument("--vc-fixed-at-1", action="store_true", help="use the S_Vc = 1 chain (CHAIN_VC1)")
    # 2026-12-14, S_Vc = 1 chain: the nearest point (idx 306, 1.98 half-widths) has S_A 0.83 vs the median 1.08 and chi2 +91.6 above the
    # run's best; idx 973 is as near (2.08), the run's best point, and nearer in (S_L, S_A) (1.07 vs 1.75 half-widths) -> --idx 973
    ap.add_argument("--idx", type=int, default=None, help="use this design point instead of the nearest one")
    a = ap.parse_args()
    chain = CHAIN_VC1 if a.vc_fixed_at_1 else CHAIN
    out_json = vc.OUT / POINT_JSON[chain.name]
    idx, p, dist, dchi2, q = pick_point(chain, a.idx)
    print(f"adopted posterior median: Omega {q[1, 0]:.2f}, phi {q[1, 1]:.1f}, S {q[1, 2]:.3f}, bar_frac {q[1, 3]:.3f}, vc {q[1, 4]:.4f}")
    print(f"closest design point idx {idx}: Omega {p.Omega_abs:.2f}, phi {p.phi_b_deg:.1f}, S {np.exp(p.lnS):.3f}, bar_frac {np.exp(p.lnf):.3f}, "
          f"vc {p.vc_scale:.4f}; distance {dist:.2f} half-widths; chi2 above the run's best {dchi2:.1f}")
    out_file = x1_table(idx, p, a.threads)
    T, c, cand, reg, x1, cut, nrem, keep_x1, L = x1_length(out_file)
    res = dict(idx=idx, Omega_abs=float(p.Omega_abs), phi_b_deg=float(p.phi_b_deg), S=float(np.exp(p.lnS)), bar_frac=float(np.exp(p.lnf)),
               vc_scale=float(p.vc_scale), distance_half_widths=dist, dchi2_from_best=dchi2, n_orbits=int(len(T)), n_candidates=int(cand.sum()),
               n_regular=int(reg.sum()), n_x1=int(x1.sum()), second_peak_cut_kpc=(None if not np.isfinite(cut) else cut), n_removed=nrem,
               n_x1_main=int(keep_x1.sum()), R_x1_p99=L["p99"], R_x1_p995=L["p995"], R_x1_max=L["max"],
               x1_stars=[int(s) for s in T[keep_x1, 0]])
    res["chain"] = chain.name
    res["chosen_by"] = "nearest design point" if a.idx is None else f"--idx {a.idx} (forced; see the comment at --idx)"
    json.dump(res, open(out_json, "w"), indent=1)
    print(f"orbits {len(T):,}: bar candidates {cand.sum():,}, regular {reg.sum():,}, x1 {x1.sum():,}; second-peak cut "
          f"{'none' if not np.isfinite(cut) else f'{cut:.1f} kpc'} (removed {nrem}); x1 main body {keep_x1.sum():,}: "
          f"R_x1 = p{L_PCT} {L['p99']:.2f} kpc (p99.5 {L['p995']:.2f}, max {L['max']:.2f}) -> {out_json}")


if __name__ == "__main__":
    main()
