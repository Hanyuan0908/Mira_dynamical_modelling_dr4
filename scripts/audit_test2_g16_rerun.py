"""Independent audit of the 25-galaxy G < 16 Test 2 re-run (user, 2026-12-01: "check if this run was done correctly").

Written on the laptop, from the files the workstation pushed to git only (the libraries and mocks are on the portable
drive). It does not reuse summarise_test2_g16_rerun.py. Per run (results/test2_<g>_sf_12p5pct_g16_axifix/):
  1. Configuration (run_meta.json) against the agreed pipeline (PROGRESS 2026-11-05 + the user's G < 16 decision of
     2026-11-26): mock <g>_mock_selection_g16_sigmaDM0.271_N36k.hdf5, sigma_DM 0.271 (12.5%), the focused 257-point
     design, cadence step 2 (50 Myr), Omega axis scaled by omega_truth / 26.02.
  2. The design actually evaluated (evals.csv): 257 rows, idx 0-256 (idx 0 = the truth point, kind 'truth'; 256 'qmc',
     as in the old runs and the focused design), parameters identical to the focused design with the Omega axis scaled.
     The posteriors use the 256 'qmc' rows (compare_grid_strategies.py), as before.
  3. Scores: scheme B chi2 with the sfratio selection on the default grid and on geo20 |z| < 2, finite at all 257
     points, with a constant N_data.
  4. Truth: N-body = the finite-difference values of the 25-galaxy table (scripts/plot_rotation_curves_mocks_vs_milky_way.py,
     NB, PROGRESS 2026-11-21); Auriga = results/au<N>_ground_truth.json. Truth inside the design's Omega box; the best
     evaluated point not on the box's Omega edge.
  5. T1 recomputed from results/chi2_jitter_per_grid_<g>_g16_axifix.csv (41 runs per grid; T1 = std(chi2 - chi2_run0))
     and compared with the T1 the posterior used (grid_strategies.csv); N_data of the jitter equal to the run's.
  6. Omega_b posterior at T1 (grid_strategies.csv): bias and coverage recomputed against the independent truth.
  7. Emulator: leave-one-out rms of the tempered logL at the top 32 points (emulator_results_*.json).
Also: the trial-family check of all 25 (results/trial_family_check_after_axi_rebuild.csv).
Usage: python audit_test2_g16_rerun.py  ->  results/audit_test2_g16_rerun.csv and a printed report
"""
import json
import re

import numpy as np
import pandas as pd

from common import ROOT, RESULTS_DIR

B = "fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024"
GEO = "_geo20_z2_dz2"
OMEGA_REF = 26.02
NB_FD = {"2": 43.90, "2.375": 40.87, "2.625": 40.21, "3": 38.67, "3.375": 36.83, "3.625": 34.79, "4": 33.28,
         "4.5": 32.07, "5": 30.60, "5.5": 28.21, "6.25": 26.58, "7": 25.20}
AURIGA = [5, 9, 10, 12, 14, 17, 18, 20, 22, 24, 26, 27, 28]


def galaxies():
    out = [(f"t{t}", "nbody" if t == "7" else f"nbody_t{t}", NB_FD[t]) for t in NB_FD]
    out += [(f"au{h}", f"au{h}", float(json.load(open(RESULTS_DIR / f"au{h}_ground_truth.json"))["Omega_p_kms_kpc"]))
            for h in AURIGA]
    return out


def main():
    design = pd.read_csv(RESULTS_DIR / "test1_nbody_qmc_focused" / "design.csv").sort_values("idx").set_index("idx")
    fam = pd.read_csv(RESULTS_DIR / "trial_family_check_after_axi_rebuild.csv").set_index("galaxy")
    rows, problems = [], []
    for tag, g, truth in galaxies():
        run = f"test2_{tag}_sf_12p5pct_g16_axifix"
        d = RESULTS_DIR / run
        meta = json.load(open(d / "run_meta.json"))
        r = dict(galaxy=g, run=run, truth=truth)
        bad = []
        # 1. configuration
        if meta["mock"] != f"{g}_mock_selection_g16_sigmaDM0.271_N36k.hdf5":
            bad.append(f"mock {meta['mock']}")
        if abs(meta["sigma_DM"] - 0.271) > 1e-6: bad.append(f"sigma_DM {meta['sigma_DM']}")
        if meta["n_points"] != 257: bad.append(f"n_points {meta['n_points']}")
        if meta["design"] != "results/test1_nbody_qmc_focused/design.csv": bad.append(f"design {meta['design']}")
        if meta["cadence_step"] != 2: bad.append(f"cadence_step {meta['cadence_step']}")
        if abs(meta["omega_scale"] - meta["omega_truth"] / OMEGA_REF) > 1e-9: bad.append("omega_scale != omega_truth/26.02")
        r["scale"] = meta["omega_scale"]
        # 2. the design evaluated
        ev = pd.read_csv(d / "evals.csv")
        q = ev.set_index("idx").sort_index()
        r["n_qmc"] = int((ev.kind == "qmc").sum())
        if sorted(q.index) != list(range(257)) or ev.kind.value_counts().to_dict() != {"qmc": 256, "truth": 1}:
            bad.append(f"rows/kinds {ev.kind.value_counts().to_dict()}")
        dd = design.loc[q.index]
        dev = max(float(np.max(np.abs(q.Omega_abs - dd.Omega_abs * meta["omega_scale"]))),
                  *(float(np.max(np.abs(q[c] - dd[c]))) for c in ("phi_b_deg", "S", "bar_frac")))
        r["max_design_deviation"] = dev
        if dev > 1e-6: bad.append(f"design deviation {dev:.2g}")
        # 3. scores
        for lab, col in (("default", f"chi2_{B}_sfratio"), ("geo20", f"chi2_{B}_sfratio{GEO}")):
            if col not in q:
                bad.append(f"missing {col}"); continue
            nfin = int(np.isfinite(q[col]).sum())
            nd = q[col.replace("chi2_", "ndata_")]
            r[f"n_finite_{lab}"] = nfin
            r[f"ndata_{lab}"] = int(nd.mode().iloc[0])
            if nfin != 257: bad.append(f"{lab}: {257 - nfin} non-finite chi2")
            if nd.nunique() != 1: bad.append(f"{lab}: N_data varies ({sorted(nd.unique())[:4]})")
        # 4. truth and box
        qq = q[q.kind == "qmc"]
        lo, hi = qq.Omega_abs.min(), qq.Omega_abs.max()
        r["box_lo"], r["box_hi"] = lo, hi
        r["truth_pos_in_box"] = (truth - lo) / (hi - lo)
        if not lo < truth < hi: bad.append(f"truth {truth} outside the box {lo:.1f}-{hi:.1f}")
        ib = qq[f"chi2_{B}_sfratio"].idxmin()
        r["best_Omega_pos_in_box"] = (q.Omega_abs[ib] - lo) / (hi - lo)
        if not 0.02 < r["best_Omega_pos_in_box"] < 0.98: bad.append("best evaluated point on the Omega edge")
        if abs(meta["omega_truth"] - truth) / truth > 0.02:
            r["note"] = f"box centred on {meta['omega_truth']:.2f} (ground-truth file), truth used {truth:.2f}"
        # 5. T1 from the jitter runs vs the T1 used; 6. posterior
        jit = pd.read_csv(RESULTS_DIR / f"chi2_jitter_per_grid_{g}_g16_axifix.csv")
        gs = pd.read_csv(d / "grid_strategies.csv").set_index("tag")
        for lab, gname, tg in (("default", "default", "default"), ("geo20", "geo20 |z|<2", GEO)):
            j = jit[jit.grid == ("default" if lab == "default" else GEO)]
            j = j.sort_values("run")
            if len(j) != 41: bad.append(f"{lab}: {len(j)} jitter runs, not 41")
            t1 = float(np.std(j.chi2.values[1:] - j.chi2.values[0], ddof=1))
            r[f"T1_{lab}_recomputed"] = t1
            if tg not in gs.index:
                bad.append(f"{lab}: no posterior row"); continue
            row = gs.loc[tg]
            r[f"T1_{lab}_used"] = float(row.T1)
            if abs(t1 - row.T1) / row.T1 > 1e-6: bad.append(f"{lab}: T1 recomputed {t1:.3f} vs used {row.T1:.3f}")
            if int(j.ndata.iloc[0]) != int(row.N_data): bad.append(f"{lab}: jitter N_data {j.ndata.iloc[0]} vs {row.N_data}")
            p16, p50, p84 = float(row.Om_p16), float(row.Om_p50), float(row.Om_p84)
            r[f"Om_{lab}"] = p50
            r[f"bias_{lab}_pct"] = 100 * (p50 - truth) / truth
            r[f"width_{lab}_pct"] = 100 * (p84 - p16) / p50
            r[f"inside_{lab}"] = bool(p16 <= truth <= p84)
            r[f"bias_{lab}_reported_pct"] = float(row.Om_bias_pct)
            if abs(r[f"bias_{lab}_pct"] - row.Om_bias_pct) > 0.05:
                bad.append(f"{lab}: bias recomputed {r[f'bias_{lab}_pct']:+.2f}% vs reported {row.Om_bias_pct:+.2f}%")
            r[f"loo_{lab}"] = float(row.loo_rms_tempered)
            r[f"f_{lab}"] = float(row.f_p50)
        # family
        r["check_family"] = float(fam.loc[g, "check_family"])
        if r["check_family"] > 1e-12: bad.append(f"check_family {r['check_family']:.2g}")
        r["problems"] = "; ".join(bad)
        rows.append(r)
    df = pd.DataFrame(rows)
    df.to_csv(RESULTS_DIR / "audit_test2_g16_rerun.csv", index=False)
    pd.set_option("display.width", 250)
    print(f"{'galaxy':13s} {'cfg+design+scores':18s} {'T1 def/geo (recomp=used)':26s} {'truth':>6s} {'Om def':>6s} {'bias':>6s} {'in':>3s} {'Om geo':>6s} {'bias':>6s} {'in':>3s} {'loo d/g':>9s} {'f50 def':>7s}  problems")
    for _, r in df.iterrows():
        print(f"{r.galaxy:13s} {'OK' if not r.problems else 'see right':18s} {r.T1_default_recomputed:6.2f}/{r.T1_geo20_recomputed:6.2f}{'':13s} "
              f"{r.truth:6.2f} {r.Om_default:6.2f} {r.bias_default_pct:+5.1f}% {'y' if r.inside_default else 'N':>3s} {r.Om_geo20:6.2f} "
              f"{r.bias_geo20_pct:+5.1f}% {'y' if r.inside_geo20 else 'N':>3s} {r.loo_default:4.2f}/{r.loo_geo20:4.2f} {r.f_default:7.2f}  {r.problems}"
              + (f" [{r.note}]" if isinstance(r.get('note'), str) else ""))
    for lab in ("default", "geo20"):
        for sel, name in ((df.galaxy.str.startswith("nbody"), "N-body"), (df.galaxy.str.startswith("au"), "Auriga"), (df.galaxy.notna(), "all 25")):
            s = df[sel]
            print(f"{lab:8s} {name:7s}: mean bias {s[f'bias_{lab}_pct'].mean():+.1f}%, rms {np.sqrt((s[f'bias_{lab}_pct'] ** 2).mean()):.1f}%, "
                  f"median width {s[f'width_{lab}_pct'].median():.1f}%, truth inside {int(s[f'inside_{lab}'].sum())}/{len(s)}")
    print("runs with problems:", int((df.problems != "").sum()), "of", len(df))


if __name__ == "__main__":
    main()
