"""Goodness of fit for the paper's Sect. 4 (collaborator comment on the 2026-12-26 draft: "The best-fitting model has chi2_min = XXX for XXX
data terms in XXX rings and four free parameters"), and the size of the errors that the library observation neglects (comment: "The errors of
the proper motions and line-of-sight velocities are neglected. HWR: Is that true?").

Final-catalogue run (dr4_h24_bar4_vc_final_catalogue_sample.py, 38,303 Miras), symmetrised chi2, scheme B, 0.3 kpc rings, one |z| < 2 layer.
- The potential-bar prior exactly as in dr4_h24_bar4_vc_search.posterior: r = A2 of the potential's baryon surface density (|z| < 3 kpc,
  bar-aligned, mean over the 1-4 kpc rings; tabulated on (bar_frac, S) and interpolated) over A2 of the observed Miras rotated by phi_b (same
  estimator), allowed if 0.7 <= r <= 1.3. Evaluated at every design point.
- Reported: the best design point overall and the best one the prior allows (chi2, data terms, rings = data terms / 17), their parameters,
  and the ratio r.
- Error sizes: median pmra_error, pmdec_error, e_v_los of the modelling sample, converted to km/s at the median distance, against the
  tangential-velocity error that the median distance error implies.
Usage: python best_design_point_allowed_by_potential_bar_prior.py
Output: results/best_design_point_allowed_by_potential_bar_prior.txt
"""
import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator

import dr4_h24_bar4_vc_final_catalogue_sample as FC
import dr4_h24_bar4_vc_search as S
import steady_state_likelihood as ssl
import stacked_orbit_bar_by_mode as so
from stationarity_reward_test import a2_weighted, SEL
from common import ROOT, DATA_DIR

OUT = ROOT / "results" / "best_design_point_allowed_by_potential_bar_prior.txt"
K = 4.74047


def main():
    FC.use_new()
    L = []
    ev = pd.read_csv(S.OUT / "evals_sym.csv")
    col = "chi2_B_r0.3_z2_dz2"
    F = np.linspace(0.25, 1.5, 14)
    Sg = np.linspace(0.5, 1.8, 12)
    T = np.array([[float(np.mean(so.model_a2(so.baryons(S.GALAXY, f, s), so.files_bar_angle_deg(S.GALAXY))[SEL])) for s in Sg] for f in F])
    a2pot = RegularGridInterpolator((F, Sg), T)
    Dd = S.Data()
    w = Dd.stars[Dd.keep]
    phig = np.linspace(15, 30, 61)
    a2m = np.array([np.nanmean(a2_weighted(*(lambda s: (s[:, 0], s[:, 1]))(ssl.rotate_z(w, np.radians(ph))[np.abs(w[:, 2]) < so.ZMAX]),
                                           np.ones(int((np.abs(w[:, 2]) < so.ZMAX).sum())))[SEL]) for ph in phig])
    f = np.clip(np.exp(ev.lnf.values), F[0], F[-1])
    s = np.clip(np.exp(ev.lnS.values), Sg[0], Sg[-1])
    r = a2pot(np.column_stack([f, s])) / np.interp(ev.phi_b_deg.values, phig, a2m)
    ev["ratio"] = r
    ok = (r >= 0.7) & (r <= 1.3)
    L.append(f"design points {len(ev):,}; allowed by the potential-bar prior {int(ok.sum()):,}; Miras' A2 (1-4 kpc) at phi_b 15/22.5/30: "
             f"{np.interp([15, 22.5, 30], phig, a2m).round(3).tolist()}")
    for lab, sub in [("best overall", ev), ("best allowed by the prior", ev[ok])]:
        b = sub[col].idxmin()
        nd = int(ev.loc[b, f"ndata_B_r0.3_z2_dz2"])
        L.append(f"{lab}: idx {int(ev.idx[b])}, chi2 {ev.loc[b, col]:.2f} for {nd} data terms ({nd / 17:.0f} rings of 17 terms); Omega_b "
                 f"{ev.Omega_abs[b]:.2f}, phi_b {ev.phi_b_deg[b]:.2f}, S_L {np.exp(ev.lnS[b]):.3f}, S_A {np.exp(ev.lnf[b]):.3f}, S_Vc "
                 f"{ev.vc_scale[b]:.4f}; ratio r {ev.ratio[b]:.2f}")
    top = ev[ok].nsmallest(5, col)
    L.append("  five best allowed: " + "; ".join(f"idx {int(t.idx)} chi2 {getattr(t, 'chi2_B_r0', np.nan) if False else t[col]:.1f} "
                                                f"(Omega {t.Omega_abs:.1f}, S_A {np.exp(t.lnf):.2f})" for _, t in top.iterrows()))
    # error sizes of the modelling sample
    c = pd.read_csv(DATA_DIR / "gaia_dr4_mira_candidate_catalogue_final.csv", low_memory=False,
                    usecols=["in_galactic_6d_sample", "R", "e_dm", "logp", "d_kpc", "e_d_kpc", "pmra_error", "pmdec_error", "e_v_los", "pml", "pmb"])
    m = c[c.in_galactic_6d_sample.astype(str).str.lower().eq("true") & (c.R < 8) & (c.e_dm < 0.4) & (c.logp <= 2.6)]
    d = m.d_kpc.median()
    epm = np.hypot(m.pmra_error, m.pmdec_error) / np.sqrt(2)
    vt = K * np.hypot(m.pml, m.pmb) * m.d_kpc
    L.append(f"modelling sample {len(m):,}: median d {d:.2f} kpc; median proper-motion error {epm.median():.3f} mas/yr -> "
             f"{(K * epm * m.d_kpc).median():.1f} km/s; median e_v_los {m.e_v_los.median():.1f} km/s; median tangential speed "
             f"{vt.median():.0f} km/s and its error from the distance alone {(vt * m.e_d_kpc / m.d_kpc).median():.0f} km/s "
             f"(median fractional distance error {(m.e_d_kpc / m.d_kpc).median():.3f})")
    txt = "\n".join(L)
    OUT.write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
