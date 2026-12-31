"""Data against model: the azimuthal Fourier moments of the Mira velocity field, ring by ring, against those of the orbit library at the
posterior median (collaborator HWR on the 2026-12-26 draft: "Fig. XXX to be created? compares the Fourier amplitudes of the data with those
of the library at the posterior median, as functions of radius ... perhaps say which moments and radii the model reproduces, and where it
fails"; user, 2026-12-31: "Make a Data-versus-model Fourier figure and we see before taking any actions").

Final-catalogue sample (38,303 Miras; dr4_h24_bar4_vc_final_catalogue_sample.py), 0.3 kpc rings inside 6 kpc, one |z| < 2 layer, scheme B,
symmetrised library.
- Posterior median of the S_Vc = 1 chain with the potential-bar prior (the paper's headline fit): the final sample is integrated once at it
  (as the search: potential(p), rotate_z(phi_b), dense_pass n_snap 1001, thin_to 21) and scored with the symmetrised library
  (score_traj(sym=True)); trajectories cached in <RUNS>/final_catalogue/posterior_median_traj.npy.
- Data: the 300-bootstrap fit of the data (Data()), rotated to the posterior median's bar frame, with the bootstrap errors (diagonal).
- Also drawn: the best design point overall (idx 47, the slow / weak mode that the prior excludes), its stored symmetrised library
  coefficients rotated from its own bar frame (phi_b 26.5) into the median's (T(a) T(b) = T(a + b) is checked).
- Fitted terms: <v_R>, sigma_R^2, sigma_phi^2 at m = 2, 4 (cos, sin) and <v_phi> at m = 0, 2, 4; the m = 0 terms of <v_R>, sigma_R^2 and
  sigma_phi^2 are not in the chi2 and are drawn in grey.
- Numbers: the chi2 of each ring (17 terms, full covariance, Hartlap factor) for both models; the diagonal pull^2 summed over rings for
  each term.
Usage: python plot_data_versus_model_fourier_moments_by_ring.py
Output: figures/data_versus_model_fourier_moments_by_ring_final_catalogue_posterior_median.png,
        results/data_versus_model_fourier_moments_by_ring_final_catalogue_posterior_median.{txt,npz}
"""
import numpy as np
import matplotlib.pyplot as plt

import dr4_h24_bar4_vc_final_catalogue_sample as FC
import dr4_h24_bar4_vc_search as S
import test1_nbody_qmc_focused_fourier_stars as fs
from test1_nbody_qmc_focused_fourier_stars import rotation
from common import ROOT, RESULTS_DIR, set_style, savefig

TAG = "_r0.3_z2_dz2"
OUT = ROOT / "results" / "data_versus_model_fourier_moments_by_ring_final_catalogue_posterior_median"
FIG = "data_versus_model_fourier_moments_by_ring_final_catalogue_posterior_median"
ROWS = [(0, r"$\langle v_R\rangle$", "km s$^{-1}$", 1.0), (1, r"$\langle v_\phi\rangle$", "km s$^{-1}$", 1.0),
        (3, r"$\sigma_R^2$", r"$10^3$ km$^2$ s$^{-2}$", 1e-3), (4, r"$\sigma_\phi^2$", r"$10^3$ km$^2$ s$^{-2}$", 1e-3)]
COLS = ["$m=0$", r"$\cos 2\phi$", r"$\sin 2\phi$", r"$\cos 4\phi$", r"$\sin 4\phi$"]


def main():
    FC.use_new()
    L = []
    ch = np.load(FC.NEW_OUT / "chain_sym_r0.3_z2_dz2_B_vc_scale_fixed_at_1_with_potential_bar_prior.npy")
    med = np.median(ch, axis=0)
    p = dict(Omega_abs=float(med[0]), phi_b_deg=float(med[1]), lnS=float(np.log(med[2])), lnf=float(np.log(med[3])), vc_scale=1.0)
    L.append(f"posterior median (S_Vc = 1 + prior): Omega_b {med[0]:.3f}, phi_b {med[1]:.3f}, S_L {med[2]:.4f}, S_A {med[3]:.4f}")
    Dd = S.Data()
    cache = FC.NEW_RUNS / "posterior_median_traj.npy"
    if cache.exists():
        traj = np.load(cache)
    else:
        st, _, _ = FC.maps()
        traj = FC.integrate_point(st, p)[0]
        np.save(cache, traj)
    res = S.score_traj(Dd, traj, p, sym=True)
    m_med = res[f"coef{TAG}"].astype(float)
    L.append(f"posterior median: chi2 (B, symmetrised) {res[f'chi2_B{TAG}']:.2f} for {int(res[f'ndata_B{TAG}'])} terms")

    D = Dd.data[TAG]
    nb = D["nb"]
    T = rotation(p["phi_b_deg"] - S.BAR_ANGLE_DEG)
    cd = (D["cd0f"] @ T.T).reshape(nb, 6, fs.NK)
    cov = np.einsum("ij,bjk,lk->bil", T, D["cov0"], T)
    err = np.sqrt(np.einsum("bii->bi", cov)).reshape(nb, 6, fs.NK)
    # slow-mode design point, rotated into the median's frame
    ev = S.pd.read_csv(FC.NEW_OUT / "evals_sym.csv")
    i47 = int(ev.loc[ev[f"chi2_B{TAG}"].idxmin(), "idx"])
    phi47 = float(ev.loc[ev.idx == i47, "phi_b_deg"].iloc[0])
    a, b = 3.1, -1.7
    assert np.allclose(rotation(a) @ rotation(b), rotation(a + b), atol=1e-10)
    m47 = np.load(FC.NEW_RUNS / f"sym_{i47:04d}.npz")[f"coef{TAG}"].astype(float)
    m47r = (m47.reshape(nb, -1) @ rotation(p["phi_b_deg"] - phi47).T).reshape(nb, 6, fs.NK)
    L.append(f"slow-mode best point idx {i47}: chi2 {float(ev.loc[ev.idx == i47, f'chi2_B{TAG}'].iloc[0]):.2f} (its own frame, phi_b {phi47:.2f})")

    # per-ring chi2 (scheme B, full covariance, Hartlap) and per-term diagonal pulls
    spec = S.SCHEMES["B"]
    idx = [f * fs.NK + k for f, t in spec.items() for k in t]
    h = (fs.N_BOOT - len(idx) - 2) / (fs.N_BOOT - 1)
    valid = D["ok"] & np.all(np.isfinite(cd), axis=(1, 2)) & np.all(np.isfinite(m_med), axis=(1, 2))
    fs.set_grid(*D["gargs"])
    edges = fs.RING_EDGES[: D["n_ring"] + 1]
    rc = 0.5 * (edges[1:] + edges[:-1])
    fs.set_grid()
    rows = []
    for r in range(D["n_ring"]):
        if not valid[r]:
            rows.append((rc[r], np.nan, np.nan))
            continue
        c = cov[r][np.ix_(idx, idx)]
        x2 = [h * float(dv @ np.linalg.solve(c, dv)) for dv in ((cd[r] - mm[r]).reshape(-1)[idx] for mm in (m_med, m47r))]
        rows.append((rc[r], *x2))
    rows = np.array(rows)
    L.append("chi2 per ring (R [kpc]: posterior median | slow mode in the median's frame):")
    L.append("  " + "; ".join(f"{R:.2f}: {a_:.1f} | {b_:.1f}" for R, a_, b_ in rows))
    L.append(f"  sums: posterior median {np.nansum(rows[:, 1]):.1f}; slow mode (median frame) {np.nansum(rows[:, 2]):.1f}")
    pulls = (cd - m_med) / err
    L.append("diagonal pull^2 summed over the 20 rings, per term (posterior median; 20 = expected):")
    names = {0: "vR", 1: "vphi", 3: "sigR2", 4: "sigphi2"}
    for f, t in spec.items():
        L.append("  " + names[f] + ": " + ", ".join(f"{fs.TERMS[k]} {np.nansum(pulls[:D['n_ring'], f, k] ** 2):.1f}" for k in t))
    np.savez(OUT.with_suffix(".npz"), R=rc, data=cd[:D["n_ring"]], err=err[:D["n_ring"]], model_median=m_med[:D["n_ring"]],
             model_slow_mode=m47r[:D["n_ring"]], chi2_ring=rows, params=np.array(list(p.values())))

    set_style()
    fig, ax = plt.subplots(4, 5, figsize=(7.1, 6.6), sharex=True)
    n = D["n_ring"]
    for i, (f, lab, unit, sc) in enumerate(ROWS):
        for k in range(fs.NK):
            a_ = ax[i, k]
            fitted = k in spec[f]
            col = "k" if fitted else "0.6"
            a_.errorbar(rc, sc * cd[:n, f, k], yerr=sc * err[:n, f, k], fmt="o", ms=2.2, lw=0.7, color=col, zorder=3)
            a_.plot(rc, sc * m_med[:n, f, k], "-", color="tab:blue" if fitted else "0.7", lw=1.3, zorder=4)
            a_.plot(rc, sc * m47r[:n, f, k], "--", color="tab:orange" if fitted else "0.8", lw=1.0, zorder=2)
            a_.axhline(0, color="0.85", lw=0.5, zorder=0)
            if not fitted:
                a_.set_facecolor("0.96")
                a_.text(0.5, 0.92, "not fitted", transform=a_.transAxes, ha="center", va="top", fontsize=6.5, color="0.5")
            else:
                a_.text(0.97, 0.06, rf"$\Sigma$pull$^2$ {np.nansum(pulls[:n, f, k] ** 2):.0f}", transform=a_.transAxes, ha="right",
                        va="bottom", fontsize=6.0, color="0.25")
            a_.tick_params(labelsize=6.5)
            if i == 0:
                a_.set_title(COLS[k], fontsize=8)
            if k == 0:
                a_.set_ylabel(f"{lab}\n[{unit}]", fontsize=7.5)
            if i == 3:
                a_.set_xlabel(r"$R$ [kpc]", fontsize=8)
    from matplotlib.lines import Line2D
    h_ = [Line2D([], [], color="k", marker="o", ls="", ms=3, label="Gaia DR4 Miras"),
          Line2D([], [], color="tab:blue", lw=1.3, label=rf"model, posterior median ($\Omega_b$ {med[0]:.1f})"),
          Line2D([], [], color="tab:orange", lw=1.0, ls="--", label=r"model, slow mode ($\Omega_b$ 27.4, $S_A$ 0.59)")]
    fig.legend(handles=h_, loc="upper center", ncol=3, fontsize=7, frameon=False, bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout(rect=(0, 0, 1, 0.965), h_pad=0.4, w_pad=0.3)
    plt.rcParams["savefig.dpi"] = 400
    savefig(fig, FIG)
    txt = "\n".join(L)
    OUT.with_suffix(".txt").write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
