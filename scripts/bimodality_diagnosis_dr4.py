"""Why are there two islands (slow-weak and fast-strong) in (Omega_b, bar_frac) instead of a continuous degeneracy, and which data
signatures favour each? (user, 2026-12-07)

DR4 Miras, log P <= 2.6, solar frame fixed, regular grid (0.3 kpc rings, one |z| < 2 layer), scheme B (340 data: 20 rings x
[<v_R> m2,4 | <v_phi> m0,2,4 | sigma_R^2 m2,4 | sigma_phi^2 m2,4]).
(1) Profile: the emulated ln L (symmetrised chi2 at T1, as the final posterior without the prior) maximised over (phi_b, S, bar_frac)
    at fixed Omega_b, 20-40 -> is there a barrier between the modes, and how high; bar_frac at the profile maximum.
(2) chi2 split: for the 5 best design points (plain-library chi2 on this grid; the saved library coefficients coef_lib of
    sfratio_r0.3_z2_dz2_logp_le_2p6_NNN.npz) in each region -- slow (Omega < 29), saddle (29-31), fast (> 31) -- the chi2 of every block
    split into per-component contributions r_i (C^-1 r)_i (Hartlap-scaled; they sum to the block chi2), summed by field x m-term and by
    ring. The total is checked against the saved chi2. Delta chi2 (slow - fast) > 0: that component prefers the FAST mode.
(3) Resonance radii in each family's axisymmetric potential (bar_frac 0; the axisymmetric part is the same for every design point):
    CR (Omega_c = Omega_b), ILR (Omega_c - kappa/2), inner 4:1 (Omega_c - kappa/4), OLR (Omega_c + kappa/2) at the modes' Omega_b.
Usage: python bimodality_diagnosis_dr4.py -> results/bimodality_diagnosis_dr4.{csv,txt}, figures/dr4_bimodality_profile_chi2_split_resonances.png
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
import h5py
from scipy.optimize import minimize

import steady_state_likelihood as ssl
import test1_nbody_qmc_focused_fourier_stars as fs
import test1_gp_emulator as ge
import stationarity_ratio_prior_posteriors as srp
from rescore_symmetrized import rotation
from common import ROOT, MOCK_DIR, RESULTS_DIR, BAR_ANGLE_DEG

FAMS = {"dr4_h24": ("hunter24", "mw", "Hunter+24"), "dr4_s22": ("sormani22", "sormani22", "Sormani+22")}
B = "fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024"
TAG = "_r0.3_z2_dz2_logp_le_2p6"
MASK = ROOT / "results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8__logp_le_2p6.npy"
RUNS = Path(os.environ.get("MIRA_DR4_RUNS", Path.home() / "mira_dr4_runs"))
REGIONS = {"slow (Ω < 29)": (0, 29), "saddle (29–31)": (29, 31), "fast (Ω > 31)": (31, 99)}
FIELDS = {0: "<v_R>", 1: "<v_φ>", 3: "σ_R²", 4: "σ_φ²"}


def data():
    with h5py.File(MOCK_DIR / "gaia_dr4_mira_lmcw0686_observed_R8.hdf5", "r") as f:
        stars = np.column_stack([f[c][:] for c in ("x", "y", "z", "vx", "vy", "vz")]).astype(float)
    keep = np.load(MASK)
    n = int(keep.sum())
    boot = np.random.default_rng(fs.SEED).multinomial(n, np.full(n, 1 / n), size=fs.N_BOOT).astype(float)
    fs.set_grid(0.3, 2.0, 2.0, None)
    cd0, cov0, _, ok = fs.data_fit(stars[keep], BAR_ANGLE_DEG, boot)
    return dict(cd0f=cd0.reshape(fs.NB, -1), cov0=cov0, ok=ok, nb=fs.NB)


def split(D, cl, phi):
    """Per-component chi2 contributions (n_ring_used, 6, 5) and the total (scheme B, joint covariance, Hartlap)."""
    n_ring, spec = fs.SCHEMES[B]
    T = rotation(phi - BAR_ANGLE_DEG)
    cd = (D["cd0f"] @ T.T).reshape(D["nb"], 6, -1)
    cov = np.einsum("ij,bjk,lk->bil", T, D["cov0"], T)
    valid = D["ok"] & np.all(np.isfinite(cd), axis=(1, 2)) & np.all(np.isfinite(cl), axis=(1, 2))
    idx = [f * fs.NK + k for f, terms in spec.items() for k in terms]
    out = np.zeros((n_ring, 6, fs.NK))
    for r in range(n_ring):
        i = r * fs.NL
        if not valid[i]:
            continue
        d = (cd[i] - cl[i]).reshape(-1)
        h = (fs.N_BOOT - len(idx) - 2) / (fs.N_BOOT - 1)
        c = h * d[idx] * np.linalg.solve(cov[i][np.ix_(idx, idx)], d[idx])
        o = out[r].reshape(-1)
        o[idx] = c
    return out


def resonances(galaxy, Om):
    pot = ssl.bar_aligned_potential(0.0, 1.0, galaxy)
    R = np.linspace(0.3, 14, 2000)
    xyz = np.column_stack([R, 0 * R, 0 * R])
    vc2 = -R * pot.force(xyz)[:, 0]
    Oc = np.sqrt(np.clip(vc2, 0, None)) / R
    dO2 = np.gradient(Oc ** 2, R)
    kap = np.sqrt(np.clip(R * dO2 + 4 * Oc ** 2, 0, None))
    out = {}
    for name, f in (("ILR", Oc - kap / 2), ("inner 4:1", Oc - kap / 4), ("CR", Oc), ("OLR", Oc + kap / 2)):
        s = np.flatnonzero(np.sign(f[:-1] - Om) != np.sign(f[1:] - Om))
        out[name] = [round(float(R[j]), 2) for j in s]
    return out


def main():
    import matplotlib.pyplot as plt
    from common import set_style, savefig, BLUE_RAMP, ACCENT, INK, INK_2
    set_style()
    D = data()
    rows = []
    fig, ax = plt.subplots(2, 3, figsize=(22, 11), layout="constrained")
    for row, (case, (fam, galaxy, lab)) in enumerate(FAMS.items()):
        # (1) profile
        S = srp.load(case)
        ge.use_run(S["run"])
        u = ge.to_unit(S["tr"])
        T1 = float(np.std(S["jit"].chi2.values[1:] - S["jit"].chi2.values[0], ddof=1))
        y = -(S["chi2"] - S["chi2"].min()) / (2 * T1)
        emu = ge.Emulator(u, y)
        LO, HI = ge.from_unit(np.zeros((1, 4)))[0], ge.from_unit(np.ones((1, 4)))[0]
        oms = np.arange(max(20, LO[0]), min(40, HI[0]) + 1e-9, 0.5)
        starts = u[np.argsort(-y)[:15], 1:]
        prof, pf = [], []
        for Om in oms:
            uo = (Om - LO[0]) / (HI[0] - LO[0])
            best = None
            for s0 in starts:
                r = minimize(lambda q: -float(np.atleast_1d(emu.predict(np.r_[uo, q]))[0]), s0, method="L-BFGS-B", bounds=[(0, 1)] * 3)
                if best is None or r.fun < best.fun:
                    best = r
            prof.append(-best.fun)
            pf.append(ge.from_unit(np.r_[uo, best.x][None])[0])
        prof = np.array(prof) - max(prof)
        pf = np.array(pf)
        print(f"\n=== {lab}: emulated profile ln L(Omega_b) (symmetrised chi2, T1 {T1:.2f}), max-normalised; bar_frac / S at the maximum")
        print("   " + " ".join(f"{o:g}:{p:+.2f}(f{q[3]:.2f},S{q[2]:.2f})" for o, p, q in zip(oms[::2], prof[::2], pf[::2])))
        a = ax[row, 0]
        sc = a.scatter(oms, prof, c=pf[:, 3], cmap="viridis", vmin=0.25, vmax=1.5, s=40, zorder=3)
        a.plot(oms, prof, color=INK_2, lw=1)
        fig.colorbar(sc, ax=a, label="bar_frac at the profile maximum")
        a.set(xlabel="|Ω_b| [km/s/kpc]", ylabel="profile ln L (max over φ_b, S, bar_frac)",
              title=f"{lab}: profile ln L(Ω_b), symmetrised χ², regular grid, T1 {T1:.1f}")
        # (2) chi2 split of the best points per region (plain library coefficients on this grid)
        ev = pd.read_csv(RESULTS_DIR / f"gaia_dr4_mira_lmcw0686_{fam}_logp_le_2p6" / "evals.csv")
        ev = ev[ev.kind == "qmc"]
        col = f"chi2_{B}_sfratio{TAG}"
        reg = {}
        for rname, (lo, hi) in REGIONS.items():
            sub = ev[(ev.Omega_abs >= lo) & (ev.Omega_abs < hi)].nsmallest(5, col)
            parts = []
            for _, p in sub.iterrows():
                z = np.load(RUNS / f"gaia_dr4_mira_lmcw0686_{fam}" / f"sfratio{TAG}_{int(p.idx):03d}.npz")
                c = split(D, z["coef_lib"], float(p.phi_b_deg))
                assert abs(c.sum() - p[col]) < 1e-3 * p[col], (c.sum(), p[col])        # reproduces the saved chi2
                parts.append(c)
            reg[rname] = np.mean(parts, axis=0)
            print(f"   {rname:15s}: 5 best points: Omega {sub.Omega_abs.round(1).tolist()}, bar_frac {sub.bar_frac.round(2).tolist()}, S "
                  f"{sub.S.round(2).tolist()}; chi2 {sub[col].round(1).tolist()} (split reproduces the saved chi2)")
        names, dslow, dsad = [], [], []
        for fidx, fname in FIELDS.items():
            for k, t in enumerate(fs.TERMS):
                if reg["fast (Ω > 31)"][:, fidx, k].any():
                    names.append(f"{fname} {t}")
                    dslow.append(reg["slow (Ω < 29)"][:, fidx, k].sum() - reg["fast (Ω > 31)"][:, fidx, k].sum())
                    dsad.append(reg["saddle (29–31)"][:, fidx, k].sum() - min(reg["slow (Ω < 29)"][:, fidx, k].sum(), reg["fast (Ω > 31)"][:, fidx, k].sum()))
                    rows.append(dict(family=lab, component=f"{fname} {t}", **{f"chi2_{r}": float(v[:, fidx, k].sum()) for r, v in reg.items()}))
        tot = {r: float(v.sum()) for r, v in reg.items()}
        print(f"   mean chi2 of the 5 best: " + ", ".join(f"{r} {v:.1f}" for r, v in tot.items()))
        print("   Delta chi2 (slow - fast) by component [> 0 favours FAST]: " + ", ".join(f"{n} {d:+.1f}" for n, d in zip(names, dslow)))
        a = ax[row, 1]
        yy = np.arange(len(names))
        a.barh(yy, dslow, color=[BLUE_RAMP[5] if d > 0 else ACCENT for d in dslow])
        a.axvline(0, color=INK_2, lw=0.8)
        a.set_yticks(yy, names, fontsize=8)
        a.invert_yaxis()
        a.set(xlabel="Δχ² = χ²(slow) − χ²(fast)   (blue > 0: favours FAST; orange < 0: favours SLOW)",
              title=f"{lab}: which signatures favour which mode (mean of the 5 best points per mode)")
        # per ring
        n_ring = reg["fast (Ω > 31)"].shape[0]
        Rc = 0.5 * (fs.RING_EDGES[:n_ring] + fs.RING_EDGES[1:n_ring + 1])
        dR = reg["slow (Ω < 29)"].sum(axis=(1, 2)) - reg["fast (Ω > 31)"].sum(axis=(1, 2))
        a = ax[row, 2]
        a.bar(Rc, dR, width=0.27, color=[BLUE_RAMP[5] if d > 0 else ACCENT for d in dR])
        a.axhline(0, color=INK_2, lw=0.8)
        om_s = float(ev[ev.Omega_abs < 29].nsmallest(5, col).Omega_abs.median())
        om_f = float(ev[ev.Omega_abs > 31].nsmallest(5, col).Omega_abs.median())
        for om, ls, nm in ((om_s, ":", "slow"), (om_f, "--", "fast")):
            res = resonances(galaxy, om)
            print(f"   resonance radii at Omega_b {om:.1f} ({nm}): {res}")
            for rn, Rs in res.items():
                for Rr in Rs:
                    if Rr < 6.5:
                        a.axvline(Rr, color=INK if nm == "fast" else INK_2, ls=ls, lw=1.2)
                        a.text(Rr, a.get_ylim()[1] if False else 0, f" {rn} ({nm})", rotation=90, fontsize=7, va="bottom", color=INK)
        print("   Delta chi2 (slow - fast) by ring: " + ", ".join(f"{r:.2f}:{d:+.1f}" for r, d in zip(Rc, dR)))
        a.set(xlabel="ring R [kpc]", ylabel="Δχ² = χ²(slow) − χ²(fast)",
              title=f"{lab}: by ring (blue favours fast); resonances at Ω_b {om_s:.1f} (dotted) and {om_f:.1f} (dashed)")
    fig.suptitle("DR4 Miras (log P ≤ 2.6, frame fixed, regular grid): the two modes — profile likelihood, the signatures that favour each, "
                 "and where the resonances fall", fontsize=11.5, x=0.01, ha="left")
    savefig(fig, "dr4_bimodality_profile_chi2_split_resonances")
    pd.DataFrame(rows).to_csv(RESULTS_DIR / "bimodality_diagnosis_dr4.csv", index=False)


if __name__ == "__main__":
    main()
