"""The <v_phi> m=0 signature behind the DR4 bimodality (user, 2026-12-07): the data's mean rotation per ring (the m0 Fourier term of
<v_phi>, 0.3 kpc rings, one |z| < 2 layer, log P <= 2.6, frame fixed) against the stacked-orbit models of the best slow (Omega < 29) and
best fast (Omega > 31) design points of each family (plain-library coefficients coef_lib, scheme-B best on this grid), and the residual in
units of the data's bootstrap sigma. A v_c-like mismatch shows as a near-constant offset; a bar effect as radial structure.
Usage: python plot_vphi_m0_signature_dr4.py -> figures/dr4_vphi_m0_signature_slow_vs_fast.png, results/vphi_m0_signature_dr4.csv
"""
import os
from pathlib import Path
import numpy as np
import pandas as pd
import h5py
import matplotlib.pyplot as plt
import test1_nbody_qmc_focused_fourier_stars as fs
from rescore_symmetrized import rotation
from common import ROOT, MOCK_DIR, RESULTS_DIR, BAR_ANGLE_DEG, set_style, savefig, BLUE_RAMP, ACCENT, INK, INK_2

B = "fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024"
TAG = "_r0.3_z2_dz2_logp_le_2p6"
RUNS = Path(os.environ.get("MIRA_DR4_RUNS", Path.home() / "mira_dr4_runs"))
with h5py.File(MOCK_DIR / "gaia_dr4_mira_lmcw0686_observed_R8.hdf5", "r") as f:
    stars = np.column_stack([f[c][:] for c in ("x", "y", "z", "vx", "vy", "vz")]).astype(float)
keep = np.load(ROOT / "results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8__logp_le_2p6.npy")
w = stars[keep]
boot = np.random.default_rng(fs.SEED).multinomial(len(w), np.full(len(w), 1 / len(w)), size=fs.N_BOOT).astype(float)
fs.set_grid(0.3, 2.0, 2.0, None)
cd0, cov0, _, ok = fs.data_fit(w, BAR_ANGLE_DEG, boot)
n_ring = fs.SCHEMES[B][0]
Rc = 0.5 * (fs.RING_EDGES[:n_ring] + fs.RING_EDGES[1:n_ring + 1])
I0 = 1 * fs.NK + 0                                          # <v_phi>, m0 (rotation-invariant)
dat = cd0.reshape(fs.NB, -1)[:n_ring, I0]
sig = np.sqrt(cov0[:n_ring, I0, I0])
set_style()
fig, ax = plt.subplots(2, 2, figsize=(17, 10), layout="constrained", sharex=True)
rows = []
for col, (fam, lab) in enumerate((("hunter24", "Hunter+24"), ("sormani22", "Sormani+22"))):
    ev = pd.read_csv(RESULTS_DIR / f"gaia_dr4_mira_lmcw0686_{fam}_logp_le_2p6" / "evals.csv")
    ev = ev[ev.kind == "qmc"]
    c = f"chi2_{B}_sfratio{TAG}"
    a, b = ax[0, col], ax[1, col]
    a.errorbar(Rc, dat, yerr=sig, fmt="o", color=INK, ms=5, label="DR4 Miras (data), ±1σ bootstrap")
    for mode, sel, colr in (("slow", ev.Omega_abs < 29, ACCENT), ("fast", ev.Omega_abs > 31, BLUE_RAMP[5])):
        p = ev[sel].nsmallest(1, c).iloc[0]
        cl = np.load(RUNS / f"gaia_dr4_mira_lmcw0686_{fam}" / f"sfratio{TAG}_{int(p.idx):03d}.npz")["coef_lib"].reshape(fs.NB, -1)[:n_ring, I0]
        res = (cl - dat) / sig
        lab2 = f"best {mode}: Ω_b {p.Omega_abs:.1f}, bar_frac {p.bar_frac:.2f}, S {p.S:.2f} (χ²_m0 {np.nansum(res ** 2):.1f})"
        a.plot(Rc, cl, "-", color=colr, lw=2, label=lab2)
        b.plot(Rc, res, "o-", color=colr, lw=1.5, ms=4, label=f"{mode}: mean offset {np.nanmean(cl - dat):+.1f} km/s, R < 3: {np.nanmean((cl - dat)[Rc < 3]):+.1f}, R > 3: {np.nanmean((cl - dat)[Rc > 3]):+.1f}")
        for r, m, d, s in zip(Rc, cl, dat, sig):
            rows.append(dict(family=lab, mode=mode, idx=int(p.idx), R=r, model=m, data=d, sigma=s))
        print(f"{lab} best {mode} idx {int(p.idx)} (Omega {p.Omega_abs:.1f}, f {p.bar_frac:.2f}): <v_phi> model - data per ring [km/s]: "
              + " ".join(f"{r:.2f}:{x:+.1f}" for r, x in zip(Rc, cl - dat)))
    a.set(ylabel="<v_φ> m0, ring mean [km/s]", title=f"{lab}: mean rotation of the Miras, data vs the best slow and fast models")
    a.legend(frameon=False, fontsize=8)
    b.axhline(0, color=INK_2, lw=0.8)
    b.set(xlabel="ring R [kpc]", ylabel="(model − data) / σ", title=f"{lab}: residual of <v_φ> m0")
    b.legend(frameon=False, fontsize=8)
fig.suptitle("The <v_φ> m=0 signature: DR4 Miras (log P ≤ 2.6, frame fixed, regular grid, plain library)", fontsize=11.5, x=0.01, ha="left")
savefig(fig, "dr4_vphi_m0_signature_slow_vs_fast")
pd.DataFrame(rows).to_csv(RESULTS_DIR / "vphi_m0_signature_dr4.csv", index=False)
