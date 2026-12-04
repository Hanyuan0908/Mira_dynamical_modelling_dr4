"""Why is <v_R> in the E - L_z plane ~0 for the inner (bar) population even when nearby stars are favoured, and do distance errors
change that? (user, 2026-12-04: "Why the inner low energy part are still so phase mixed ... we have a distance error and selection
effect that could cause some non-phase mixed vR signature at the inner disk?")

Reasoning tested here (not assumed): a steady bar is symmetric under reflection about its major axis combined with time reversal,
which keeps E and L_z and flips v_R; so at fixed (E, L_z) the two sides of the bar axis cancel. A weight that depends on heliocentric
distance breaks the cancellation only through the weight difference between the two sides (the bar is 27 deg from the line of sight).
Data: N-body t = 7 (mock/nbody_stars_mwframe.hdf5), all 2,000,000 star particles. E from the AGAMA expansion of the N-body potential
(mock/nbody_potential/Nbody_full.ini) so that the same potential can be evaluated at observed (wrong) positions; checked against pot_sim.
Weights: w = 1 / (d^2 + 1 kpc^2), d the (observed) heliocentric distance, mean 1.
Cases: (1) true phase space; (2) Mira-like distance errors: distance modulus scattered by sigma_DM = 0.27 mag (the median dm_err of the
adopted Mira catalogue), positions and velocities recomputed from (l, b, mu, v_los) with the scattered distance, E = v^2/2 + Phi(x_obs).
Printed also: the region above the corotation Jacobi energy at low L_z, split at L_z = 300 (where the error case shows a blue and a
red block; also only well above the line, E_J > E_J(CR) + 0.15e5, where the true phase space is almost empty): weighted mean v_R, and where its particles truly are (true E_J, true L_z, d_obs vs d, side of the GC).
Printed: for the inner population (0 < L_z < L_z(ILR), E_J < E_J(CR); in each case its own E, L_z) the mean v_R in the four bar-frame
quadrants (bar axis measured from the particles), their weight shares, and the weighted mean v_R with its standard error; per E-L_z bin,
the fraction of bins beyond 3 and 5 standard errors.
Figure (bins 2x coarser than the earlier E-L_z maps): weighted density and weighted mean v_R, true (top) and with distance errors (bottom):
  figures/nbody_t7_energy_vs_angular_momentum_weighted_mean_vR_true_vs_mira_distance_errors.png
--power p: weights (d^2 + 1 kpc^2)^-p (user, 2026-12-04: "Apply a stronger distance weights to further check"; p = 2, 4; outputs get
  _weight_power<p>).
Run: python scripts/test_nbody_energy_angular_momentum_vR_cancellation_and_distance_errors.py [--power 1]
"""
import argparse
import json

import agama
import h5py
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

from common import CMAP_SEQ, INK, INK_2, INK_MUTED, MOCK_DIR, RESULTS_DIR, R0_KPC, Z_SUN_KPC, set_style, savefig
from observe import to_galactic, to_galactocentric, scatter_distance_modulus
from plot_nbody_energy_angular_momentum_bar_signature import binned, NMIN

STARS = MOCK_DIR / "nbody_stars_mwframe.hdf5"
POT = MOCK_DIR / "nbody_potential" / "Nbody_full.ini"
TRUTH = RESULTS_DIR / "nbody_ground_truth.json"
SIGMA_DM, D_SOFT = 0.27, 1.0
CMAP_V = mpl.colormaps["coolwarm"].copy()
CMAP_V.set_bad((0, 0, 0, 0))


def kinematics(x, y, z, vx, vy, vz, pot):
    R = np.hypot(x, y)
    return dict(x=x, y=y, R=R, phi=np.arctan2(y, x), L=-(x * vy - y * vx), vR=(x * vx + y * vy) / R,
                E=0.5 * (vx ** 2 + vy ** 2 + vz ** 2) + pot.potential(np.column_stack([x, y, z])),
                d=np.sqrt((x + R0_KPC) ** 2 + y ** 2 + (z - Z_SUN_KPC) ** 2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--power", type=float, default=1.0, help="weight w = (d^2 + 1 kpc^2)^(-power); 1 = the first run")
    a = ap.parse_args()
    with h5py.File(STARS, "r") as f:
        x, y, z, vx, vy, vz = (f[k][:].astype(float) for k in ("x", "y", "z", "vx", "vy", "vz"))
        pot_sim = f["pot_sim"][:].astype(float)
    pot = agama.Potential(str(POT))
    tr = json.loads(TRUTH.read_text())
    om = tr["Omega_p_kms_kpc"]
    true = kinematics(x, y, z, vx, vy, vz, pot)
    dphi = true["E"] - (0.5 * (vx ** 2 + vy ** 2 + vz ** 2) + pot_sim)
    print(f"AGAMA Nbody_full potential - pot_sim: median {np.median(dphi):+.0f}, robust sd {1.4826 * np.median(np.abs(dphi - np.median(dphi))):.0f} (km/s)^2 "
          f"(E spans {np.percentile(true['E'], 1):.0f} to {np.percentile(true['E'], 99):.0f})")
    # circular orbits and E_J(CR) in the AGAMA potential (azimuthal average in the plane)
    phis = np.linspace(0, 2 * np.pi, 72, endpoint=False)

    def circ(r):
        pts = np.column_stack([r * np.cos(phis), r * np.sin(phis), np.zeros_like(phis)])
        f_ = pot.force(pts)
        vc2 = np.mean(-(pts[:, 0] * f_[:, 0] + pts[:, 1] * f_[:, 1]))     # v_c^2 = -R F_R (AGAMA force = -grad Phi), azimuthal mean
        return 0.5 * vc2 + np.mean(pot.potential(pts)), r * np.sqrt(vc2)
    rr = np.arange(0.25, 20.01, 0.25)
    Ec, Lc = map(np.array, zip(*[circ(r) for r in rr]))
    res = {"ILR": tr["R_ILR_kpc"][0], "CR": tr["R_CR_kpc"], "OLR": tr["R_OLR_kpc"][0]}
    resL = {k: np.interp(v, rr, Lc) for k, v in res.items()}
    resE = {k: np.interp(v, rr, Ec) for k, v in res.items()}
    EJ_cr = resE["CR"] - om * resL["CR"]
    print(f"AGAMA circular orbits: v_c(R_CR) {resL['CR'] / res['CR']:.1f} km/s (Omega_b R_CR {om * res['CR']:.1f}); L_z(ILR) {resL['ILR']:.0f}, L_z(CR) {resL['CR']:.0f}")
    kb = (true["R"] > 1) & (true["R"] < 4) & (np.abs(z) < 1)
    bar_phi = 0.5 * np.arctan2(np.sum(np.sin(2 * true["phi"][kb])), np.sum(np.cos(2 * true["phi"][kb])))
    print(f"bar axis (R 1-4 kpc): {np.degrees(bar_phi):+.1f} deg")

    rng = np.random.default_rng(2026_12_04)
    g = to_galactic(x, y, z, vx, vy, vz)
    d_obs = scatter_distance_modulus(g["d"], SIGMA_DM, rng)
    obs = kinematics(*to_galactocentric(g["l"], g["b"], d_obs, g["pml"], g["pmb"], g["vlos"]), pot)
    print(f"distance errors: sigma_DM {SIGMA_DM} mag; median |d_obs/d - 1| {np.median(np.abs(d_obs / g['d'] - 1)):.3f}")

    cases = [("true phase space", true), (f"distance errors, σ_DM = {SIGMA_DM} mag", obs)]
    eL = np.linspace(-1000, 4500, 111)
    eE = np.linspace(np.percentile(true["E"], 0.05), np.percentile(true["E"], 99.8), 101)
    maps = []
    for lab, k in cases:
        w = (k["d"] ** 2 + D_SOFT ** 2) ** (-a.power)
        w /= w.mean()
        shares = [100 * w[(k["d"] >= lo) & (k["d"] < hi)].sum() / w.sum() for lo, hi in [(0, 2), (2, 5), (5, 8), (8, 12), (12, 99)]]
        print(f"\n[{lab}] weight (d^2 + {D_SOFT:g})^-{a.power:g}: weight share at d 0-2/2-5/5-8/8-12/>12 kpc {[round(s_, 1) for s_ in shares]}%; "
              f"N_eff of all particles {w.sum() ** 2 / (w ** 2).sum():,.0f}")
        EJ = k["E"] - om * k["L"]
        inner = (k["L"] > 0) & (k["L"] < resL["ILR"]) & (EJ < EJ_cr)
        ph = (k["phi"] - bar_phi) % (2 * np.pi)                              # azimuth from the bar's major axis
        quad = (ph // (np.pi / 2)).astype(int)
        print(f"\n{lab}: inner population (0 < L_z < {resL['ILR']:.0f}, E_J < E_J(CR)): {int(inner.sum()):,} particles")
        for qd in range(4):
            m = inner & (quad == qd)
            vm = k["vR"][m]
            print(f"  bar-frame quadrant {90 * qd:3d}-{90 * qd + 90:3d} deg: N {int(m.sum()):7,}; mean v_R {vm.mean():+6.2f} +- {vm.std() / np.sqrt(m.sum()):.2f}; "
                  f"weight share {100 * w[m].sum() / w[inner].sum():5.1f}% (particle share {100 * m.sum() / inner.sum():5.1f}%)")
        for wl, ww in [("unweighted", np.ones_like(w)), ("weighted", w)]:
            W, W2 = ww[inner].sum(), (ww[inner] ** 2).sum()
            mu = np.sum(ww[inner] * k["vR"][inner]) / W
            sd = np.sqrt(np.sum(ww[inner] * (k["vR"][inner] - mu) ** 2) / W)
            print(f"  {wl} mean v_R of the inner population: {mu:+.2f} +- {sd / np.sqrt(W ** 2 / W2):.2f} km/s (N_eff {W ** 2 / W2:,.0f})")
        n, Wb, mv, se = binned(k["L"], k["E"], k["vR"], w, eL, eE)
        f_ = np.isfinite(mv) & (se > 0)
        zz = np.abs(mv[f_]) / se[f_]
        Lc_bin = 0.5 * (eL[1:] + eL[:-1])[:, None] + 0 * mv
        Ec_bin = 0.5 * (eE[1:] + eE[:-1])[None, :] + 0 * mv
        below = f_ & (Ec_bin - om * Lc_bin < EJ_cr) & (Lc_bin < resL["CR"])
        zb = np.abs(mv[below]) / se[below]
        print(f"  E-L_z bins (2x coarser, >= {NMIN} particles): {int(f_.sum())}; median SE {np.median(se[f_]):.1f} km/s; > 3 SE {100 * np.mean(zz > 3):.2f}%, "
              f"> 5 SE {int(np.sum(zz > 5))}; bins below the CR E_J line and inside L_z(CR): {int(below.sum())}, > 3 SE {100 * np.mean(zb > 3):.2f}%, "
              f"> 5 SE {int(np.sum(zb > 5))}; |<v_R>| there, median {np.median(np.abs(mv[below])):.1f} km/s")
        maps.append((lab, Wb, mv))
        # the region above the corotation Jacobi energy at low L_z, split where (d) changes sign
        tEJ = true["E"] - om * true["L"]
        for rl, (l0, l1, dej) in [("A: E_J > E_J(CR), -500 < L_z < 300", (-500, 300, 0)), ("B: E_J > E_J(CR), 300 < L_z < 1500", (300, 1500, 0)),
                                  ("A': E_J > E_J(CR) + 0.15e5, -500 < L_z < 300", (-500, 300, 0.15e5)),
                                  ("B': E_J > E_J(CR) + 0.15e5, 300 < L_z < 1500", (300, 1500, 0.15e5))]:
            m = (EJ > EJ_cr + dej) & (k["L"] > l0) & (k["L"] < l1)
            if m.sum() < 50:
                print(f"  region {rl}: {int(m.sum())} particles")
                continue
            W, W2 = w[m].sum(), (w[m] ** 2).sum()
            mu = np.sum(w[m] * k["vR"][m]) / W
            sd = np.sqrt(np.sum(w[m] * (k["vR"][m] - mu) ** 2) / W)
            print(f"  region {rl}: {int(m.sum()):,} particles ({100 * W / w.sum():.2f}% of the weight); weighted mean v_R {mu:+.1f} +- {sd / np.sqrt(W ** 2 / W2):.1f} km/s; "
                  f"truly there (true E_J > E_J(CR)): {100 * np.mean(tEJ[m] > EJ_cr):.0f}%; truly inside the bar population (true 0 < L_z < L_z(ILR), "
                  f"E_J < E_J(CR)): {100 * np.mean((tEJ[m] < EJ_cr) & (true['L'][m] > 0) & (true['L'][m] < resL['ILR'])):.0f}%; d_obs > d_true: "
                  f"{100 * np.mean(k['d'][m] > true['d'][m]):.0f}%; observed x > 0 (beyond the GC): {100 * np.mean(k['x'][m] > 0):.0f}%; true R median "
                  f"{np.median(true['R'][m]):.2f} kpc, observed R median {np.median(k['R'][m]):.2f} kpc")

    set_style()
    fig, axs = plt.subplots(2, 2, figsize=(15.5, 12.5))
    for r, (lab, Wb, mv) in enumerate(maps):
        ax = axs[r, 0]
        im = ax.pcolormesh(eL, eE / 1e5, np.ma.masked_less_equal(Wb.T, 0), cmap=CMAP_SEQ, norm=LogNorm(vmin=np.percentile(Wb[Wb > 0], 1), vmax=Wb.max()),
                           rasterized=True)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label="weighted particles per bin")
        ax.set_title(f"({'a' if r == 0 else 'c'}) weighted density, {lab}", loc="left")
        ax = axs[r, 1]
        ax.set_facecolor(INK_MUTED)
        im = ax.pcolormesh(eL, eE / 1e5, mv.T, cmap=CMAP_V, vmin=-30, vmax=30, rasterized=True)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label=r"weighted mean $v_R$ (km/s)")
        ax.set_title(f"({'b' if r == 0 else 'd'}) weighted mean " + r"$v_R$" + f", {lab}", loc="left")
        for ax in axs[r]:
            ax.plot(Lc, Ec / 1e5, color=INK, lw=1.2, label="circular orbits")
            ll = np.array([eL[0], eL[-1]])
            ax.plot(ll, (EJ_cr + om * ll) / 1e5, color=INK, lw=1.4, ls=(0, (6, 3)), label=r"$E_J = E - \Omega_b L_z$ through CR")
            for kk, mk in [("ILR", "v"), ("CR", "o"), ("OLR", "s")]:
                ax.plot(resL[kk], resE[kk] / 1e5, marker=mk, ms=8, color="white", mec=INK, mew=1.2, ls="none")
                ax.annotate(kk, (resL[kk], resE[kk] / 1e5), textcoords="offset points", xytext=(6, -12), fontsize=9, color=INK)
            ax.set_xlim(eL[0], eL[-1])
            ax.set_ylim(eE[0] / 1e5, eE[-1] / 1e5)
            ax.set_xlabel(r"$L_z = R\,v_\phi$ (kpc km/s; positive along the rotation)")
            ax.set_ylabel(r"$E$ ($10^5$ km$^2$ s$^{-2}$; AGAMA N-body potential)")
        axs[r, 0].legend(fontsize=8, loc="lower right")
    fig.text(0.01, 0.003, f"N-body t = 7, 2,000,000 star particles, weighted by (d² + {D_SOFT:g} kpc²)^−{a.power:g} (observed heliocentric distance). Bottom: distance modulus "
             f"scattered by {SIGMA_DM} mag, positions and velocities recomputed;\nE = v²/2 + Φ at the observed position. Bins 2× coarser than the earlier "
             f"E–L_z maps; v_R shown where a bin has ≥ {NMIN} particles. Bar at 27° to the Sun–GC line, near end at l > 0.", fontsize=8, color=INK_2)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    savefig(fig, "nbody_t7_energy_vs_angular_momentum_weighted_mean_vR_true_vs_mira_distance_errors" + ("" if a.power == 1 else f"_weight_power{a.power:g}"))


if __name__ == "__main__":
    main()
