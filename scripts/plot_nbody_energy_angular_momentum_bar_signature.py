"""Bar signatures in the energy - angular momentum plane of the N-body (user, 2026-12-04: "To check the bar signature, can you
make a E-Lz plot of a N-body simulation, one for density and another coloured by vR?").

Data: the fiducial snapshot (t = 7, 6.84 Gyr; mock/nbody_stars_mwframe.hdf5, MW-like frame), all 2,000,000 star particles (disc and
bulge). E = v^2 / 2 + pot_sim (the simulation's own potential, in (km/s)^2); L_z = R v_phi = -(x v_y - y v_x), positive along the
rotation (the disc turns clockwise in this frame); v_R = (x v_x + y v_y) / R.
Rows: (top) the whole galaxy; (bottom) particles within 3 kpc of the Sun's position (-8.122, 0, 0.0208) kpc, as Gaia would see the
solar neighbourhood. Columns: number density (log) and mean v_R (bins with >= 20 particles).
A whole-galaxy <v_R>(E, L_z) should be close to zero for a steady bar (inflow and outflow quadrants cancel at fixed E, L_z), which is
why the local volume is shown too; the script prints the measured values and, per bin, |<v_R>| against its own standard error.
Also printed: the particle counts across the corotation Jacobi energy for 0 < L_z < L_z(ILR) (the upper edge of the inner galaxy in (a)).
Overlays: the circular-orbit curve E_c(L_z) from the snapshot itself (azimuthal medians of pot_sim and of v_c^2 = -R a_R from acc_sim
for particles with |z| < 0.2 kpc in 0.25 kpc rings), with the ILR, CR and OLR radii of results/nbody_ground_truth.json marked on it,
and the line of constant Jacobi energy through corotation, E_J = E - Omega_b L_z (slope Omega_b = 26.02 km/s/kpc).
Figure: figures/nbody_t7_energy_vs_angular_momentum_density_and_mean_vR_whole_galaxy_and_solar_neighbourhood.png
--whole-galaxy-only (user, 2026-12-04: "Draw for the whole galaxy, not only the solar neighbourhood"): the top row alone, as two panels
  -> figures/nbody_t7_energy_vs_angular_momentum_density_and_mean_vR_whole_galaxy.png
--weight inverse_square (user, 2026-12-04: "add a weight according to the heliocentric distances that favours the closer stars, for both
  density and vR map"): every particle weighted by w = 1 / (d^2 + d_soft^2) (d heliocentric, d_soft = 1 kpc), normalised to mean 1;
  density = weight sum, v_R = weighted mean, standard error with N_eff = W^2 / sum w^2; whole galaxy, two panels ->
  figures/nbody_t7_energy_vs_angular_momentum_density_and_mean_vR_whole_galaxy_weighted_by_inverse_square_heliocentric_distance_dsoft1kpc.png
The bar orientation relative to the Sun (Milky Way geometry: 27 deg, near end at l > 0) is measured from the particles and printed.
Run: python scripts/plot_nbody_energy_angular_momentum_bar_signature.py [--whole-galaxy-only] [--weight inverse_square --d-soft 1]
"""
import argparse
import json

import h5py
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

from common import CMAP_SEQ, INK, INK_2, INK_MUTED, MOCK_DIR, RESULTS_DIR, R0_KPC, Z_SUN_KPC, set_style, savefig

STARS = MOCK_DIR / "nbody_stars_mwframe.hdf5"
TRUTH = RESULTS_DIR / "nbody_ground_truth.json"
D_LOCAL, NMIN = 3.0, 20
CMAP_V = mpl.colormaps["coolwarm"].copy()
CMAP_V.set_bad((0, 0, 0, 0))


def binned(L, E, v, w, eL, eE):
    """Per (L_z, E) bin: particle count n, weight sum W, weighted mean of v (bins with n >= NMIN) and its standard error
    (weighted sd / sqrt(N_eff), N_eff = W^2 / sum w^2)."""
    iL, iE = np.digitize(L, eL) - 1, np.digitize(E, eE) - 1
    ok = (iL >= 0) & (iL < len(eL) - 1) & (iE >= 0) & (iE < len(eE) - 1)
    idx = iL[ok] * (len(eE) - 1) + iE[ok]
    shape = (len(eL) - 1, len(eE) - 1)

    def bc(a):
        return np.bincount(idx, weights=a, minlength=shape[0] * shape[1]).reshape(shape)
    n = bc(np.ones(ok.sum()))
    W, W2 = bc(w[ok]), bc(w[ok] ** 2)
    if v is None:
        return n, W, None, None
    S1, S2 = bc(w[ok] * v[ok]), bc(w[ok] * v[ok] ** 2)
    with np.errstate(invalid="ignore", divide="ignore"):
        m = np.where(n >= NMIN, S1 / W, np.nan)
        sd = np.sqrt(np.maximum(S2 / W - m ** 2, 0))
        se = sd / np.sqrt(W ** 2 / W2)
    return n, W, m, se


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--whole-galaxy-only", action="store_true")
    ap.add_argument("--weight", choices=["none", "inverse_square"], default="none",
                    help="inverse_square: w = 1 / (d^2 + d_soft^2), d = heliocentric distance (favours nearby stars, as a survey does)")
    ap.add_argument("--d-soft", type=float, default=1.0, help="softening of the inverse-square weight (kpc)")
    a = ap.parse_args()
    with h5py.File(STARS, "r") as f:
        x, y, z = (f[k][:].astype(float) for k in ("x", "y", "z"))
        vx, vy, vz = (f[k][:].astype(float) for k in ("vx", "vy", "vz"))
        pot, acc = f["pot_sim"][:].astype(float), f["acc_sim"][:].astype(float)
        t_gyr = f.attrs["time_Gyr"]
    tr = json.loads(TRUTH.read_text())
    om = tr["Omega_p_kms_kpc"]
    R = np.hypot(x, y)
    L = -(x * vy - y * vx)
    vR = (x * vx + y * vy) / R
    E = 0.5 * (vx ** 2 + vy ** 2 + vz ** 2) + pot
    print(f"{STARS.name}: {len(x):,} star particles, t = {t_gyr:.2f} Gyr; Omega_b {om:.2f} km/s/kpc; L_z 1/50/99% "
          f"{np.percentile(L, [1, 50, 99]).round(0)}; E 1/50/99% {np.percentile(E, [1, 50, 99]).round(0)}")

    # circular-orbit curve from the snapshot itself
    rr = np.arange(0.25, 20.01, 0.25)
    aR = (x * acc[:, 0] + y * acc[:, 1]) / R
    mid = np.abs(z) < 0.2
    Rc, Ec, Lc = [], [], []
    for r0 in rr:
        k = mid & (np.abs(R - r0) < 0.125)
        if k.sum() >= 50:
            vc2 = np.median(-R[k] * aR[k])
            if vc2 > 0:
                Rc.append(r0)
                Ec.append(0.5 * vc2 + np.median(pot[k]))
                Lc.append(r0 * np.sqrt(vc2))
    Rc, Ec, Lc = map(np.array, (Rc, Ec, Lc))
    res = {"ILR": tr["R_ILR_kpc"][0], "CR": tr["R_CR_kpc"], "OLR": tr["R_OLR_kpc"][0]}
    resL = {k: np.interp(v, Rc, Lc) for k, v in res.items()}
    resE = {k: np.interp(v, Rc, Ec) for k, v in res.items()}
    vc_cr = np.interp(res["CR"], Rc, Lc) / res["CR"]
    print("circular orbits: " + "; ".join(f"{k} R {res[k]:.2f} kpc -> L_z {resL[k]:.0f}, E {resE[k]:.0f}" for k in res) +
          f"; v_c(R_CR) {vc_cr:.1f} km/s vs Omega_b R_CR {om * res['CR']:.1f} km/s")
    EJ_cr = resE["CR"] - om * resL["CR"]

    # the upper edge of the inner-galaxy population against the Jacobi energy of corotation
    dEJ = (E - om * L) - EJ_cr
    inner = (L > 0) & (L < resL["ILR"])
    edges = np.arange(-0.30, 0.301, 0.05) * 1e5
    cnt = np.histogram(dEJ[inner], bins=edges)[0]
    print(f"particles with 0 < L_z < L_z(ILR) = {resL['ILR']:.0f}, per 0.05e5 band of E_J - E_J(CR) from -0.30e5 to +0.30e5: {cnt.tolist()}")
    print(f"  E_J < E_J(CR): {int(np.sum(inner & (dEJ < 0))):,}; E_J > E_J(CR): {int(np.sum(inner & (dEJ > 0))):,} "
          f"({100 * np.mean(dEJ[inner] > 0):.2f}% of the {int(inner.sum()):,})")
    eL = np.linspace(-1000, 4500, 221)
    eE = np.linspace(np.percentile(E, 0.05), np.percentile(E, 99.8), 201)
    dsun = np.sqrt((x + R0_KPC) ** 2 + y ** 2 + (z - Z_SUN_KPC) ** 2)
    # bar orientation relative to the Sun, measured from the particles (m = 2 phase of the surface density, R 1-4 kpc, |z| < 1)
    kb = (R > 1) & (R < 4) & (np.abs(z) < 1)
    ph = np.arctan2(y[kb], x[kb])
    bar_phi = 0.5 * np.degrees(np.arctan2(np.sum(np.sin(2 * ph)), np.sum(np.cos(2 * ph))))
    near_end_y = np.median(y[kb & (x < 0) & (np.abs(((np.degrees(np.arctan2(y, x)) - bar_phi + 90) % 180) - 90) < 15)])
    print(f"bar axis from the particles (R 1-4 kpc): phi = {bar_phi:+.1f} deg (mod 180), i.e. {abs(bar_phi):.1f} deg from the Sun-GC line; "
          f"near (x < 0) end at median y {near_end_y:+.2f} kpc (> 0 means l > 0, as in the Milky Way); Sun at x = -{R0_KPC}, R_CR {res['CR']:.2f} kpc, "
          f"R0 / R_CR {R0_KPC / res['CR']:.2f}; bar half-length {5.0:.1f} kpc (file attribute)")
    if a.weight == "inverse_square":
        wt = 1.0 / (dsun ** 2 + a.d_soft ** 2)
        wt /= wt.mean()
        wlab = f"weighted by 1 / (d² + {a.d_soft:g} kpc²), d = heliocentric distance"
        dq = np.percentile(dsun, [10, 50, 90])
        wsum = np.array([wt[(dsun >= lo) & (dsun < hi)].sum() / wt.sum() for lo, hi in [(0, 2), (2, 5), (5, 8), (8, 12), (12, 40)]])
        print(f"weights: 1/(d^2 + {a.d_soft:g}^2), normalised to mean 1; particle d 10/50/90% {dq.round(1)} kpc; weight share at d 0-2/2-5/5-8/8-12/>12 kpc: "
              f"{(100 * wsum).round(1).tolist()}% (particle share {[round(100 * np.mean((dsun >= lo) & (dsun < hi)), 1) for lo, hi in [(0, 2), (2, 5), (5, 8), (8, 12), (12, 40)]]}%)")
        print(f"  weighted fraction of 0 < L_z < L_z(ILR) below E_J(CR): {100 * wt[inner & (dEJ < 0)].sum() / wt[inner].sum():.2f}%")
    else:
        wt = np.ones(len(x))
        wlab = "unweighted"
    loc = dsun < D_LOCAL
    print(f"within {D_LOCAL:g} kpc of the Sun: {int(loc.sum()):,} particles")
    rows = [("whole galaxy", np.ones(len(x), bool)), (f"within {D_LOCAL:g} kpc of the Sun", loc)]
    maps = {}
    for lab, sel in rows:
        nn, W, mv, se = binned(L[sel], E[sel], vR[sel], wt[sel], eL, eE)
        maps[lab] = (W, mv)
        f_ = np.isfinite(mv)
        w = W[f_]
        print(f"  {lab} ({wlab}): mean v_R over bins with >= {NMIN} particles: bins {int(f_.sum())}; percentiles 2/16/50/84/98 "
              f"{np.percentile(mv[f_], [2, 16, 50, 84, 98]).round(1)} km/s; weight-weighted rms {np.sqrt(np.sum(w * mv[f_] ** 2) / w.sum()):.1f}; "
              f"bins with |<v_R>| > 10 km/s: {100 * np.mean(np.abs(mv[f_]) > 10):.1f}%")
        g_ = f_ & (se > 0)
        zz = np.abs(mv[g_]) / se[g_]
        print(f"    per-bin significance: median standard error {np.median(se[g_]):.1f} km/s; bins with |<v_R>| > 3 SE: {100 * np.mean(zz > 3):.2f}% "
              f"(chance for Gaussian noise: 0.27%); > 5 SE: {int(np.sum(zz > 5))} of {int(g_.sum())}")

    set_style()
    if a.whole_galaxy_only or a.weight != "none":
        rows = rows[:1]
        fig, axs = plt.subplots(1, 2, figsize=(15.5, 6.6), squeeze=False)
    else:
        fig, axs = plt.subplots(2, 2, figsize=(15.5, 12.5))
    for r, (lab, _) in enumerate(rows):
        n, mv = maps[lab]
        ax = axs[r, 0]
        vmin = 1 if a.weight == "none" else np.percentile(n[n > 0], 1)
        im = ax.pcolormesh(eL, eE / 1e5, np.ma.masked_less_equal(n.T, 0), cmap=CMAP_SEQ, norm=LogNorm(vmin=vmin, vmax=n.max()), rasterized=True)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label="particles per bin" if a.weight == "none" else "weighted particles per bin")
        ax.set_title(f"({'a' if r == 0 else 'c'}) density, {lab}" + ("" if a.weight == "none" else ", weighted to favour nearby stars"), loc="left")
        ax = axs[r, 1]
        ax.set_facecolor(INK_MUTED)
        lim = 40 if r == 0 else 60
        im = ax.pcolormesh(eL, eE / 1e5, mv.T, cmap=CMAP_V, vmin=-lim, vmax=lim, rasterized=True)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label=r"mean $v_R$ (km/s)")
        ax.set_title(f"({'b' if r == 0 else 'd'}) " + ("mean" if a.weight == "none" else "weighted mean") + " " + r"$v_R$" + f", {lab} (bins with ≥ {NMIN} particles)", loc="left")
        for ax in axs[r]:
            ax.plot(Lc, Ec / 1e5, color=INK, lw=1.2, label="circular orbits")
            ll = np.array([eL[0], eL[-1]])
            ax.plot(ll, (EJ_cr + om * ll) / 1e5, color=INK, lw=1.4, ls=(0, (6, 3)), label=r"$E_J = E - \Omega_b L_z$ through CR")
            for k, mk in [("ILR", "v"), ("CR", "o"), ("OLR", "s")]:
                ax.plot(resL[k], resE[k] / 1e5, marker=mk, ms=8, color="white", mec=INK, mew=1.2, ls="none")
                ax.annotate(k, (resL[k], resE[k] / 1e5), textcoords="offset points", xytext=(6, -12), fontsize=9, color=INK)
            ax.set_xlim(eL[0], eL[-1])
            ax.set_ylim(eE[0] / 1e5, eE[-1] / 1e5)
            ax.set_xlabel(r"$L_z = R\,v_\phi$ (kpc km/s; positive along the rotation)")
            ax.set_ylabel(r"$E$ ($10^5$ km$^2$ s$^{-2}$)")
        axs[r, 0].legend(fontsize=8, loc="lower right")
    fig.text(0.01, 0.003, f"N-body t = 7 ({t_gyr:.2f} Gyr), {len(x):,} star particles; E from the simulation's own potential. "
             f"Ω_b = {om:.2f} km/s/kpc; ILR / CR / OLR radii {res['ILR']:.2f} / {res['CR']:.2f} / {res['OLR']:.2f} kpc "
             f"(results/nbody_ground_truth.json),\nplaced on the snapshot's circular-orbit curve. Sun at x = −{R0_KPC} kpc; bar at {abs(bar_phi):.0f}° to the Sun–GC line, near end at l > 0 "
             f"(Milky Way geometry). {wlab[0].upper() + wlab[1:]}.", fontsize=8, color=INK_2)
    fig.tight_layout(rect=(0, 0.03 if len(rows) == 1 else 0.015, 1, 1))
    if a.weight == "none":
        savefig(fig, "nbody_t7_energy_vs_angular_momentum_density_and_mean_vR_whole_galaxy" + ("" if a.whole_galaxy_only else "_and_solar_neighbourhood"))
    else:
        savefig(fig, f"nbody_t7_energy_vs_angular_momentum_density_and_mean_vR_whole_galaxy_weighted_by_inverse_square_heliocentric_distance_dsoft{a.d_soft:g}kpc")


if __name__ == "__main__":
    main()
