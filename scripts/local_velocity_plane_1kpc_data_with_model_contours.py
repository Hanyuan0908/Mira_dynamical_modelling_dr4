"""The local v_R - v_phi plane over a 1 kpc volume, with each model's islands drawn as contours on the Gaia DR4 maps (user, 2026-12-10:
"make a 1 kpc version, and overlay the contour of the model to the data like in Figure 4 in Dillamore+2025"; and, after a wrong first
version that used Dillamore's full Fig. 4 range and the hot disc + halo: "Is your contour has any similarity to the velocity panel you
showed me??").

Same models and populations as local_velocity_plane_bar_plus_spiral_vs_dr4.py (the 300 pc version): adopted bar only (slowing), bar + the
m = 2 spiral of solution #69, bar + the m = 2 spiral of #254; cold Chiba et al. disc (sigma_R 40); backward integration (Dehnen 2000) in the
full time-dependent potential. Over 1 kpc, the y axis is L_z / R0 (= v_phi at the Sun; approximately conserved along orbits, so less
blurred over the volume: Dillamore et al.'s choice).
Data: Gaia DR4 'disc' sample (resonance_check_gaia_dr4 extract: parallax/error > 5, |z| < 1 kpc, zero point corrected, standard frame),
heliocentric distance < 1 kpc: 17.3 M stars; (v_R, L_z / R0) in 3 km/s bins.
Model over the volume: N_POS = 32 positions (R, phi) drawn at random from the DR4 stars within 1 kpc (in the plane, z = 0); at each, f on
the (v_R, L_z / R0) grid (v_phi = (L_z / R0) R0 / R); each position's f normalised to unit sum and averaged (positions drawn from the
data = the volume's weighting). Distance errors (user rule): 100,000 Monte-Carlo stars per position drawn from its f, scattered by the
DR4 1 kpc sample's median fractional distance error vs distance (model_distance_error_scatter 'local1kpc': median 1.0%), re-histogrammed.
Islands: fractional asymmetry A = (n(v_R) - n(-v_R)) / (n(v_R) + n(-v_R)) of 1-pixel-smoothed counts, where the density > 1% of max.
Model contours: A = +0.15 (solid; on the antisymmetric-part panel: the model's excess islands, as Dillamore's grey pixels) and A = -0.15
(dashed). The same contours are drawn on the model's own map (third column) to show they trace its islands.
Usage: python local_velocity_plane_1kpc_data_with_model_contours.py
Output: figures/local_velocity_plane_1kpc_gaia_dr4_with_model_island_contours.png, results/local_velocity_plane_1kpc_model_islands.json
"""
import json

import numpy as np
import agama
from scipy.ndimage import gaussian_filter

import resonance_check_gaia_dr4 as rc
import spiral_arm_parameter_search_with_adopted_bar as SS
import spiral_arms_with_final_bar_local_and_disc_vR as S
import model_distance_error_scatter as MS
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
from local_velocity_plane_bar_plus_spiral_vs_dr4 import MODELS
from common import RESULTS_DIR, set_style, savefig, INK, ACCENT

R0 = S.R0
VR = np.arange(-150, 150.01, 3.0)
LZ = np.arange(100, 350.01, 3.0)
E = (np.append(VR - 1.5, VR[-1] + 1.5), np.append(LZ - 1.5, LZ[-1] + 1.5))
N_POS, N_MC, LEVEL = 32, 100_000, 0.15


def data():
    f = np.load(rc.DIR / "local_hunter24.npz")
    D = f["disc"]
    x, y, z = D[:, 0].astype(float), D[:, 1].astype(float), D[:, 2].astype(float)
    d = np.sqrt((x + R0) ** 2 + y ** 2 + (z - rc.Z_SUN) ** 2)
    m = d < 1.0
    n = np.histogram2d(D[m, 7], D[m, 9] / R0, bins=E)[0]
    idx = np.random.default_rng(3).choice(np.flatnonzero(m), N_POS, replace=False)
    pos = [(float(np.hypot(x[i], y[i])), float(P.dphi_rot(x[i:i + 1], y[i:i + 1])[0]), float(z[i])) for i in idx]
    return n, pos, int(m.sum())


def model_f(theta, ctx, pos):
    b, axi = ctx["b"], ctx["axi"]
    pots = [ctx["pot_bar"]]
    if theta[1] >= 0.005:
        sp_, _, _ = S.spiral_potential(axi, ctx["H"], b, dict(m=2, Om=theta[0], contrast=theta[1], phase=theta[2], pitch=theta[3]), b["Omega"],
                                       sig_scale=b["vc"] ** 2)
        pots.append(sp_)
    pot = agama.Potential(*pots) if len(pots) > 1 else ctx["pot_bar"]
    VRm, LZm = np.meshgrid(VR, LZ, indexing="ij")
    ics = []
    for (R, dphi, _) in pos:
        xs, ys = S.point_xy(b, R, dphi)
        ps = np.arctan2(ys, xs)
        vR, vP = VRm.ravel(), LZm.ravel() * R0 / R
        c, s = np.cos(ps), np.sin(ps)
        ics.append(np.column_stack([np.full(vR.size, xs), np.full(vR.size, ys), np.zeros(vR.size), vR * c - vP * s, vR * s + vP * c, np.zeros(vR.size)]))
    o = agama.orbit(potential=pot, ic=np.vstack(ics), timestart=ctx["H"]["tf"], time=-ctx["H"]["tf"], trajsize=2, accuracy=SS.tp.ACC, **SS.ssl.ORBIT_KW)
    J = ctx["af"](np.stack([q[-1] for q in o[:, 1]]), actions=True)
    f = ctx["dfs"][40.0](J).reshape(len(pos), len(VR), len(LZ))
    return f / f.sum(axis=(1, 2), keepdims=True)


def scatter(fpos, pos, seed=8):
    rng = np.random.default_rng(seed)
    rows = []
    for fi, (R, dphi, z) in zip(fpos, pos):
        k = rng.choice(fi.size, N_MC, p=fi.ravel())
        i, j = np.unravel_index(k, fi.shape)
        vR = VR[i] + rng.uniform(-1.5, 1.5, N_MC)
        lz = LZ[j] + rng.uniform(-1.5, 1.5, N_MC)
        rows.append(np.column_stack([np.full(N_MC, R), np.full(N_MC, dphi), np.full(N_MC, z), vR, lz * R0 / R, rng.normal(0, 20, N_MC)]))
    rows = np.vstack(rows)
    sc, keep = MS.scatter_rows(rows, "local1kpc", seed=seed + 1)
    h0 = np.histogram2d(rows[:, 3], rows[:, 0] * rows[:, 4] / R0, bins=E)[0]
    h1 = np.histogram2d(sc[keep, 3], sc[keep, 0] * sc[keep, 4] / R0, bins=E)[0]
    return h0, h1, float(keep.mean())


def fasym(n):
    s = gaussian_filter(n, 1.0)
    fr = np.where(s + s[::-1] > 0, (s - s[::-1]) / np.maximum(s + s[::-1], 1e-12), np.nan)
    return np.where(s > 0.01 * s.max(), fr, np.nan)


def agreement(Fd, Fm, nd):
    w = gaussian_filter(nd, 1.0)
    m = (VR[:, None] > 5) & (w > 0.05 * w.max()) & (np.abs(Fd) > 0.1) & np.isfinite(Fd) & np.isfinite(Fm)
    return dict(all=float(np.sum(w[m] * (np.sign(Fm[m]) == np.sign(Fd[m]))) / np.sum(w[m])),
                inward=float(np.sum((w * (Fd < 0))[m] * (Fm[m] < 0)) / np.sum((w * (Fd < 0))[m])),
                outward=float(np.sum((w * (Fd > 0))[m] * (Fm[m] > 0)) / np.sum((w * (Fd > 0))[m])))


def main():
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    from matplotlib.lines import Line2D
    set_style()
    nd, pos, nstar = data()
    print(f"DR4 within 1 kpc: {nstar:,} stars; {N_POS} model positions: R {min(p[0] for p in pos):.2f}-{max(p[0] for p in pos):.2f} kpc, "
          f"dphi {min(p[1] for p in pos):+.1f} to {max(p[1] for p in pos):+.1f} deg", flush=True)
    ctx = SS.setup()
    Fd = fasym(nd)
    Ad = np.clip(nd - nd[::-1], 0, None)
    out = dict(n_stars=nstar, positions=pos, level=LEVEL, models={})
    rows = []
    for lab, th in MODELS:
        fpos = model_f(np.array(th, float), ctx, pos)
        h0, h1, kept = scatter(fpos, pos)
        Fm, F0 = fasym(h1), fasym(h0)
        ag, ag0 = agreement(Fd, Fm, nd), agreement(Fd, F0, nd)
        out["models"][lab] = dict(kept=kept, agreement_scattered=ag, agreement_unscattered_same_draws=ag0)
        rows.append((lab, h1, Fm, ag))
        print(f"{lab}: island sign agreement (v_R > 0, |A_DR4| > 0.1, density-weighted): all {ag['all']:.2f} (unscattered {ag0['all']:.2f}), "
              f"DR4-inward {ag['inward']:.2f}, DR4-outward {ag['outward']:.2f}; kept {kept:.4f}", flush=True)
    json.dump(out, open(RESULTS_DIR / "local_velocity_plane_1kpc_model_islands.json", "w"), indent=1)
    np.savez(RESULTS_DIR / "local_velocity_plane_1kpc_model_islands_maps.npz", nd=nd, **{f"h_{k}": r[1] for k, r in enumerate(rows)})
    ext = [E[0][0], E[0][-1], E[1][0], E[1][-1]]
    fig, ax = plt.subplots(len(rows), 3, figsize=(16.5, 4.6 * len(rows) + 1.3), layout="constrained", squeeze=False)
    ims = [None] * 3
    for i, (lab, h, Fm, ag) in enumerate(rows):
        ims[0] = ax[i, 0].imshow(np.ma.masked_less_equal(Ad / Ad.max(), 0).T, origin="lower", extent=ext, aspect="auto", cmap="Greys", norm=LogNorm(1e-2, 1))
        ims[1] = ax[i, 1].imshow(Fd.T, origin="lower", extent=ext, aspect="auto", cmap="RdBu_r", vmin=-0.6, vmax=0.6)
        ims[2] = ax[i, 2].imshow(Fm.T, origin="lower", extent=ext, aspect="auto", cmap="RdBu_r", vmin=-0.6, vmax=0.6)
        Fz = np.nan_to_num(Fm)
        ax[i, 0].contour(VR, LZ, Fz.T, levels=[LEVEL], colors=[ACCENT], linewidths=1.8)
        for a in ax[i, 1:]:
            a.contour(VR, LZ, Fz.T, levels=[LEVEL], colors=[INK], linewidths=1.4, linestyles="-")
            a.contour(VR, LZ, Fz.T, levels=[-LEVEL], colors=[INK], linewidths=1.4, linestyles="--")
        for j, a in enumerate(ax[i]):
            a.set(xlim=(-150, 150), ylim=(100, 350), xlabel=r"$v_R$ [km s$^{-1}$]", ylabel=r"$L_z / R_0$ [km s$^{-1}$]")
            P.tag(a, ("Gaia DR4, contours: " if j < 2 else "model: ") + lab.split(" (")[0])
        ax[i, 1].text(0.98, 0.03, f"island signs agree: {ag['all']:.0%}\n(DR4 inward {ag['inward']:.0%}, outward {ag['outward']:.0%})",
                      transform=ax[i, 1].transAxes, ha="right", va="bottom", fontsize=10, bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="0.6", lw=0.6))
    ax[0, 0].legend(handles=[Line2D([], [], color=ACCENT, lw=1.8, label=f"model excess islands ($A$ > +{LEVEL})")], loc="lower left", fontsize=10)
    ax[0, 1].legend(handles=[Line2D([], [], color=INK, lw=1.4, label=f"model $A$ = +{LEVEL}"), Line2D([], [], color=INK, lw=1.4, ls="--", label=f"model $A$ = −{LEVEL}")],
                    loc="lower left", fontsize=10)
    for j, (cl, ttl) in enumerate(((r"$n(v_R) - n(-v_R)$ / max, positive part", "Gaia DR4 antisymmetric part (Dillamore et al. Fig. 4 style)"),
                                   (r"$A = [n(v_R) - n(-v_R)] / [n(v_R) + n(-v_R)]$", "Gaia DR4 signed asymmetry (red: excess at that $v_R$)"),
                                   (r"$A$ (model)", "model signed asymmetry, same contours"))):
        fig.colorbar(ims[j], ax=ax[:, j], location="bottom", shrink=0.85, aspect=35, pad=0.01, label=cl)
        ax[0, j].set_title(ttl, fontsize=12)
    fig.suptitle(r"Within 1 kpc of the Sun: Gaia DR4 (17.3 M stars) with the islands of the adopted bar and bar + slow m = 2 spiral models as contours "
                 "(cold disc, backward integration at 32 positions drawn from the data, scattered by the DR4 distance errors)", fontsize=13)
    savefig(fig, "local_velocity_plane_1kpc_gaia_dr4_with_model_island_contours")


if __name__ == "__main__":
    main()
