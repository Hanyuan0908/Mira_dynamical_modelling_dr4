"""Paper figure: how the dynamical modelling works (user, 2026-12-11: "make some figure to illustrate the dynamical modelling method we
used... As this is a fairly new method, I think it worth some illustration"; layout chosen by the user: "Idea + pipeline").

TOP (the idea, on the N-body mock whose potential is known): the same 1,493,610 star particles (R < 8 kpc) integrated forward in the
  true potential (|Omega_b| 26.02 km/s/kpc, bar_frac 1, S 1) and in one with a wrong pattern speed (|Omega_b| 33, +27%), saved by
  make_animation_vR_quadrupole_correct_vs_wrong_potential.py (~/mira_dr4_runs/animations/traj_pool_<case>_cNN.npy). Bar-frame <v_R>
  maps (that script's vR_map: |z| < 1 kpc, folded (x, y) -> (-x, -y), 0.25 kpc pixels, Gaussian 0.5 kpc, R < 6 kpc) at t = 0, 0.5,
  1 Gyr, and the amplitude of the <v_R> quadrupole (m = 2, 1 < R < 4 kpc) relative to t = 0 (quadrupole_vs_time_pool.npz).
BOTTOM (the likelihood, on the DR4 Miras with log P <= 2.6, 34,990 stars, Sormani+22 family): the design point with the lowest chi2 on
  the adopted grid (0.3 kpc rings, one |z| < 2 layer, four-fold symmetrised library; results/..._logp_le_2p6_sym4/evals.csv):
  (d) one Mira's orbit in that potential (bar frame, re-integrated with 2001 steps over 1 Gyr), the 15 library samples it contributes
      (t >= 0.25 Gyr, every 50 Myr, from the saved traj_<idx>.npy) and their three symmetric images (R_pi, M_y, M_x);
  (e) the observed <v_R> map (the stars at t = 0 in the trial bar frame, |z| < 2, R < 6, not folded);
  (f) the library <v_R> map built exactly as the likelihood builds it (rescore_symmetrized.library_fit): symmetrised samples, each
      observed from the Sun with K = 10 distance-error draws (selection.observed_library), weighted by the sfratio selection
      (selection.ratio_tables / evaluate_ratio, tau normalisation); same map settings as (e);
  (g) -Delta ln L = (chi2 - chi2_min) / (2 T1) of all 832 design points against Omega_b (T1 7.05 for this grid), with the posterior
      median and 16-84% range of Omega_b (grid_strategies.csv).
Heavy parts are cached in data/dynamical_modelling_method_illustration_cache.npz (--replot reuses it).
Figure: figures/paper/dynamical_modelling_method_illustration_steady_state_idea_and_dr4_likelihood.{png,pdf}
Run: python scripts/plot_dynamical_modelling_method_illustration.py [--replot]
"""
import argparse
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import h5py
import agama
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse
from scipy.ndimage import gaussian_filter

from common import ROOT, DATA_DIR, RESULTS_DIR, MOCK_DIR, ACCENT, INK, INK_2, INK_MUTED, set_style, savefig
import steady_state_likelihood as ssl
import selection
from potential_family import TIME_UNIT_GYR
from rescore_symmetrized import symmetrise, IMAGES
from rescore_empirical_selection import data_lbdR, NSIDE
from make_animation_vR_quadrupole_correct_vs_wrong_potential import vR_map, OUT_DIR as ANIM_DIR, TRUTH
from plot_dr4_mira_bar_kinematic_maps_publication import CMAP_DIV

agama.setUnits(mass=1, length=1, velocity=1)
RUN = "gaia_dr4_mira_lmcw0686_sormani22"
MASK = ROOT / "results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8__logp_le_2p6.npy"
EVALS = RESULTS_DIR / f"{RUN}_logp_le_2p6_sym4" / "evals.csv"
GRIDS = RESULTS_DIR / f"{RUN}_logp_le_2p6_sym4" / "grid_strategies.csv"
CHI2 = "chi2_fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024_sfratio_r0.3_z2_dz2_sym4_logp_le_2p6"
CACHE = DATA_DIR / "dynamical_modelling_method_illustration_cache.npz"
FIG = "paper/dynamical_modelling_method_illustration_steady_state_idea_and_dr4_likelihood"
R_CLIP = 5.85                              # kpc: circular panels clipped just inside the maps' R < 6 kpc mask (user, 2026-12-17)
BAR_A, BAR_B = 5.05, 1.5                   # kpc: bar ellipse in panel (a) t = 0; BAR_A = true dynamical length of the t = 7 snapshot
SNAP_K = (0, 20, 40)                       # t = 0, 0.5, 1 Gyr on the 41-snapshot grid of the N-body trajectories
PIX, SMOOTH, RMAX, VLIM = 0.25, 0.5, 6.0, 40.0
N_DRAW = 10


def nbody_maps():
    edges = np.arange(-7.0, 7.0 + 1e-9, PIX)
    out = {}
    for case in ("truth", "pattern_speed"):
        k = 0
        snaps = {s: [] for s in SNAP_K}
        while (ANIM_DIR / f"traj_pool_{case}_c{k:02d}.npy").exists():
            a = np.load(ANIM_DIR / f"traj_pool_{case}_c{k:02d}.npy", mmap_mode="r")
            for s in SNAP_K:
                snaps[s].append(np.asarray(a[:, s], dtype=np.float64))
            k += 1
        out[case] = np.stack([vR_map(np.concatenate(snaps[s]), edges, SMOOTH, RMAX) for s in SNAP_K])
        print(f"N-body {case}: {k} chunks, {sum(len(x) for x in snaps[SNAP_K[0]]):,} stars")
    return edges, out


def weighted_vR_map(w, wt, edges):
    """Weighted mean v_R in bar-frame pixels (|z| < 2), numerator and weight smoothed alike; NaN where the smoothed weight is tiny or
    beyond RMAX."""
    s = np.abs(w[:, 2]) < 2.0
    R = np.hypot(w[s, 0], w[s, 1])
    vR = (w[s, 0] * w[s, 3] + w[s, 1] * w[s, 4]) / R
    sig = SMOOTH / PIX
    n = gaussian_filter(np.histogram2d(w[s, 0], w[s, 1], bins=[edges, edges], weights=wt[s])[0], sig, mode="constant")
    num = gaussian_filter(np.histogram2d(w[s, 0], w[s, 1], bins=[edges, edges], weights=wt[s] * vR)[0], sig, mode="constant")
    cnt = gaussian_filter(np.histogram2d(w[s, 0], w[s, 1], bins=[edges, edges])[0], sig, mode="constant") * 2 * np.pi * sig ** 2
    cc = 0.5 * (edges[1:] + edges[:-1])
    outside = np.hypot(*np.meshgrid(cc, cc, indexing="ij")) > RMAX
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where((cnt >= 20) & ~outside, num / n, np.nan).T


def dr4_pieces():
    meta = json.load(open(RESULTS_DIR / RUN / "run_meta.json"))
    ev = pd.read_csv(EVALS)
    best = ev.loc[ev[CHI2].idxmin()]
    idx = int(best["idx"])
    g = pd.read_csv(GRIDS).set_index("tag").loc["_r0.3_z2_dz2"]
    print(f"best design point on the grid: idx {idx}, Omega {best.Omega_abs:.2f}, phi {best.phi_b_deg:.1f}, S {best.S:.3f}, "
          f"bar_frac {best.bar_frac:.3f}, chi2 {best[CHI2]:.1f}; T1 {g.T1:.2f}; posterior Omega {g.Om_p50:.2f} ({g.Om_p16:.2f}-{g.Om_p84:.2f})")
    keep = np.load(MASK)
    rundir = Path(os.environ.get("MIRA_DR4_RUNS", Path.home() / "mira_dr4_runs")) / RUN
    traj = np.asarray(np.load(rundir / f"traj_{idx:03d}.npy", mmap_mode="r")[keep])
    times = ssl.times_for_traj(traj)
    print(f"library: {traj.shape[0]:,} stars x {traj.shape[1]} snapshots ({times[0]:.2f}-{times[-1]:.2f} Gyr)")

    # (d) one star: elongated along the bar, staying within 4.5 kpc and near the plane
    xy = traj[:, :, :2]
    Rm = np.hypot(xy[..., 0], xy[..., 1]).max(1)
    xr = np.ptp(xy[..., 0], axis=1)
    yr = np.ptp(xy[..., 1], axis=1)
    zr = np.abs(traj[:, :, 2]).max(1)
    cand = np.flatnonzero((Rm < 4.5) & (xr > 5.0) & (yr < 0.35 * xr) & (zr < 0.4))
    star = int(cand[np.argmax(xr[cand])]) if len(cand) else int(np.argmax(xr * (Rm < 4.5)))
    print(f"orbit star: {len(cand)} candidates; star {star}: x range {xr[star]:.2f}, y range {yr[star]:.2f}, R max {Rm[star]:.2f} kpc")
    pot = ssl.bar_aligned_potential(float(best.bar_frac), float(best.S), "sormani22")
    o = agama.orbit(potential=pot, ic=traj[star, 0].astype(np.float64), time=ssl.T_GYR / TIME_UNIT_GYR, trajsize=2001,
                    Omega=-abs(float(best.Omega_abs)), accuracy=1e-8)
    fine = np.asarray(o[1])
    tf = np.asarray(o[0]) * TIME_UNIT_GYR
    kk = np.searchsorted(tf, times)
    dev = np.max(np.linalg.norm(fine[kk[times <= 0.5 + 1e-9], :3] - traj[star, times <= 0.5 + 1e-9, :3], axis=1))
    print(f"  fine orbit vs the saved snapshots (t <= 0.5 Gyr): max position difference {dev:.3f} kpc")
    lib_samples = traj[star, times >= ssl.T_MIN_GYR - 1e-9]
    images = np.stack([lib_samples * s for s in IMAGES])           # (4, 15, 6)

    # (e), (f) observed and library maps, the library exactly as rescore_symmetrized.library_fit weights it
    mock = MOCK_DIR / meta["mock"]
    dat = tuple(np.asarray(a)[keep] for a in data_lbdR(mock))
    phi = float(best.phi_b_deg)
    R0 = np.hypot(traj[:, 1:, 0], traj[:, 1:, 1])
    tau0 = np.clip(np.mean(R0 < ssl.R_SEL, axis=1), 1.0 / (traj.shape[1] - 1), 1.0)
    tr, tm = symmetrise(traj), np.tile(times, len(IMAGES))
    K, n = N_DRAW, traj.shape[0]
    obs_bar, lbdR, nk = selection.observed_library(tr, tm, phi, float(meta["sigma_DM"]), seed=11, n_draw=K)
    del tr
    w0 = np.tile(np.repeat(1.0 / tau0, nk), K) / K
    tab = selection.ratio_tables(dat, lbdR, w0, nside=NSIDE, d_bin=1.0)
    Se = selection.evaluate_ratio(tab, *lbdR)
    tau = np.clip(Se.reshape(K, n, nk).mean(axis=(0, 2)), selection.TAU_FLOOR, None)
    wt = Se * np.tile(np.repeat(1.0 / tau, nk), K) / K
    print(f"library samples: {len(obs_bar):,} ({n:,} stars x {nk} samples x {K} draws); weights: median {np.median(wt):.3g}, "
          f"zero {np.mean(wt == 0):.3f}")
    edges = np.arange(-7.0, 7.0 + 1e-9, PIX)
    m_obs = weighted_vR_map(traj[:, 0].astype(np.float64), np.ones(n), edges)
    m_lib = weighted_vR_map(obs_bar, wt, edges)
    del obs_bar, lbdR, Se, wt
    return dict(edges_dr4=edges, m_obs=m_obs, m_lib=m_lib, fine=fine, lib_samples=lib_samples, images=images, star0=traj[star, 0],
                omega=ev["Omega_abs"].to_numpy(), dlnL=((ev[CHI2] - ev[CHI2].min()) / (2 * g.T1)).to_numpy(),
                bar_frac=ev["bar_frac"].to_numpy(), best=np.array([best.Omega_abs, best.phi_b_deg, best.S, best.bar_frac]),
                post=np.array([g.Om_p16, g.Om_p50, g.Om_p84]), T1=float(g.T1), idx=idx)


def plot(c):
    set_style()
    fig = plt.figure(figsize=(11.6, 9.4))
    # top: 2 x 3 maps + amplitude strip; bottom: 4 panels
    top = fig.add_gridspec(2, 4, left=0.07, right=0.985, top=0.955, bottom=0.505, wspace=0.08, hspace=0.12,
                           width_ratios=[1, 1, 1, 1.25])
    bot = fig.add_gridspec(1, 4, left=0.07, right=0.985, top=0.335, bottom=0.065, wspace=0.32, width_ratios=[1, 1, 1, 1.25])
    e = c["edges_nb"]
    lim = RMAX * 1.02
    for row, case, lab, col in [(0, "truth", "true potential", INK), (1, "pattern_speed", r"wrong $\Omega_b$ (+27%)", ACCENT)]:
        for j, (s, tlab) in enumerate(zip(SNAP_K, ["$t = 0$", "$t = 0.5$ Gyr", "$t = 1$ Gyr"])):
            ax = fig.add_subplot(top[row, j])
            im = ax.pcolormesh(e, e, c[f"nb_{case}"][j], cmap=CMAP_DIV, vmin=-VLIM, vmax=VLIM, rasterized=True)
            # CIRCULAR panels (user, 2026-12-17: "changing the upper panels into circular panels instead of box, and add dashed line for
            # both x=0 and y=0"): the map clipped to a circle just inside R_MAX (hides the pixel steps of the R < R_MAX mask), no box
            disk = Circle((0, 0), R_CLIP, transform=ax.transData)
            im.set_clip_path(disk)
            ax.add_patch(Circle((0, 0), R_CLIP, fill=False, ec=INK, lw=0.9, zorder=4))
            for xy in (([-R_CLIP, R_CLIP], [0, 0]), ([0, 0], [-R_CLIP, R_CLIP])):
                ax.plot(*xy, color=INK, lw=0.8, ls=(0, (4, 3)), alpha=0.75, zorder=3)
            for sp in ax.spines.values():
                sp.set_visible(False)
            ax.tick_params(length=0, pad=2)
            if row == 0 and j == 0:
                # the bar (user: "add a bar ellipse to label the bar major axis in the left one"): semi-major axis = the true dynamical
                # length of this N-body snapshot (t = 7, results/bar_dynamical_length.csv, L_true 5.05 kpc), along x_bar; the semi-minor
                # axis (1.5 kpc) is illustrative only
                ax.add_patch(Ellipse((0, 0), 2 * BAR_A, 2 * BAR_B, fill=False, ec=INK, lw=1.3, zorder=5))
                ax.text(BAR_A - 0.1, BAR_B + 0.15, "bar", ha="right", va="bottom", fontsize=10.5, color=INK, zorder=6,
                        bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.8))
            ax.set_xlim(-lim, lim)
            ax.set_ylim(-lim, lim)
            ax.set_aspect("equal")
            ax.set_xticks([-5, 0, 5])
            ax.set_yticks([-5, 0, 5])
            if row == 0:
                ax.set_title(tlab, fontsize=13)
                ax.tick_params(labelbottom=False)
            else:
                ax.set_xlabel(r"$x_\mathrm{bar}$ [kpc]")
            if j == 0:
                ax.set_ylabel(r"$y_\mathrm{bar}$ [kpc]")
                # row header left of the y label (the circular panels leave no free corner for it; 2026-12-17)
                ax.text(-0.33, 0.5, lab, transform=ax.transAxes, ha="center", va="center", rotation=90, fontsize=11.5, color=col,
                        fontweight="bold")
            else:
                ax.tick_params(labelleft=False)
            if row == 0 and j == 0:
                ax.text(-0.36, 1.13, "(a)", transform=ax.transAxes, fontsize=14, fontweight="bold")
    cax = fig.add_axes([0.20, 0.418, 0.42, 0.011])               # below the top maps' x labels; shared by every map
    cb = fig.colorbar(im, cax=cax, orientation="horizontal")
    cb.set_label(r"$\langle v_R \rangle$ [km s$^{-1}$] (all maps)", labelpad=1)
    cb.ax.tick_params(labelsize=10)
    ax = fig.add_subplot(top[:, 3])
    q = c["quad_t"]
    for case, col, lab in [("truth", INK, "true potential"), ("pattern_speed", ACCENT, r"wrong $\Omega_b$ (+27%)")]:
        a = np.abs(c[f"quad_{case}"])
        ax.plot(q / 1000, a / a[0], color=col, lw=2.2, label=lab)
    ax.axhline(1, color=INK_MUTED, lw=0.8, ls=":")
    ax.set_xlabel("time [Gyr]")
    ax.set_ylabel(r"$\langle v_R \rangle$ quadrupole / start")
    ax.yaxis.set_label_position("right")
    ax.yaxis.tick_right()
    ax.set_xlim(0, 1)
    ax.legend(loc="lower left", frameon=False, fontsize=11)
    ax.text(0.96, 0.04, "(b)", transform=ax.transAxes, fontsize=14, fontweight="bold", va="bottom", ha="right")
    ax.set_box_aspect(1.25)

    # bottom
    a1 = fig.add_subplot(bot[0, 0])
    f = c["fine"]
    a1.plot(f[:, 0], f[:, 1], color=INK_2, lw=0.6, alpha=0.8, zorder=1)
    for k in range(4):                                       # k = 0: the orbit's own samples; 1-3: R_pi, M_y, M_x images
        im_ = c["images"][k]
        a1.scatter(im_[:, 0], im_[:, 1], s=24 if k == 0 else 12, marker="o" if k == 0 else "s", color=ACCENT if k == 0 else "#2f6fbf",
                   edgecolor=INK if k == 0 else "none", lw=0.5, zorder=3 if k == 0 else 2, alpha=1 if k == 0 else 0.7,
                   label=("orbit samples, every 50 Myr" if k == 0 else "symmetric images" if k == 1 else None))
    a1.plot(c["star0"][0], c["star0"][1], marker="*", ms=15, mfc="gold", mec=INK, mew=0.8, ls="none", zorder=4, label="observed star")
    a1.set_xlim(-5, 5)
    a1.set_ylim(-5, 5)
    a1.set_aspect("equal")
    a1.set_xlabel(r"$x_\mathrm{bar}$ [kpc]")
    a1.set_ylabel(r"$y_\mathrm{bar}$ [kpc]")
    a1.legend(loc="lower center", frameon=False, fontsize=9.5, handletextpad=0.1, borderaxespad=0.2)   # the orbit stays within |y| < 1.5
    a1.text(0.04, 0.96, "(c)", transform=a1.transAxes, fontsize=14, fontweight="bold", va="top")
    a1.set_title("one star's library", fontsize=12)
    e2 = c["edges_dr4"]
    for ax_, key, ttl, tag in [(fig.add_subplot(bot[0, 1]), "m_obs", "DR4 Miras (observed)", "(d)"),
                               (fig.add_subplot(bot[0, 2]), "m_lib", "orbit library (model)", "(e)")]:
        ax_.text(0.04, 0.96, tag, transform=ax_.transAxes, fontsize=14, fontweight="bold", va="top",
                 bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.75))
        ax_.pcolormesh(e2, e2, c[key], cmap=CMAP_DIV, vmin=-VLIM, vmax=VLIM, rasterized=True)
        ax_.axhline(0, color=INK, lw=0.8, ls=":", alpha=0.7)
        ax_.set_xlim(-lim, lim)
        ax_.set_ylim(-lim, lim)
        ax_.set_aspect("equal")
        ax_.set_xticks([-5, 0, 5])
        ax_.set_yticks([-5, 0, 5])
        ax_.set_xlabel(r"$x_\mathrm{bar}$ [kpc]")
        ax_.set_title(ttl, fontsize=12)
        if key == "m_lib":
            ax_.tick_params(labelleft=False)
    a4 = fig.add_subplot(bot[0, 3])
    sc = a4.scatter(c["omega"], c["dlnL"], c=c["bar_frac"], cmap="viridis", s=10, lw=0, alpha=0.8)
    p16, p50, p84 = c["post"]
    a4.axvspan(p16, p84, color=ACCENT, alpha=0.15, lw=0)
    a4.axvline(p50, color=ACCENT, lw=1.6)
    a4.set_yscale("symlog", linthresh=1.0)                    # linear below 1, so the best points (-Delta ln L ~ 0) are shown
    a4.set_ylim(-0.1, np.nanmax(c["dlnL"]) * 1.5)
    a4.set_title("all 832 trial potentials", fontsize=12)
    a4.set_xlabel(r"$\Omega_b$ [km s$^{-1}$ kpc$^{-1}$]")
    a4.set_ylabel(r"$-\Delta \ln L$")
    a4.text(0.96, 0.97, "(f)", transform=a4.transAxes, fontsize=14, fontweight="bold", va="top", ha="right")
    cb4 = fig.colorbar(sc, ax=a4, pad=0.02, fraction=0.06, aspect=20)
    cb4.set_label("bar strength (bar_frac)", fontsize=11)
    cb4.ax.tick_params(labelsize=10)
    out = savefig(fig, FIG)
    fig.savefig(out.with_suffix(".pdf"))
    print(f"saved {out.with_suffix('.pdf').name}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--replot", action="store_true")
    a = ap.parse_args()
    if a.replot and CACHE.exists():
        f = np.load(CACHE)
        c = {k: f[k] for k in f.files}
    else:
        e, nb = nbody_maps()
        qz = np.load(ANIM_DIR / "quadrupole_vs_time_pool.npz")
        d = dr4_pieces()
        c = dict(edges_nb=e, nb_truth=nb["truth"], nb_pattern_speed=nb["pattern_speed"], quad_t=qz["t_myr"], quad_truth=qz["truth"],
                 quad_pattern_speed=qz["pattern_speed"], **d)
        np.savez_compressed(CACHE, **c)
        print(f"wrote {CACHE}")
    print(f"truth vs wrong Omega: quadrupole amplitude at 1 Gyr / start: {np.abs(c['quad_truth'][-1]) / np.abs(c['quad_truth'][0]):.2f} vs "
          f"{np.abs(c['quad_pattern_speed'][-1]) / np.abs(c['quad_pattern_speed'][0]):.2f}")
    plot(c)


if __name__ == "__main__":
    main()
