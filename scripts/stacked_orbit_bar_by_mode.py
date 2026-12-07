"""Is the weak-bar / slow mode physical? Do the Miras' own orbits keep their bar in that potential? (user, 2026-12-04: "does
the low bar strength get supported by the stacked orbits? ... the bar strength should anyway be higher than the bar strength
of the potential model says")

The likelihood never tests whether the potential holds the Miras' SPATIAL bar: the sfratio weights reshape the library to
the observed (l, b, d) distribution cell by cell, so a potential whose orbits smear the bar out is not penalised. This is
the missing steady-state check. The library orbits start at the observed Miras (t = 0, rotated into the trial bar frame);
in a steady state in the right potential the time-stacked orbits (the pipeline's snapshots, t = 0.30-1.0 Gyr) keep the same
density, so their bar must stay as strong as at t = 0. A potential whose bar is too weak lets the bar phase-mix away.

For representative design points of each mode (log P <= 2.6, best evaluated on geo20 within each region):
  Sormani+22  fast idx 209 (Omega 35.9, f 1.03) | slow idx 762 (26.0, 0.42)
  Hunter+24   best idx 175 (31.8, 0.93) | fast idx 515 (34.2, 0.97) | slow idx 821 (22.7, 0.27)
it measures, in 0.25 kpc rings, |z| < 3, positions four-fold symmetrised ((x, y) -> (+-x, +-y), which removes the
selection footprint's odd terms; only the bar-aligned cos 2 phi part survives, signed: positive = along the bar axis):
  A2/A0 of the observed Miras at t = 0 (in that point's bar frame);
  A2/A0 of the stacked orbits;
  A2/A0 of the trial potential's own baryon surface density at that (S, bar_frac).
Caveat: the t = 0 distribution carries the observational selection (heliocentric completeness, extinction along the
Sun-GC line), which can itself put power into the bar-aligned m = 2 term; the unsymmetrised t = 0 phase is printed to show
where the m = 2 power points (bar axis = 0 deg; Sun-GC line = -phi_b).
Usage: python stacked_orbit_bar_by_mode.py
Output: figures/dr4_mira_stacked_orbit_bar_strength_by_mode.png, results/dr4_mira_stacked_orbit_bar_strength_by_mode.json
"""
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import agama
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

from common import ROOT, RESULTS_DIR, set_style, savefig, INK, INK_2, ACCENT, BLUE_RAMP
import steady_state_likelihood as ssl

agama.setUnits(mass=1, length=1, velocity=1)
MASK = ROOT / "results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8__logp_le_2p6.npy"
RUNS = Path(os.environ.get("MIRA_DR4_RUNS", Path.home() / "mira_dr4_runs"))
POINTS = [("Sormani+22, fast (best)", "gaia_dr4_mira_lmcw0686_sormani22", "sormani22", 209),
          ("Sormani+22, slow/weak", "gaia_dr4_mira_lmcw0686_sormani22", "sormani22", 762),
          ("Hunter+24, best", "gaia_dr4_mira_lmcw0686_hunter24", "mw", 175),
          ("Hunter+24, fast", "gaia_dr4_mira_lmcw0686_hunter24", "mw", 515),
          ("Hunter+24, slow/weak", "gaia_dr4_mira_lmcw0686_hunter24", "mw", 821)]
R_EDGES = np.arange(0.0, 6.01, 0.25)
RC = 0.5 * (R_EDGES[:-1] + R_EDGES[1:])
ZMAX, LIM, PIX = 3.0, 6.0, 0.2


def a2_signed(x, y):
    """Bar-aligned A2/A0 (sum cos 2phi / N) per ring of the four-fold symmetrised points, and the unsymmetrised phase."""
    R, ph = np.hypot(x, y), np.arctan2(y, x)
    k = np.digitize(R, R_EDGES) - 1
    ok = (k >= 0) & (k < len(RC))
    n = np.bincount(k[ok], minlength=len(RC)).astype(float)
    c = np.bincount(k[ok], np.cos(2 * ph)[ok], len(RC))
    s = np.bincount(k[ok], np.sin(2 * ph)[ok], len(RC))
    with np.errstate(invalid="ignore", divide="ignore"):
        return c / n, np.degrees(0.5 * np.arctan2(s, c)), np.hypot(c, s) / n


def baryons(galaxy, f, S):
    F = ssl.family_files(galaxy)
    return agama.Potential(agama.Potential(file=str(F["baryon_axi"])),
                           agama.Potential(file=str(F["baryon_full"]), scale=[f * S, S]),
                           agama.Potential(file=str(F["baryon_axi"]), scale=[-f * S, S]))


def files_bar_angle_deg(galaxy):
    """Angle of the bar in a family's raw potential files: 0 for the Milky Way models (exported with the bar along x), -27 deg
    for the mock galaxies (their files hold the bar at -BAR_ANGLE_DEG; steady_state_likelihood.bar_aligned_potential turns
    them onto x, baryons() below does NOT). Measured 2026-12-07: m=2 phase 0.0 (mw, sormani22), -26.2 to -27.3 (nbody, au)."""
    return 0.0 if galaxy in ssl.MW_LIKE else -float(ssl.BAR_ANGLE_DEG)


def model_a2(pot, bar_deg=0.0):
    """Bar-aligned A2/A0 per ring of the potential's surface density (|z| < ZMAX), measured about the axis at bar_deg.
    For the mock galaxies' raw files pass bar_deg = files_bar_angle_deg(galaxy); along x their A2 comes out x cos 54 = 0.59
    (the error of the first 2026-12-07 mock reference, withdrawn)."""
    ph = np.linspace(0, 2 * np.pi, 72, endpoint=False)              # azimuth RELATIVE to the bar axis
    RR, PP = np.meshgrid(RC, ph, indexing="ij")
    z = 0.05 * np.sinh(np.linspace(-np.arcsinh(ZMAX / 0.05), np.arcsinh(ZMAX / 0.05), 101))
    PA = PP + np.radians(bar_deg)                                     # absolute azimuth in the files' frame
    X, Y = (RR * np.cos(PA)).ravel(), (RR * np.sin(PA)).ravel()
    pts = np.column_stack([np.repeat(X, len(z)), np.repeat(Y, len(z)), np.tile(z, len(X))])
    sig = np.trapezoid(pot.density(pts).reshape(len(X), len(z)), z, axis=1).reshape(RR.shape)
    return (sig * np.cos(2 * PP)).sum(1) / sig.sum(1)


def residual(x, y):
    """Four-fold symmetrised (Sigma - <Sigma>_phi) / <Sigma>_phi map."""
    xs, ys = np.concatenate([x, -x, x, -x]), np.concatenate([y, y, -y, -y])
    e = np.arange(-LIM, LIM + 1e-9, PIX)
    H, _, _ = np.histogram2d(xs, ys, bins=[e, e])
    xc = 0.5 * (e[:-1] + e[1:])
    X, Y = np.meshgrid(xc, xc, indexing="ij")
    R = np.hypot(X, Y)
    k = np.clip(np.digitize(R, R_EDGES) - 1, 0, len(RC) - 1)
    mean = np.bincount(k.ravel(), H.ravel(), len(RC)) / np.bincount(k.ravel(), minlength=len(RC))
    with np.errstate(invalid="ignore", divide="ignore"):
        out = H / mean[k] - 1
    out[R > LIM] = np.nan
    return out


def main():
    keep = np.load(MASK)
    res, prof, maps = {}, {}, {}
    for lab, run, gal, idx in POINTS:
        p = pd.read_csv(RESULTS_DIR / run / "design.csv").set_index("idx").loc[idx] if (RESULTS_DIR / run / "design.csv").exists() \
            else pd.read_csv(RESULTS_DIR / "gaia_dr4_mira_lmcw0686_sormani22" / "design.csv").set_index("idx").loc[idx]
        traj = np.load(RUNS / run / f"traj_{idx:03d}.npy", mmap_mode="r")
        t = ssl.times_for_traj(traj)
        snaps = np.flatnonzero(t >= ssl.T_MIN_GYR - 1e-9)
        tr = np.asarray(traj[keep], dtype=float)
        x0, y0, z0 = tr[:, 0, 0], tr[:, 0, 1], tr[:, 0, 2]
        xs, ys, zs = (tr[:, snaps, i].ravel() for i in range(3))
        i0, is_ = np.abs(z0) < ZMAX, np.abs(zs) < ZMAX
        a_ini, ph_ini, amp_ini = a2_signed(x0[i0], y0[i0])
        a_stk, ph_stk, _ = a2_signed(xs[is_], ys[is_])
        a_mod = model_a2(baryons(gal, float(p.bar_frac), float(p.S)))
        prof[lab] = (a_ini, a_stk, a_mod)
        maps[lab] = residual(xs[is_], ys[is_])
        if lab == POINTS[0][0]:
            maps["observed Miras at t = 0"] = residual(x0[i0], y0[i0])
        sel = (RC > 1.0) & (RC < 4.0)
        res[lab] = dict(idx=idx, Omega=float(p.Omega_abs), phi=float(p.phi_b_deg), S=float(p.S), f=float(p.bar_frac),
                        A2_bar_aligned_1to4kpc=dict(t0_observed=float(np.mean(a_ini[sel])), stacked_orbits=float(np.mean(a_stk[sel])),
                                                    potential_baryons=float(np.mean(a_mod[sel]))),
                        stacked_over_t0_1to4kpc=float(np.mean(a_stk[sel]) / np.mean(a_ini[sel])),
                        by_ring={f"{r:.3f}": dict(t0=float(a), stacked=float(b), model=float(c), t0_phase_unsym=float(d))
                                 for r, a, b, c, d in zip(RC, a_ini, a_stk, a_mod, ph_ini)})
        print(f"{lab:26s} idx {idx}: Omega {p.Omega_abs:.1f} f {p.bar_frac:.2f} S {p.S:.2f} | bar-aligned A2/A0, mean of 1-4 kpc rings: "
              f"observed t=0 {np.mean(a_ini[sel]):.3f}, stacked orbits {np.mean(a_stk[sel]):.3f} "
              f"(ratio {np.mean(a_stk[sel]) / np.mean(a_ini[sel]):.2f}), potential baryons {np.mean(a_mod[sel]):.3f}", flush=True)
    print("unsymmetrised m=2 phase of the observed Miras at t = 0 (bar frame of idx 209, phi 20.0; Sun-GC line at -20):",
          ", ".join(f"R {r:.2f}: {d:+.0f}" for r, d in zip(RC, [v["t0_phase_unsym"] for v in res[POINTS[0][0]]["by_ring"].values()]) if 0.5 < r < 5))
    json.dump(res, open(RESULTS_DIR / "dr4_mira_stacked_orbit_bar_strength_by_mode.json", "w"), indent=1)

    set_style()
    fig = plt.figure(figsize=(18, 9.5), layout="constrained")
    gs = fig.add_gridspec(2, 6)
    a = fig.add_subplot(gs[0, :3])
    cols = [BLUE_RAMP[6], BLUE_RAMP[3], INK, ACCENT, "#E8A33D"]
    a.plot(RC, prof[POINTS[0][0]][0], "o", color=INK_2, ms=5, label="observed Miras at t = 0 (bar frame of idx 209)")
    for (lab, *_), c in zip(POINTS, cols):
        a.plot(RC, prof[lab][1], "-", color=c, lw=2, label=f"stacked orbits: {lab} (Ω {res[lab]['Omega']:.1f}, f {res[lab]['f']:.2f})")
    a.axhline(0, color=INK_2, lw=0.6)
    a.set(xlabel="R [kpc]", ylabel="bar-aligned A2/A0 of the tracer density", xlim=(0, 6),
          title="Do the Miras' orbits keep their bar? (4-fold symmetrised, |z| < 3, t 0.30–1.0 Gyr)")
    a.legend(frameon=False, fontsize=8)
    b = fig.add_subplot(gs[0, 3:])
    for (lab, *_), c in zip(POINTS, cols):
        b.plot(RC, prof[lab][2], "-", color=c, lw=2, label=f"{lab}: potential's baryons")
    b.axhline(0, color=INK_2, lw=0.6)
    b.set(xlabel="R [kpc]", ylabel="bar-aligned A2/A0 of the potential's baryon Σ", xlim=(0, 6), title="the bar in the trial potential itself")
    b.legend(frameon=False, fontsize=8)
    order = ["observed Miras at t = 0"] + [p[0] for p in POINTS]
    for k, lab in enumerate(order):
        ax = fig.add_subplot(gs[1, k])
        im = ax.imshow(maps[lab].T, origin="lower", extent=[-LIM, LIM, -LIM, LIM], cmap="coolwarm", norm=TwoSlopeNorm(0, -0.8, 0.8),
                       interpolation="nearest")
        ax.set_title(lab if lab not in res else f"{lab}\nstacked/t0 (1–4 kpc) = {res[lab]['stacked_over_t0_1to4kpc']:.2f}", fontsize=8.5)
        ax.set(xlabel="x [kpc] (bar axis)", aspect="equal")
        if k == 0:
            ax.set_ylabel("y [kpc]")
    fig.colorbar(im, ax=fig.axes[-6:], shrink=0.6, label="(Σ − ⟨Σ⟩_φ)/⟨Σ⟩_φ, 4-fold symmetrised")
    fig.suptitle("Gaia DR4 Miras (log P ≤ 2.6): the bar of the tracers in each mode's potential — observed (t = 0) against their "
                 "own stacked orbits", fontsize=11, x=0.01, ha="left")
    savefig(fig, "dr4_mira_stacked_orbit_bar_strength_by_mode")


if __name__ == "__main__":
    main()
