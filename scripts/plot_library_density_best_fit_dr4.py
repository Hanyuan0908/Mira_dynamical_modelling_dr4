"""How long is the bar in the best-fit DR4 Mira library? (user, 2026-12-04: "in the best-fit potential and library ... show
me the surface density map of the integrated Mira variable library; the bar shouldn't be 5.5 kpc long in that stacked
density view, right?")

Case: DR4 Miras with log P <= 2.6 (34,990 stars; results/dr4_mira_masks/..._logp_le_2p6.npy). Best evaluated design
point of that case: idx 553 (best on the 0.3 kpc |z| < 2 grid; 0.17 T1 from the best on geo20), whose saved library is
~/mira_dr4_runs/gaia_dr4_mira_lmcw0686_sormani22/traj_553.npy (bar frame, bar along +x; 21 snapshots, 50 Myr).
  LIBRARY: every kept star's orbit at the pipeline's snapshots (t >= T_MIN with the float32 grid: 0.30-1.0 Gyr, 15 per star), stacked with equal weight
           (no selection weights: this is the tracer population's own time-averaged distribution), |z| < 3 kpc.
  MODEL:   the trial potential's baryons at the same point, Sigma = int rho dz over |z| < 3 kpc, with
           rho = baryon_axi + f [baryon_full(x/S) - baryon_axi(x/S)] (as steady_state_likelihood.bar_aligned_potential),
           also at the published bar (S = f = 1) and at the posterior median S (1.37, f 0.96, geo20).
Bar length, two standard criteria on the m = 2 Fourier profile of Sigma (A2/A0 and phase), beyond the A2 peak:
  R_half  where A2/A0 falls to half its peak value;
  R_phase where the m = 2 phase departs from its value at the peak by more than 10 deg.
(The model's m = 2 phase is 0 at every R by construction -- the family is triaxial about x -- so R_phase is quoted only
for the library.) Library uncertainties: 100 bootstrap resamples of the stars.
Also: corotation of the best-fit potential (azimuthally averaged midplane Omega_c(R) = Omega_b), the Sun's position in
the bar frame, and the azimuth each library star travels relative to the bar over the library snapshots (t = 0.30 to 1 Gyr) (median per
R band of its mean radius): stars that hardly move in the bar frame cannot wash out the footprint of the observed
sample's selection.
Usage: python plot_library_density_best_fit_dr4.py
Output: figures/dr4_mira_best_fit_library_surface_density_and_bar_length.png, results/dr4_mira_best_fit_bar_length.json
"""
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import agama
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, TwoSlopeNorm

from common import ROOT, RESULTS_DIR, set_style, savefig, CMAP_SEQ_W, INK, INK_2, ACCENT, BLUE_RAMP
import steady_state_likelihood as ssl

agama.setUnits(mass=1, length=1, velocity=1)
RUN = "gaia_dr4_mira_lmcw0686_sormani22"
IDX = 553
MASK = ROOT / "results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8__logp_le_2p6.npy"
ZMAX, LIM, PIX = 3.0, 8.0, 0.2
R_EDGES = np.arange(0.0, 8.01, 0.25)
PHASE_TOL = 10.0
R0 = 8.122


def corotation(f, S, omega):
    pot = ssl.bar_aligned_potential(f, S, "sormani22")
    R = np.arange(2.0, 9.01, 0.05)
    ph = np.linspace(0, 2 * np.pi, 36, endpoint=False)
    om = []
    for r in R:
        F = pot.force(np.column_stack([r * np.cos(ph), r * np.sin(ph), np.zeros_like(ph)]))
        om.append(np.sqrt(-(F[:, 0] * np.cos(ph) + F[:, 1] * np.sin(ph)).mean() * r) / r)
    om = np.array(om)
    i = np.flatnonzero(om < omega)[0]
    return float(R[i - 1] + (om[i - 1] - omega) / (om[i - 1] - om[i]) * (R[i] - R[i - 1]))


def fourier_profile_points(x, y, w=None):
    """A2/A0 and the m = 2 phase [deg] in rings of R_EDGES from points (optionally weighted)."""
    R, ph = np.hypot(x, y), np.arctan2(y, x)
    k = np.digitize(R, R_EDGES) - 1
    ok = (k >= 0) & (k < len(R_EDGES) - 1)
    w = np.ones_like(R) if w is None else w
    n = len(R_EDGES) - 1
    a0 = np.bincount(k[ok], w[ok], n)
    c = np.bincount(k[ok], (w * np.cos(2 * ph))[ok], n)
    s = np.bincount(k[ok], (w * np.sin(2 * ph))[ok], n)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.hypot(c, s) / a0, np.degrees(0.5 * np.arctan2(s, c))


def bar_length(rc, a2, phase, rmin=0.5, rmax=6.0):
    """R_half and R_phase beyond the A2 peak inside [rmin, rmax] (linear interpolation; NaN if not reached)."""
    sel = np.flatnonzero((rc >= rmin) & (rc <= rmax) & np.isfinite(a2))
    ip = sel[np.argmax(a2[sel])]
    peak, ph0 = a2[ip], phase[ip]
    r_half = r_phase = np.nan
    for j in range(ip + 1, len(rc)):
        if np.isnan(r_half) and a2[j] < 0.5 * peak:
            f = (a2[j - 1] - 0.5 * peak) / (a2[j - 1] - a2[j])
            r_half = rc[j - 1] + f * (rc[j] - rc[j - 1])
        d = abs((phase[j] - ph0 + 90) % 180 - 90)
        if np.isnan(r_phase) and d > PHASE_TOL:
            r_phase = rc[j]
    return dict(R_peak=float(rc[ip]), A2_peak=float(peak), R_half=float(r_half), R_phase=float(r_phase))


def baryons(f, S):
    F = ssl.family_files("sormani22")
    return agama.Potential(agama.Potential(file=str(F["baryon_axi"])),
                           agama.Potential(file=str(F["baryon_full"]), scale=[f * S, S]),
                           agama.Potential(file=str(F["baryon_axi"]), scale=[-f * S, S]))


def surface_density(pot, x, y):
    """Sigma(x, y) = int_{-ZMAX}^{ZMAX} rho dz on a sinh-spaced z grid (fine near the plane)."""
    z = 0.05 * np.sinh(np.linspace(-np.arcsinh(ZMAX / 0.05), np.arcsinh(ZMAX / 0.05), 121))
    pts = np.column_stack([np.repeat(x, len(z)), np.repeat(y, len(z)), np.tile(z, len(x))])
    rho = pot.density(pts).reshape(len(x), len(z))
    return np.trapezoid(rho, z, axis=1)


def model_profiles(pot):
    rc = 0.5 * (R_EDGES[:-1] + R_EDGES[1:])
    phg = np.linspace(0, 2 * np.pi, 72, endpoint=False)
    RR, PP = np.meshgrid(rc, phg, indexing="ij")
    sig = surface_density(pot, (RR * np.cos(PP)).ravel(), (RR * np.sin(PP)).ravel()).reshape(RR.shape)
    c, s = (sig * np.cos(2 * PP)).sum(1), (sig * np.sin(2 * PP)).sum(1)
    return np.hypot(c, s) / sig.sum(1), np.degrees(0.5 * np.arctan2(s, c))


def residual_map(H, xc):
    """(Sigma - <Sigma>_phi) / <Sigma>_phi with the ring mean taken in 0.25 kpc rings."""
    X, Y = np.meshgrid(xc, xc, indexing="ij")
    R = np.hypot(X, Y)
    k = np.clip(np.digitize(R, R_EDGES) - 1, 0, len(R_EDGES) - 2)
    mean = np.bincount(k.ravel(), H.ravel(), len(R_EDGES) - 1) / np.bincount(k.ravel(), minlength=len(R_EDGES) - 1)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = H / mean[k] - 1
    out[R > LIM] = np.nan
    return out


def main():
    design = pd.read_csv(RESULTS_DIR / RUN / "design.csv").set_index("idx")
    p = design.loc[IDX]
    keep = np.load(MASK)
    rundir = Path(os.environ.get("MIRA_DR4_RUNS", Path.home() / "mira_dr4_runs")) / RUN
    traj = np.load(rundir / f"traj_{IDX:03d}.npy", mmap_mode="r")
    t = ssl.times_for_traj(traj)
    snaps = np.flatnonzero(t >= ssl.T_MIN_GYR - 1e-9)
    pos = np.asarray(traj[keep][:, snaps, :3], dtype=float)           # (n_star, n_snap, 3)
    nstar, nsnap = pos.shape[:2]
    star = np.repeat(np.arange(nstar), nsnap)
    x, y, z = (pos[..., i].ravel() for i in range(3))
    inz = np.abs(z) < ZMAX
    print(f"library idx {IDX}: Omega {p.Omega_abs:.2f}, phi {p.phi_b_deg:.1f}, S {p.S:.3f}, bar_frac {p.bar_frac:.3f}; "
          f"{nstar:,} stars x {nsnap} snapshots (t {t[snaps[0]]:.2f}-{t[snaps[-1]]:.2f} Gyr); {inz.mean():.3f} within |z| < {ZMAX}")
    rc = 0.5 * (R_EDGES[:-1] + R_EDGES[1:])
    a2_lib, ph_lib = fourier_profile_points(x[inz], y[inz])
    phi_t = np.unwrap(np.arctan2(pos[..., 1], pos[..., 0]), axis=1)
    travel = np.degrees(np.abs(phi_t[:, -1] - phi_t[:, 0]))                # deg relative to the bar, over the library snapshots (0.30 -> 1 Gyr)
    rmean = np.hypot(pos[..., 0], pos[..., 1]).mean(1)
    drift = {f"{lo:g}-{hi:g}": dict(n=int(((rmean >= lo) & (rmean < hi)).sum()),
                                    median_deg=float(np.median(travel[(rmean >= lo) & (rmean < hi)])),
                                    frac_below_90deg=float(np.mean(travel[(rmean >= lo) & (rmean < hi)] < 90)))
             for lo, hi in [(0, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8)]}
    R_CR = corotation(float(p.bar_frac), float(p.S), float(p.Omega_abs))
    sun = (-R0 * np.cos(np.radians(p.phi_b_deg)), -R0 * np.sin(np.radians(p.phi_b_deg)))
    res = dict(point=dict(idx=IDX, Omega=float(p.Omega_abs), phi=float(p.phi_b_deg), S=float(p.S), f=float(p.bar_frac)),
               library=bar_length(rc, a2_lib, ph_lib), corotation_kpc=R_CR, sun_in_bar_frame=list(map(float, sun)),
               azimuth_travel_rel_bar_over_library_snapshots_0p30_to_1Gyr=drift)
    rng = np.random.default_rng(1)
    boots, a2b = [], []
    for _ in range(100):
        wstar = rng.multinomial(nstar, np.full(nstar, 1 / nstar)).astype(float)
        a, ph = fourier_profile_points(x[inz], y[inz], wstar[star[inz]])
        a2b.append(a)
        boots.append(bar_length(rc, a, ph))
    a2b = np.array(a2b)
    for k in ("R_half", "R_phase", "R_peak", "A2_peak"):
        v = np.array([b[k] for b in boots], float)
        res["library"][k + "_p16_p84"] = [float(np.nanpercentile(v, 16)), float(np.nanpercentile(v, 84))]
    models = {"best fit": (float(p.bar_frac), float(p.S)), "published, S = f = 1": (1.0, 1.0),
              "posterior median S 1.37, f 0.96": (0.96, 1.37)}
    prof = {}
    for lab, (f, S) in models.items():
        a2, ph = model_profiles(baryons(f, S))
        prof[lab] = (a2, ph)
        bl = bar_length(rc, a2, ph)
        bl.pop("R_phase")                                               # phase = 0 by construction
        res[f"model: {lab}"] = dict(f=f, S=S, **bl)
    for k, v in res.items():
        print(f"  {k}: {v}")
    json.dump(res, open(RESULTS_DIR / "dr4_mira_best_fit_bar_length.json", "w"), indent=1)

    # maps
    edges = np.arange(-LIM, LIM + 1e-9, PIX)
    xc = 0.5 * (edges[:-1] + edges[1:])
    H, _, _ = np.histogram2d(x[inz], y[inz], bins=[edges, edges])
    H = H / (nsnap * PIX ** 2)                                          # stars per kpc^2 (time average)
    X, Y = np.meshgrid(xc, xc, indexing="ij")
    Sig = surface_density(baryons(float(p.bar_frac), float(p.S)), X.ravel(), Y.ravel()).reshape(X.shape)
    set_style()
    fig, ax = plt.subplots(2, 3, figsize=(17, 10.5), layout="constrained")
    L, M = res["library"], res["model: best fit"]
    for row, (img, unit, title, bl) in enumerate([
            (H, "stars kpc$^{-2}$ (time average)", f"best-fit library (idx {IDX}), log P ≤ 2.6 Miras:\nstacked orbits, "
             f"t {t[snaps[0]]:.2f}–{t[snaps[-1]]:.2f} Gyr (pipeline snapshots), |z| < 3", L),
            (Sig, "M$_\\odot$ kpc$^{-2}$", f"trial potential's baryons at the same point\n(S {p.S:.3f}, bar_frac "
             f"{p.bar_frac:.3f}), |z| < 3", M)]):
        a = ax[row, 0]
        vmax = np.nanpercentile(img[img > 0], 99.9)
        im = a.imshow(np.ma.masked_less_equal(img, 0).T, origin="lower", extent=[-LIM, LIM, -LIM, LIM], cmap=CMAP_SEQ_W,
                      norm=LogNorm(vmax / 1e3, vmax), interpolation="nearest")
        fig.colorbar(im, ax=a, shrink=0.8, label=unit)
        a.set(xlabel="x [kpc] (bar major axis)", ylabel="y [kpc]", aspect="equal", title=title)
        a.title.set_fontsize(9)
        b = ax[row, 1]
        r = residual_map(img, xc)
        im = b.imshow(r.T, origin="lower", extent=[-LIM, LIM, -LIM, LIM], cmap="coolwarm", norm=TwoSlopeNorm(0, -0.6, 0.6),
                      interpolation="nearest")
        fig.colorbar(im, ax=b, shrink=0.8, label="(Σ − ⟨Σ⟩_φ) / ⟨Σ⟩_φ")
        b.set(xlabel="x [kpc] (bar major axis)", ylabel="y [kpc]", aspect="equal",
              title=f"non-axisymmetric part\ncircles: R_half (solid), R_phase (dashed), corotation {R_CR:.2f} kpc (dotted)")
        b.title.set_fontsize(9)
        for aa in (a, b):
            for key, ls in (("R_half", "-"), ("R_phase", "--")):
                if np.isfinite(bl.get(key, np.nan)):
                    aa.add_patch(plt.Circle((0, 0), bl[key], fill=False, color=INK, lw=1.2, ls=ls))
            aa.add_patch(plt.Circle((0, 0), R_CR, fill=False, color=INK_2, lw=1.0, ls=":"))
            aa.plot(*sun, marker="o", ms=9, mfc="none", mec=INK, mew=1.5)
            aa.plot(*sun, marker=".", ms=3, color=INK)
            aa.text(sun[0] + 0.3, sun[1] - 0.6, "Sun", fontsize=8, color=INK)
    a = ax[0, 2]
    lo, hi = np.nanpercentile(a2b, [16, 84], axis=0)
    a.fill_between(rc, lo, hi, color=ACCENT, alpha=0.25, lw=0)
    a.plot(rc, a2_lib, "o-", color=ACCENT, ms=3, lw=2, label=f"library: R_half {L['R_half']:.2f}, R_phase {L['R_phase']:.2f} kpc")
    cols = [INK, BLUE_RAMP[3], BLUE_RAMP[6]]
    for (lab, (a2, ph)), c in zip(prof.items(), cols):
        m = res[f"model: {lab}"]
        a.plot(rc, a2, "-", color=c, lw=1.8, label=f"model {lab}: R_half {m['R_half']:.2f} kpc")
    a.axvline(R_CR, color=INK_2, ls=":", lw=1)
    a.set(xlabel="R [kpc]", ylabel="A2 / A0 of the surface density", xlim=(0, 8), ylim=(0, 0.6),
          title=f"m = 2 amplitude (dotted: corotation {R_CR:.2f} kpc)")
    a.legend(frameon=False, fontsize=7.5, loc="upper right")
    a = ax[1, 2]
    a.plot(rc, ph_lib, "o-", color=ACCENT, ms=3, lw=2, label="library")
    for (lab, (a2, ph)), c in zip(prof.items(), cols):
        a.plot(rc, ph, "-", color=c, lw=1.8, label=f"model, {lab} (0 by construction)")
    a.axhspan(-PHASE_TOL, PHASE_TOL, color="#ecebe7", lw=0, label=f"±{PHASE_TOL:g}° of the bar axis")
    a.set(xlabel="R [kpc]", ylabel="m = 2 phase [deg] (0 = bar major axis)", xlim=(0, 8), ylim=(-90, 90),
          title="m = 2 phase")
    a.legend(frameon=False, fontsize=7.5)
    fig.suptitle(f"Gaia DR4 Miras (log P ≤ 2.6), Sormani+22 family, best-fit point: Ω_b {p.Omega_abs:.2f}, φ_b "
                 f"{p.phi_b_deg:.1f}°, S {p.S:.3f}, bar_frac {p.bar_frac:.3f}: how long is the bar?", fontsize=11,
                 x=0.01, ha="left")
    savefig(fig, "dr4_mira_best_fit_library_surface_density_and_bar_length")


if __name__ == "__main__":
    main()
