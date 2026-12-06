"""Are our bar pattern speeds consistent with the bar-resonance features near the Sun? First look with Gaia DR4 (user, 2026-12-06:
"download the new data in Gaia DR4 to inspect whether the pattern speed we find is consistent with the resonance features we see in
the solar-neighbourhood halo and disc"; disc in (L_z, J_R); halo as the contrast maps of Dillamore et al. 2025, Fig. 4 (v_R, L_z/R0)
and Fig. 6 (R, v_R)).

Data: gaia_dr4_rv_sample_query.py (DR4 RV + (parallax - tentative_parallax_bias)/error > 5), further cut here to
astrometry_origin = all_source_astrometry and RUWE < 1.4; distance 1 / parallax_corrected.
Solar frame: the STANDARD one, the same for both models (user, 2026-12-06: "remake these figures with the standard choice ... don't
trust our results for the solar radius and velocity yet"): R0 = 8.178 kpc (GRAVITY 2019), solar motion relative to the LSR
(U, W) = (11.1, 7.25) km/s (Schoenrich, Binney & Dehnen 2010) and total v_phi_sun = 247.4 km/s from the proper motion of Sgr A*
(Reid & Brunthaler 2004) -- exactly the frame of Dillamore et al. (2025) and Hunter et al. (2024); z_sun 20.8 pc (Bennett & Bovy 2019;
Dillamore puts the Sun in the plane). (Until 2026-12-06 evening each model used its own fitted / default frame.)
Models (frame-FIXED fits, symmetrised library, stationarity term tau 0.1, geometric 20 rings):
  Hunter+24  Omega_b 32.15 (27.41-34.00)        Sormani+22  Omega_b 35.50 (34.27-36.38)
Resonances (as Dillamore et al. 2025 for their dashed lines): the EXACT resonant orbits of the azimuthally averaged potential
(bar_frac = 0 member of the family = fixed + axisymmetrised baryons), i.e. r = -(Omega_phi - Omega_b) / Omega_R = l/m with
AGAMA ActionFinder frequencies: CR r = 0, OLR 1/2, 4:1 OLR 1/4, 1:1 r = 1, ILR -1/2. Separatrices (trapping widths) are NOT computed.
Panels:
  (1) halo / local velocity space (Dillamore Fig. 4 volume and cuts): |R - R0| < 1 kpc, |phi - phi_sun| < pi/12, |z| < 2 kpc,
      parallax/error > 10; n(v_R, L_z/R0) (log), the antisymmetric part n(v_R) - n(-v_R) (positive part, as Dillamore), and the
      one-sided binomial significance of each excess; resonance curves from a (v_R, v_phi) grid at the Sun (v_z = 0).
  (2) radial phase space (Dillamore Fig. 6): 0 < L_z < 500 kpc km/s, |phi - phi_sun| < pi/12, |z| < 2 kpc, parallax/error > 10;
      column-normalised n(R, v_R) and its antisymmetric part; CR and OLR tracks of the planar resonant orbit at L_z = 250.
  (3) disc action space (Trick et al. 2019 style): heliocentric distance < 1.5 kpc, parallax/error > 5, |z| < 1 kpc; n(L_z, sqrt J_R)
      (log), its unsharp-mask contrast, and the fraction moving inward (Trick colours: blue inward, red outward; Trick et al. 2021: an
      OLR / 1:1 line separates an outward from an inward stripe, with an overdensity ridge at high J_R to its right); resonance lines =
      contour r = l/m of the binned median r of the stars.
  (4) R - v_phi (Antoja et al. 2018; Fragkoudi et al. 2019): |phi - phi_sun| < pi/12, |z| < 0.5 kpc, parallax/error > 5, 4 < R < 13 kpc;
      density contrast and <v_R>; resonances of circular orbits as v_phi = L_res / R.
No globular-cluster mask (Dillamore masks GCs within 5 kpc; the main nearby GCs fall outside the local volume) -- caveat.
Usage: python resonance_check_gaia_dr4.py --extract   (once the download is complete)  ;  --plot
Output: $MIRA_DR4_RUNS/gaia_dr4_rv_plx5/local_<model>.npz; figures/gaia_dr4_bar_resonances_*_<model>.png; results/resonance_check_gaia_dr4.json
"""
import argparse
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import agama

import observe
import steady_state_likelihood as ssl
from common import RESULTS_DIR, set_style, savefig, INK, INK_2, ACCENT, BLUE_RAMP

DIR = Path(os.environ.get("MIRA_DR4_RUNS", Path.home() / "mira_dr4_runs")) / "gaia_dr4_rv_plx5"
Z_SUN = 0.0208
STANDARD_FRAME = dict(R0=8.178, vsun=(11.1, 247.4, 7.25))       # GRAVITY 2019; Schoenrich+10 (U, W); Sgr A* proper motion (v_phi)
MODELS = {"hunter24": dict(label="Hunter+24 fit (frame fixed, stationarity τ 0.1)", galaxy="mw", Omega=32.15, **STANDARD_FRAME),
          "sormani22": dict(label="Sormani+22 fit (frame fixed, stationarity τ 0.1)", galaxy="sormani22", Omega=35.50, **STANDARD_FRAME)}
RES = [("CR", 0.0, ACCENT), ("OLR", 0.5, BLUE_RAMP[5]), ("4:1 OLR", 0.25, BLUE_RAMP[3]), ("1:1", 1.0, "#2a9d5c"), ("ILR", -0.5, INK_2)]
COLS = ["ra", "dec", "parallax", "tentative_parallax_bias", "parallax_error", "pmra", "pmdec", "radial_velocity", "ruwe", "astrometry_origin", "mh"]


def to_cyl(x, y, z, vx, vy, vz):
    R = np.hypot(x, y)
    phi = np.arctan2(y, x)
    vR = (x * vx + y * vy) / R
    vphi = -(x * vy - y * vx) / R                     # positive along rotation (project convention)
    return R, phi, z, vR, vphi


def extract():
    parts = sorted(DIR.glob("chunk_*.parquet"))
    keep = {k: {n: [] for n in ("halo", "fig6", "disc", "rvphi")} for k in MODELS}
    n_in = n_q = 0
    for p in parts:
        d = pq.read_table(p, columns=COLS).to_pandas()
        n_in += len(d)
        pc = d.parallax - d.tentative_parallax_bias
        poe = pc / d.parallax_error
        m = (d.astrometry_origin == "all_source_astrometry") & (d.ruwe < 1.4) & (poe > 5) & (pc > 1 / 6.0)
        d, pc, poe = d[m], pc[m].values, poe[m].values
        n_q += len(d)
        l, b, pml, pmb = agama.transformCelestialCoords(agama.fromICRStoGalactic, np.radians(d.ra.values), np.radians(d.dec.values),
                                                       d.pmra.values, d.pmdec.values)
        dist = 1.0 / pc
        for k, mo in MODELS.items():
            observe.FRAME = dict(galcen_distance=mo["R0"], z_sun=Z_SUN, galcen_v_sun=mo["vsun"])
            xv = np.column_stack(observe.to_galactocentric(np.degrees(l), np.degrees(b), dist, pml, pmb, d.radial_velocity.values))
            R, phi, z, vR, vphi = to_cyl(*xv.T)
            dphi = np.angle(np.exp(1j * (phi - np.pi)))     # the Sun sits at x = -R0, phi = pi
            Lz = R * vphi
            base = (np.abs(dphi) < np.pi / 12) & (np.abs(z) < 2) & (poe > 10)
            sel = {"halo": base & (np.abs(R - mo["R0"]) < 1), "fig6": base & (Lz > 0) & (Lz < 500),
                   "disc": (dist < 1.5) & (np.abs(z) < 1),
                   "rvphi": (np.abs(dphi) < np.pi / 12) & (np.abs(z) < 0.5) & (R > 4) & (R < 13)}
            for n, s in sel.items():
                keep[k][n].append(np.column_stack([xv[s], R[s], vR[s], vphi[s], Lz[s], d.mh.values[s], poe[s]]).astype(np.float32))
        print(f"{p.name}: {len(d):,} kept of the chunk", flush=True)
    for k in MODELS:
        out = {n: np.vstack(v) for n, v in keep[k].items()}
        np.savez(DIR / f"local_{k}.npz", cols=np.array(["x", "y", "z", "vx", "vy", "vz", "R", "vR", "vphi", "Lz", "mh", "poe"]), **out)
        print(f"{k}: " + ", ".join(f"{n} {len(v):,}" for n, v in out.items()) + f" (from {n_in:,} downloaded, {n_q:,} after quality cuts)", flush=True)


def axi(mo):
    return ssl.bar_aligned_potential(0.0, 1.0, mo["galaxy"])           # bar_frac = 0: fixed + axisymmetrised baryons


def ratio(af, xv, Om):
    act, fr = af(xv, actions=True, frequencies=True)
    Om_R, Om_phi = fr[:, 0], -fr[:, 2]                                 # prograde positive (the disc has L_z < 0 in these axes)
    return -(Om_phi - Om) / Om_R, act


def contrast(h, sig=3.0):
    """Unsharp mask: log10 of the counts minus log10 of the counts smoothed with a Gaussian of `sig` pixels."""
    from scipy.ndimage import gaussian_filter
    return np.log10(h + 1.0) - np.log10(gaussian_filter(h, sig) + 1.0)


def antisym(h):
    return h - h[::-1, :]


def binom_logp(h):
    """-log10 one-sided binomial p of an excess at (v_R, .) over its mirror (-v_R, .), p = 0.5 (Dillamore et al. 2025)."""
    from scipy.stats import binom
    n = h + h[::-1, :]
    p = binom.sf(h - 1, n, 0.5)
    return -np.log10(np.clip(p, 1e-300, 1))


def plot():
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    set_style()
    agama.setUnits(mass=1, length=1, velocity=1)
    summary = {}
    for k, mo in MODELS.items():
        f = np.load(DIR / f"local_{k}.npz")
        c = list(f["cols"])
        pot = axi(mo)
        af = agama.ActionFinder(pot)
        R0, Om = mo["R0"], mo["Omega"]
        # resonance curves on a (v_R, v_phi) grid at the Sun
        vr_g, vp_g = np.linspace(-420, 420, 211), np.linspace(-250, 420, 168)
        VR, VP = np.meshgrid(vr_g, vp_g, indexing="ij")
        # at the Sun, (x, y) = (-R0, 0): v_R = (x v_x + y v_y)/R = -v_x and prograde v_phi = -(x v_y - y v_x)/R = v_y
        xv = np.column_stack([np.full(VR.size, -R0), np.zeros(VR.size), np.full(VR.size, Z_SUN), -VR.ravel(), VP.ravel(), np.zeros(VR.size)])
        rg = ratio(af, xv, Om)[0].reshape(VR.shape)
        H = f["halo"]
        bins = (np.arange(-420, 421, 10), np.arange(-250, 421, 10))
        h, _, _ = np.histogram2d(H[:, c.index("vR")], H[:, c.index("Lz")] / R0, bins=bins)
        fig, ax = plt.subplots(1, 3, figsize=(20, 6.6), layout="constrained")
        ext = [bins[0][0], bins[0][-1], bins[1][0], bins[1][-1]]
        im = ax[0].imshow(np.ma.masked_equal(h, 0).T, origin="lower", extent=ext, aspect="auto", cmap="Greys", norm=LogNorm(1, h.max()))
        fig.colorbar(im, ax=ax[0], label="stars per 10 × 10 km/s")
        A = np.clip(antisym(h), 0, None)
        im = ax[1].imshow(np.ma.masked_equal(A, 0).T, origin="lower", extent=ext, aspect="auto", cmap="Greys", norm=LogNorm(1, max(A.max(), 2)))
        fig.colorbar(im, ax=ax[1], label="n(v_R) − n(−v_R), positive part")
        S = binom_logp(h)
        im = ax[2].imshow(np.ma.masked_less(S, 1.3).T, origin="lower", extent=ext, aspect="auto", cmap="viridis", vmin=1.3, vmax=10)
        fig.colorbar(im, ax=ax[2], label="−log10 p (excess over the mirror bin), shown where p < 0.05")
        for a in ax[1:]:
            for name, r, col in RES:
                cs = a.contour(VR, VP, rg, levels=[r], colors=[col], linewidths=1.4, linestyles="--")
                a.plot([], [], "--", color=col, label=f"{name} (r = {r:g})")
            a.legend(frameon=False, fontsize=7.5, loc="upper left")
        for a, t in zip(ax, ("density", "antisymmetric part (as Dillamore et al. 2025, Fig. 4)", "significance of the asymmetry")):
            a.set(xlabel="v_R [km/s]", ylabel="L_z / R0 [km/s]", title=t, xlim=(-420, 420), ylim=(-250, 420))
        fig.suptitle(f"Gaia DR4 (RV, (ϖ − bias)/σ > 10, RUWE < 1.4), |R − R0| < 1 kpc, |φ − φ☉| < π/12, |z| < 2 kpc: {len(H):,} stars. "
                     f"{mo['label']}: Ω_b = {Om:g} km/s/kpc; standard solar frame (R0 {R0} kpc, v☉ (11.1, 247.4, 7.25)); dashed: exact resonant orbits, azimuthally averaged potential",
                     fontsize=10.5, x=0.01, ha="left")
        savefig(fig, f"gaia_dr4_bar_resonances_local_velocity_space_{k}")
        plt.close(fig)

        # (R, v_R) at 0 < L_z < 500 with the CR / OLR tracks at L_z = 250
        F6 = f["fig6"]
        rb, vb = np.arange(4, 16.01, 0.25), np.arange(-420, 421, 10)
        h6, _, _ = np.histogram2d(F6[:, c.index("R")], F6[:, c.index("vR")], bins=(rb, vb))
        hn = h6 / np.maximum(h6.sum(1, keepdims=True), 1)
        Lz0, tracks = 250.0, {}
        vr0 = np.linspace(-500, 0, 2001)
        for name, r, col in RES[:2] + RES[3:4]:
            xv0 = np.column_stack([np.full(len(vr0), -R0), np.zeros(len(vr0)), np.zeros(len(vr0)), -vr0, np.full(len(vr0), Lz0 / R0), np.zeros(len(vr0))])
            rr = ratio(af, xv0, Om)[0] - r
            s = np.flatnonzero(np.sign(rr[:-1]) != np.sign(rr[1:]))
            if not len(s):
                continue
            j = s[-1]
            v_at = vr0[j] - rr[j] * (vr0[j + 1] - vr0[j]) / (rr[j + 1] - rr[j])
            E = pot.potential([-R0, 0, 0]) + 0.5 * (v_at ** 2 + (Lz0 / R0) ** 2)
            Rg = np.linspace(0.5, 20, 800)
            v2 = 2 * (E - pot.potential(np.column_stack([Rg, 0 * Rg, 0 * Rg]))) - Lz0 ** 2 / Rg ** 2
            ok = v2 > 0
            tracks[name] = (Rg[ok], np.sqrt(v2[ok]), col, float(v_at))
        fig, ax = plt.subplots(1, 2, figsize=(16, 6.4), layout="constrained")
        im = ax[0].imshow(hn.T, origin="lower", extent=[rb[0], rb[-1], vb[0], vb[-1]], aspect="auto", cmap="Greys", vmax=np.percentile(hn[hn > 0], 99))
        fig.colorbar(im, ax=ax[0], label="column-normalised density")
        A6 = antisym(h6.T).T
        A6 = A6 / np.maximum(h6.sum(1, keepdims=True), 1)
        lim = np.percentile(np.abs(A6[h6 > 0]), 99)
        im = ax[1].imshow(A6.T, origin="lower", extent=[rb[0], rb[-1], vb[0], vb[-1]], aspect="auto", cmap="RdBu_r", vmin=-lim, vmax=lim)
        fig.colorbar(im, ax=ax[1], label="[n(v_R) − n(−v_R)] / column total (red: excess at this v_R)")
        for name, (Rg, vv, col, v_at) in tracks.items():
            for a in ax:
                a.plot(Rg, -vv, "--", color=col, lw=1.4, label=f"{name}, L_z = 250 (v_R at R0: {v_at:.0f} km/s)" if a is ax[1] else None)
                a.plot(Rg, vv, "--", color=col, lw=1.0, alpha=0.6)
        ax[1].legend(frameon=False, fontsize=8, loc="upper right")
        for a, t in zip(ax, ("column-normalised n(R, v_R)", "antisymmetric part (as Dillamore et al. 2025, Fig. 6)")):
            a.set(xlabel="R [kpc]", ylabel="v_R [km/s]", title=t, xlim=(rb[0], rb[-1]), ylim=(-420, 420))
        fig.suptitle(f"Gaia DR4, 0 < L_z < 500 kpc km/s, |φ − φ☉| < π/12, |z| < 2 kpc, (ϖ − bias)/σ > 10: {len(F6):,} stars. {mo['label']}: "
                     f"Ω_b = {Om:g}; dashed: planar resonant orbits at L_z = 250 in the azimuthally averaged potential", fontsize=10.5, x=0.01, ha="left")
        savefig(fig, f"gaia_dr4_bar_resonances_radial_phase_space_{k}")
        plt.close(fig)

        # disc in (L_z, sqrt J_R)
        D = f["disc"]
        rng = np.random.default_rng(1)
        sub = D[rng.choice(len(D), min(len(D), 3_000_000), replace=False)]
        r_s, act = ratio(af, sub[:, :6].astype(np.float64), Om)
        Lz, JR = -act[:, 2], act[:, 0]
        vR = sub[:, c.index("vR")]
        lb, jb = np.linspace(0, 3200, 161), np.linspace(0, 16, 81)
        hd, _, _ = np.histogram2d(Lz, np.sqrt(JR), bins=(lb, jb))
        hin, _, _ = np.histogram2d(Lz[vR < 0], np.sqrt(JR[vR < 0]), bins=(lb, jb))
        med = pd.DataFrame(dict(i=np.digitize(Lz, lb), j=np.digitize(np.sqrt(JR), jb), r=r_s)).groupby(["i", "j"]).r.median()
        M = np.full(hd.shape, np.nan)
        for (i, j), v in med.items():
            if 1 <= i <= hd.shape[0] and 1 <= j <= hd.shape[1] and hd[i - 1, j - 1] >= 5:
                M[i - 1, j - 1] = v
        lc, jc = 0.5 * (lb[1:] + lb[:-1]), 0.5 * (jb[1:] + jb[:-1])
        fig, ax = plt.subplots(1, 3, figsize=(25, 6.4), layout="constrained")
        im = ax[0].imshow(np.ma.masked_equal(hd, 0).T, origin="lower", extent=[lb[0], lb[-1], jb[0], jb[-1]], aspect="auto", cmap="Greys",
                          norm=LogNorm(1, hd.max()))
        fig.colorbar(im, ax=ax[0], label="stars per pixel")
        con = contrast(hd)
        im = ax[1].imshow(np.ma.masked_where(hd < 5, con).T, origin="lower", extent=[lb[0], lb[-1], jb[0], jb[-1]], aspect="auto", cmap="RdBu_r",
                          vmin=-0.12, vmax=0.12)
        fig.colorbar(im, ax=ax[1], label="density contrast: log10 n − log10 (n smoothed, σ = 3 pixels)")
        fin = np.where(hd >= 20, hin / np.maximum(hd, 1), np.nan)
        im = ax[2].imshow(fin.T, origin="lower", extent=[lb[0], lb[-1], jb[0], jb[-1]], aspect="auto", cmap="RdBu", vmin=0.3, vmax=0.7)
        fig.colorbar(im, ax=ax[2], label="fraction moving inward (blue: inward, red: outward; Trick et al. colours)")
        for a in ax:
            for name, r, col in RES:
                if np.nanmin(M) < r < np.nanmax(M):
                    a.contour(lc, jc, M.T, levels=[r], colors=[col], linewidths=1.4, linestyles="--")
                    a.plot([], [], "--", color=col, label=name)
            a.set(xlabel="L_z [kpc km/s] (prograde positive)", ylabel="√J_R [√(kpc km/s)]", xlim=(500, 3200), ylim=(0, 16))
            a.legend(frameon=False, fontsize=8, loc="upper right")
        ax[0].set_title("density"); ax[1].set_title("density contrast (unsharp mask)")
        ax[2].set_title("v_R asymmetry (Trick et al. 2019, 2021): an OLR / 1:1 line separates an outward from an inward stripe")
        fig.suptitle(f"Gaia DR4 disc stars within 1.5 kpc, |z| < 1 kpc, (ϖ − bias)/σ > 5 ({len(sub):,} of {len(D):,}); actions in the azimuthally "
                     f"averaged {mo['label']}: Ω_b = {Om:g}; dashed: exact resonances", fontsize=10.5, x=0.01, ha="left")
        savefig(fig, f"gaia_dr4_bar_resonances_disc_action_space_{k}")
        plt.close(fig)
        # R - v_phi plane (Antoja et al. 2018; Fragkoudi et al. 2019): contrast and <v_R>, resonances at J_R = 0 as v_phi = L_res / R
        Q = f["rvphi"]
        Rq, vpq, vRq = Q[:, c.index("R")], Q[:, c.index("vphi")], Q[:, c.index("vR")]
        rb2, pb2 = np.arange(4, 13.001, 0.05), np.arange(120, 320.001, 2)
        hq, _, _ = np.histogram2d(Rq, vpq, bins=(rb2, pb2))
        sq, _, _ = np.histogram2d(Rq, vpq, bins=(rb2, pb2), weights=vRq)
        Rc_ = np.linspace(2, 20, 3601)
        vc_ = np.sqrt(-pot.force(np.column_stack([Rc_, 0 * Rc_, 0 * Rc_]))[:, 0] * Rc_)
        Om_c = vc_ / Rc_
        kap = np.sqrt(Rc_ * np.gradient(Om_c ** 2, Rc_) + 4 * Om_c ** 2)
        rr_c = -(Om_c - Om) / kap
        Lres = {}
        for name, r, col in RES:
            j = np.flatnonzero(np.sign(rr_c[:-1] - r) != np.sign(rr_c[1:] - r))
            if len(j):
                Lres[name] = (float(np.interp(r, rr_c[j[0]:j[0] + 2], (Rc_ * vc_)[j[0]:j[0] + 2])), col)
        fig, ax = plt.subplots(1, 2, figsize=(18, 6.6), layout="constrained")
        im = ax[0].imshow(np.ma.masked_where(hq < 5, contrast(hq)).T, origin="lower", extent=[rb2[0], rb2[-1], pb2[0], pb2[-1]], aspect="auto",
                          cmap="RdBu_r", vmin=-0.15, vmax=0.15)
        fig.colorbar(im, ax=ax[0], label="density contrast: log10 n − log10 (n smoothed, σ = 3 pixels)")
        mvr = np.where(hq >= 10, sq / np.maximum(hq, 1), np.nan)
        im = ax[1].imshow(mvr.T, origin="lower", extent=[rb2[0], rb2[-1], pb2[0], pb2[-1]], aspect="auto", cmap="RdBu_r", vmin=-20, vmax=20)
        fig.colorbar(im, ax=ax[1], label="⟨v_R⟩ [km/s] (red: outward)")
        Rl = np.linspace(4, 13, 200)
        for a in ax:
            for name, (L, col) in Lres.items():
                a.plot(Rl, L / Rl, "--", color=col, lw=1.4, label=f"{name}: L_z = {L:.0f} (circular orbits)")
            a.set(xlabel="R [kpc]", ylabel="v_φ [km/s]", xlim=(rb2[0], rb2[-1]), ylim=(pb2[0], pb2[-1]))
            a.legend(frameon=False, fontsize=7.5, loc="lower left")
        ax[0].set_title("density contrast (the ridges of Antoja et al. 2018)"); ax[1].set_title("⟨v_R⟩ (as Fragkoudi et al. 2019)")
        fig.suptitle(f"Gaia DR4, |φ − φ☉| < π/12, |z| < 0.5 kpc, (ϖ − bias)/σ > 5: {len(Q):,} stars, standard solar frame. {mo['label']}: Ω_b = {Om:g}; "
                     "dashed: resonances of near-circular orbits (J_R = 0) in the azimuthally averaged potential, v_φ = L_res / R", fontsize=10.5, x=0.01, ha="left")
        savefig(fig, f"gaia_dr4_bar_resonances_R_vphi_ridges_{k}")
        plt.close(fig)
        summary[k] = dict(n_halo=int(len(H)), n_fig6=int(len(F6)), n_disc=int(len(D)), n_rvphi=int(len(Q)), Omega=Om,
                          Lres_circular={n: v[0] for n, v in Lres.items()},
                          tracks_vR_at_R0_Lz250={n: t[3] for n, t in tracks.items()})
        print(k, summary[k], flush=True)
    json.dump(summary, open(RESULTS_DIR / "resonance_check_gaia_dr4.json", "w"), indent=1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--extract", action="store_true")
    ap.add_argument("--plot", action="store_true")
    a = ap.parse_args()
    if a.extract:
        extract()
    if a.plot:
        plot()


if __name__ == "__main__":
    main()
