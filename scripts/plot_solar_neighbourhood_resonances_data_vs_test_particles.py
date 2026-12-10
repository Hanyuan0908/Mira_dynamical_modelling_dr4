"""Gaia DR4 against the test-particle simulations of our two FINAL bar fits (solar_neighbourhood_resonances_test_particles.py), drawn as
the figures of Chiba, Friske & Schoenrich (2021, Fig. 1) and Dillamore et al. (2025, Figs. 4 and 6), plus 1D profiles that turn the
comparison into numbers (user, 2026-12-09: "remake the figure in their paper to verify our pattern speed ... in Hunter+24 and Sormani+22
potential (both with bar strength prior)").

--prep   caches the DR4 inputs (from resonance_check_gaia_dr4.py extract; standard solar frame R0 8.178, v_sun (11.1, 247.4, 7.25)):
         stars within 300 pc of the Sun (the 'disc' sample: d < 1.5 kpc, |z| < 1, parallax/error > 5) with their actions in each
         model's azimuthally averaged potential; <v_R>(L_z, phi) and n(R, phi) of the 'rvphi' sample (|phi - phi_sun| < 15 deg, |z| < 0.5,
         4 < R < 13, parallax/error > 5); n(v_R, L_z/R0) of the Dillamore volume (|R - R0| < 1, |phi - phi_sun| < 15 deg, |z| < 2,
         parallax/error > 10); R, v_R of the low-L_z sample (0 < L_z < 500, same cuts). -> $RUNS/.../gaia_dr4_cache.npz
--plot   figures:
  (1) figures/solar_neighbourhood_velocity_action_and_mean_vR_gaia_dr4_vs_<model>_final_fit_constant_and_slowing_bar.png
      Chiba et al. (2021) Fig. 1 layout. Rows: DR4; constant bar; slowing bar (eta 0.003). Columns: f(v_R, v_phi) within 300 pc (model:
      backward integration at the Sun, cold disc); f(J_phi, J_R) within 300 pc (actions in the model's azimuthally averaged potential;
      model: the same velocity grid weighted by f); <v_R>(L_z, phi - phi_sun) (model: forward cold disc, |z| < 0.5, 4 < R < 13, reweighted
      in (R, phi) cells to the DR4 sample's spatial distribution, as Chiba et al. applied the Gaia distance selection). Lines as theirs:
      CR solid, OLR dashed (exact resonances of the azimuthally averaged potential; vertical lines: circular orbits).
  (2) figures/solar_neighbourhood_local_velocity_antisymmetry_gaia_dr4_vs_slowing_bar_test_particles_final_fits.png
      Dillamore et al. (2025) Fig. 4 layout. Rows: DR4; Hunter+24 slowing; Sormani+22 slowing (hot disc + halo DFs). Columns: n(v_R, L_z/R0);
      the antisymmetric part n(v_R) - n(-v_R), positive part; pixels with one-sided binomial p < 0.01 (their test). Dashed: exact
      resonances CR, 4:1 OLR, OLR, 1:1 (as their Fig. 5).
  (3) figures/low_angular_momentum_radial_phase_space_gaia_dr4_vs_slowing_bar_test_particles_final_fits.png
      Dillamore et al. (2025) Fig. 6 layout: 0 < L_z < 500, column-normalised n(R, v_R) and its antisymmetric part; CR / OLR tracks at L_z 250.
  (4) figures/solar_neighbourhood_resonance_feature_profiles_gaia_dr4_vs_final_bar_fits.png
      (a) local fractional v_R asymmetry against v_phi within 300 pc (|v_R| < 150); (b) <v_R> against L_z at |phi - phi_sun| < 5 deg;
      (c) peaks of the low-L_z inward streams (Iphicles, Beret; Dillamore et al. 2025 Sect. 6.1 recipe) against R. Numbers ->
      results/solar_neighbourhood_resonance_feature_profiles.{json,txt}.
"""
import argparse
import json

import numpy as np
import agama
from scipy.ndimage import gaussian_filter
from scipy.stats import binom

import resonance_check_gaia_dr4 as rc
import resonance_check_stream_peaks_gaia_dr4 as sp
import solar_neighbourhood_resonances_test_particles as tp
from common import RESULTS_DIR, set_style, savefig, INK, INK_2, ACCENT, BLUE_RAMP

agama.setUnits(mass=1, length=1, velocity=1)
R0 = tp.R0
CACHE = tp.OUT / "gaia_dr4_cache.npz"
COLS = ["x", "y", "z", "vx", "vy", "vz", "R", "vR", "vphi", "Lz", "mh", "poe"]
LZB, PHB = np.arange(800, 3000.1, 25), np.arange(-15, 15.01, 1.0)          # <v_R>(L_z, phi) bins
RB, PB = np.arange(4, 13.01, 0.25), np.arange(-15, 15.01, 1.0)             # reweighting cells (R, phi)
VB_D = (np.arange(-420, 421, 10), np.arange(-150, 401, 10))                # Dillamore n(v_R, L_z / R0)
RB6, VB6 = np.arange(4, 14.01, 0.25), np.arange(-420, 421, 10)              # Dillamore Fig. 6
HIST = {"constant": "constant bar", "slowing": "slowing bar (η = 0.003)"}
COL_MODEL = {("hunter24_vcfit", "constant"): "#7fbf9a", ("hunter24_vcfit", "slowing"): "#2a9d5c",
             ("hunter24", "constant"): BLUE_RAMP[3], ("hunter24", "slowing"): BLUE_RAMP[6], ("sormani22", "constant"): "#e8a36b",
             ("sormani22", "slowing"): ACCENT}


def dphi_rot(x, y):
    return -np.degrees(np.angle(np.exp(1j * (np.arctan2(y, x) - np.pi))))     # positive in the direction of rotation (data frame)


def prep():
    f = np.load(rc.DIR / "local_hunter24.npz")                               # standard frame (the file name is historical)
    c = list(f["cols"])
    assert c == COLS
    out = {}
    D = f["disc"]
    d = np.sqrt((D[:, 0] + R0) ** 2 + D[:, 1] ** 2 + (D[:, 2] - rc.Z_SUN) ** 2)
    L = D[d < 0.3].astype(np.float64)
    del D
    out["loc_vR"], out["loc_vphi"], out["loc_Lz"] = L[:, 7], L[:, 8], L[:, 9]
    for k in tp.FITS:
        act = agama.ActionFinder(tp.axi_potential(k))(L[:, :6], actions=True)
        out[f"loc_Jr_{k}"], out[f"loc_Jphi_{k}"] = act[:, 0], -act[:, 2]
    print(f"300 pc: {len(L):,} stars", flush=True)
    Q = f["rvphi"]
    ph = dphi_rot(Q[:, 0], Q[:, 1])
    out["lzphi_n"] = np.histogram2d(Q[:, 9], ph, bins=(LZB, PHB))[0]
    out["lzphi_s"] = np.histogram2d(Q[:, 9], ph, bins=(LZB, PHB), weights=Q[:, 7])[0]
    out["rphi_n"] = np.histogram2d(Q[:, 6], ph, bins=(RB, PB))[0]
    out["n_rvphi"] = len(Q)
    q10 = Q[:, 11] > 10                    # stricter parallax cut: test of the distance-error artefact at phi = phi_sun
    out["lzphi10_n"] = np.histogram2d(Q[q10, 9], ph[q10], bins=(LZB, PHB))[0]
    out["lzphi10_s"] = np.histogram2d(Q[q10, 9], ph[q10], bins=(LZB, PHB), weights=Q[q10, 7])[0]
    out["rphi10_n"] = np.histogram2d(Q[q10, 6], ph[q10], bins=(RB, PB))[0]
    out["n_rvphi10"] = int(q10.sum())
    near = np.abs(ph) < 5
    out["lz_prof_n"] = np.histogram(Q[near, 9], bins=LZB)[0]
    out["lz_prof_s"] = np.histogram(Q[near, 9], bins=LZB, weights=Q[near, 7])[0]
    del Q
    print("rvphi done", flush=True)
    H = f["halo"]
    out["dill_n"] = np.histogram2d(H[:, 7], H[:, 9] / R0, bins=VB_D)[0]
    out["n_dill"] = len(H)
    del H
    F6 = f["fig6"]
    out["f6_R"], out["f6_vR"] = F6[:, 6], F6[:, 7]
    np.savez(CACHE, **out)
    print(f"cached -> {CACHE}", flush=True)


def resonance_lines(k, Om=None):
    """Exact resonances of model k's azimuthally averaged potential at Omega_0: r(v_R, v_phi) at the Sun; L_z of circular orbits.
    Om: pattern speed (default: the fit's median; the 16 / 84 % values of tp.omega_interval give the error bands)."""
    Om = tp.fit(k)["Omega"] if Om is None else Om
    pot = tp.axi_potential(k)
    af = agama.ActionFinder(pot)
    vr_g, vp_g = np.linspace(-420, 420, 211), np.linspace(-250, 420, 168)
    VR, VP = np.meshgrid(vr_g, vp_g, indexing="ij")
    xv = np.column_stack([np.full(VR.size, -R0), np.zeros(VR.size), np.full(VR.size, 0.0), -VR.ravel(), VP.ravel(), np.zeros(VR.size)])
    r, act = rc.ratio(af, xv, Om)
    Rc_ = np.linspace(2, 20, 3601)
    vc_ = np.sqrt(-pot.force(np.column_stack([Rc_, 0 * Rc_, 0 * Rc_]))[:, 0] * Rc_)
    Om_c = vc_ / Rc_
    kap = np.sqrt(Rc_ * np.gradient(Om_c ** 2, Rc_) + 4 * Om_c ** 2)
    rr_c = -(Om_c - Om) / kap
    Lres = {}
    for name, rv in (("CR", 0.0), ("4:1 OLR", 0.25), ("OLR", 0.5), ("1:1", 1.0)):
        j = np.flatnonzero(np.sign(rr_c[:-1] - rv) != np.sign(rr_c[1:] - rv))
        if len(j):
            Lres[name] = float(np.interp(rv, rr_c[j[0]:j[0] + 2], (Rc_ * vc_)[j[0]:j[0] + 2]))
    Rg = np.linspace(4, 14, 201)
    tracks = {n: sp.track(pot, af, R0, Om, rv, Rg) for n, rv in (("CR", 0.0), ("OLR", 0.5))}
    return dict(VR=VR, VP=VP, r=r.reshape(VR.shape), Jr=act[:, 0].reshape(VR.shape), Jphi=-act[:, 2].reshape(VR.shape), Lres=Lres, Rg=Rg,
                tracks=tracks, Omega=Om, vc=float(np.sqrt(-pot.force([R0, 0, 0])[0] * R0)))


def load_sim(k, h):
    p = tp.OUT / f"{k}_{h}.npz"
    b = tp.OUT / f"{k}_{h}_backward_at_sun.npz"
    return (np.load(p) if p.exists() else None), (np.load(b) if b.exists() else None)


def frac_asym_profile(n_vR_vphi):
    """n has axes (v_R, v_phi) on a grid symmetric in v_R: (n(v_R > 0) - n(v_R < 0)) / total, per v_phi."""
    nv = n_vR_vphi.shape[0]
    pos = n_vR_vphi[nv // 2 + 1:].sum(0) if nv % 2 else n_vR_vphi[nv // 2:].sum(0)
    neg = n_vR_vphi[:nv // 2].sum(0)
    tot = pos + neg
    return np.where(tot > 0, (pos - neg) / np.where(tot > 0, tot, 1), np.nan)


def zero_crossings(x, y):
    s = np.flatnonzero(np.isfinite(y[:-1]) & np.isfinite(y[1:]) & (np.sign(y[:-1]) != np.sign(y[1:])))
    return [float(x[j] - y[j] * (x[j + 1] - x[j]) / (y[j + 1] - y[j])) for j in s]


def stream_peaks(R, vR, pid=None, nboot=100, seed=5):
    rng = np.random.default_rng(seed)
    res = dict(R=[], n=[], iphicles=[], iphicles_err=[], beret=[], beret_err=[])
    for lo, hi in zip(sp.R_EDGES[:-1], sp.R_EDGES[1:]):
        m = (R >= lo) & (R < hi)
        Rc = 0.5 * (lo + hi)
        bnd = [40 * (Rc - R0) - 50, 25 * (Rc - R0) - 240, 25 * (Rc - R0) - 330]
        v = vR[m].astype(float)
        if pid is not None:                                                  # bootstrap over PARTICLES (stacked snapshots are correlated)
            u, inv = np.unique(pid[m], return_inverse=True)
            order = np.argsort(inv)
            starts = np.searchsorted(inv[order], np.arange(len(u)))
            ends = np.append(starts[1:], len(order))
        est = {"iphicles": [], "beret": []}
        for it in range(nboot + 1):
            if it == 0:
                vv = v
            elif pid is None:
                vv = v[rng.integers(0, len(v), len(v))]
            else:
                pick = rng.integers(0, len(u), len(u))
                vv = v[np.concatenate([order[starts[j]:ends[j]] for j in pick])]
            aa = sp.kde_antisym(vv, sp.VG)
            est["iphicles"].append(sp.peak_in(sp.VG, aa, bnd[1], bnd[0]))
            est["beret"].append(sp.peak_in(sp.VG, aa, bnd[2], bnd[1]))
        res["R"].append(Rc)
        res["n"].append(int(m.sum()))
        for s in ("iphicles", "beret"):
            arr = np.array(est[s][1:])
            res[s].append(float(est[s][0]))
            res[f"{s}_err"].append(float(np.nanstd(arr)))
    return res


def available(k):
    return [h for h in ("constant", "slowing") if (tp.OUT / f"{k}_{h}.npz").exists() and (tp.OUT / f"{k}_{h}_backward_at_sun.npz").exists()]


VR_LAB, VP_LAB = r"$v_R$ [km s$^{-1}$]", r"$v_\phi$ [km s$^{-1}$]"
LZ_LAB, JR_LAB = r"$L_z$ [kpc km s$^{-1}$]", r"$J_R$ [kpc km s$^{-1}$]"
DPHI_LAB = r"$\phi - \phi_\odot$ [deg]"
MVR_LAB = r"$\langle v_R \rangle$ [km s$^{-1}$]"
LABEL = {"hunter24": "Hunter+24", "sormani22": "Sormani+22", "hunter24_vcfit": "adopted: Hunter+24, $v_c$ × 1.026"}
HLAB = {"constant": "constant bar", "slowing": r"slowing bar ($\eta$ = 0.003)"}


def tag(a, text):
    a.text(0.03, 0.97, text, transform=a.transAxes, ha="left", va="top", fontsize=12,
           bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=INK_2, lw=0.6, alpha=0.9))


def model_lzphi(sim, C, phi_max=15.0):
    rw = sim["rows"]
    m = (sim["pop"] == 0) & (np.abs(rw[:, 2]) < 0.5) & (rw[:, 0] > 4) & (rw[:, 0] < 13) & (np.abs(rw[:, 1]) < phi_max)
    Rm, pm, vRm, Lzm = rw[m, 0], rw[m, 1], rw[m, 3], rw[m, 0] * rw[m, 4]
    nmod = np.histogram2d(Rm, pm, bins=(RB, PB))[0]
    w_cell = np.where(nmod > 0, C["rphi_n"] / np.maximum(nmod, 1), 0.0)       # reweight to the DR4 (R, phi) distribution
    w = w_cell[np.clip(np.digitize(Rm, RB) - 1, 0, len(RB) - 2), np.clip(np.digitize(pm, PB) - 1, 0, len(PB) - 2)]
    return Lzm, pm, vRm, w, int(m.sum())


def omega_band(lo, hi, rv):
    """1 where the resonance r = rv lies for SOME Omega_b in the measured 16-84% interval (r is linear in Omega_b), else 0."""
    return ((np.fmin(lo, hi) <= rv) & (np.fmax(lo, hi) >= rv)).astype(float)


def plot():
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    set_style()
    C = np.load(CACHE)
    RL = {k: resonance_lines(k) for k in tp.FITS}
    OMS = {k: tp.omega_interval(k) for k in tp.FITS}                 # measured Omega_b 16 / 50 / 84 % (user, 2026-12-09: error bands)
    RLE = {k: (resonance_lines(k, OMS[k][0]), resonance_lines(k, OMS[k][2])) for k in tp.FITS}
    runs = {k: available(k) for k in tp.FITS}
    print("available runs:", runs, flush=True)
    summary = {}
    lzc = 0.5 * (LZB[1:] + LZB[:-1])
    vr_g, vp_g = np.arange(-150, 150.01, 3.0), np.arange(100, 350.01, 3.0)
    e_loc = (np.append(vr_g - 1.5, vr_g[-1] + 1.5), np.append(vp_g - 1.5, vp_g[-1] + 1.5))
    jb = (np.arange(800, 2900.1, 30.0), np.arange(0, 200.1, 5.0))

    # ---------------- (1) Chiba, Friske & Schoenrich (2021) Fig. 1 layout, one figure per model ----------------
    for k in tp.FITS:
        if not runs[k]:
            continue
        fit, L, Le = tp.fit(k), RL[k], RLE[k]
        rows = [None] + runs[k]
        fig, ax = plt.subplots(len(rows), 3, figsize=(15, 4.3 * len(rows) + 1.0), layout="constrained", squeeze=False)
        ims = [None, None, None]
        for i, h in enumerate(rows):
            if h is None:
                n = np.histogram2d(C["loc_vR"], C["loc_vphi"], bins=e_loc)[0]
                nJ = np.histogram2d(C[f"loc_Jphi_{k}"], C[f"loc_Jr_{k}"], bins=jb)[0]
                sm_n, sm_s = gaussian_filter(C["lzphi_n"], 1.0), gaussian_filter(C["lzphi_s"], 1.0)   # same 1-pixel smoothing as the model rows
                mv = np.where(sm_n >= 20, sm_s / np.maximum(sm_n, 1e-9), np.nan)
                name = "Gaia DR4"
            else:
                sim, bw = load_sim(k, h)
                n = bw["fine_f_cold"]
                nJ = gaussian_filter(np.histogram2d(bw["fine_Jphi_now"].ravel(), bw["fine_Jr_now"].ravel(), bins=jb,
                                                    weights=bw["fine_f_cold"].ravel())[0], 0.7)   # 3 km/s pixels alias on the action bins
                Lzm, pm, vRm, w, _ = model_lzphi(sim, C)
                nw = np.histogram2d(Lzm, pm, bins=(LZB, PHB))[0]
                sw = np.histogram2d(Lzm, pm, bins=(LZB, PHB), weights=w * vRm)[0]
                ww = np.histogram2d(Lzm, pm, bins=(LZB, PHB), weights=w)[0]
                nw, sw, ww = gaussian_filter(nw, 1.0), gaussian_filter(sw, 1.0), gaussian_filter(ww, 1.0)   # 1-pixel smoothing (sums, then divide)
                mv = np.where((nw >= 20) & (ww > 0), sw / np.where(ww > 0, ww, 1), np.nan)
                name = f"{LABEL[k]}, {HLAB[h]}"
            a = ax[i, 0]
            ims[0] = a.imshow(np.ma.masked_less_equal(n / np.nanmax(n), 0).T, origin="lower", aspect="auto", cmap="Greys",
                              extent=[e_loc[0][0], e_loc[0][-1], e_loc[1][0], e_loc[1][-1]], norm=LogNorm(3e-3, 1))
            for rv, col in ((0.0, ACCENT), (0.5, BLUE_RAMP[5])):          # measured Omega_b 16-84%
                a.contourf(L["VR"], L["VP"], omega_band(Le[0]["r"], Le[1]["r"], rv), levels=[0.5, 1.5], colors=[col], alpha=0.25)
            a.contour(L["VR"], L["VP"], L["r"], levels=[0.0], colors=[ACCENT], linewidths=1.8, linestyles="-")
            a.contour(L["VR"], L["VP"], L["r"], levels=[0.5], colors=[BLUE_RAMP[5]], linewidths=1.8, linestyles="--")
            a.set(xlim=(-150, 150), ylim=(100, 350), xlabel=VR_LAB, ylabel=VP_LAB)
            tag(a, name)
            a = ax[i, 1]
            ims[1] = a.imshow(np.ma.masked_less_equal(nJ / nJ.max(), 0).T, origin="lower", aspect="auto", cmap="Greys",
                              extent=[jb[0][0], jb[0][-1], jb[1][0], jb[1][-1]], norm=LogNorm(3e-3, 1))
            half = ((L["VR"] >= 0) & np.isfinite(L["Jphi"]) & np.isfinite(L["Jr"]) & np.isfinite(L["r"]) & (L["Jphi"] > 600)
                    & (L["Jphi"] < 3100) & (L["Jr"] < 400))
            for rv, col, ls in ((0.0, ACCENT, "-"), (0.5, BLUE_RAMP[5], "--")):
                a.tricontourf(L["Jphi"][half], L["Jr"][half], omega_band(Le[0]["r"], Le[1]["r"], rv)[half], levels=[0.5, 1.5], colors=[col],
                              alpha=0.25)
                a.tricontour(L["Jphi"][half], L["Jr"][half], L["r"][half], levels=[rv], colors=[col], linewidths=1.8, linestyles=ls)
            a.set(xlim=(800, 2900), ylim=(0, 200), xlabel=r"$J_\phi$ [kpc km s$^{-1}$]", ylabel=JR_LAB)
            tag(a, name)
            a = ax[i, 2]
            ims[2] = a.imshow(mv.T, origin="lower", aspect="auto", cmap="RdBu_r", vmin=-15, vmax=15, extent=[LZB[0], LZB[-1], PHB[0], PHB[-1]])
            for nm, col, ls in (("CR", ACCENT, "-"), ("OLR", BLUE_RAMP[5], "--")):
                a.axvline(L["Lres"][nm], color=col, ls=ls, lw=1.8)
                for e_ in (0, 1):                                         # Omega_b 16-84% edges: thin lines (a fill is invisible on this map)
                    a.axvline(Le[e_]["Lres"][nm], color=col, ls=ls, lw=0.9, alpha=0.9)
            a.set(xlim=(1000, 2900), ylim=(-15, 15), xlabel=LZ_LAB, ylabel=DPHI_LAB)
            tag(a, name)
        ax[0, 0].plot([], [], "-", color=ACCENT, lw=1.8, label="corotation")
        ax[0, 0].plot([], [], "--", color=BLUE_RAMP[5], lw=1.8, label="OLR")
        ax[0, 0].legend(loc="lower right", fontsize=11)
        for j, (lab, ttl) in enumerate(((r"$f(v_R, v_\phi)$ / max", "velocity plane, within 300 pc"),
                                        (r"$f(J_\phi, J_R)$ / max", "action plane, within 300 pc"),
                                        (MVR_LAB, r"mean $v_R$ against $L_z$ and azimuth (1-pixel smoothing); thin: $\Omega_b$ 16–84%"))):
            fig.colorbar(ims[j], ax=ax[:, j], location="bottom", shrink=0.85, aspect=35, pad=0.01, label=lab)
            ax[0, j].set_title(ttl, fontsize=13)
        fig.suptitle(f"{LABEL[k]} final fit ($\\Omega_b$ = {fit['Omega']:.1f} km s$^{{-1}}$ kpc$^{{-1}}$) vs Gaia DR4, as Chiba et al. (2021) Fig. 1; "
                     f"shaded: the resonances over the measured $\\Omega_b$ 16–84% ({OMS[k][0]:.1f}–{OMS[k][2]:.1f})", fontsize=14)
        savefig(fig, f"solar_neighbourhood_velocity_action_and_mean_vR_gaia_dr4_vs_{k}_final_fit_constant_and_slowing_bar")
        plt.close(fig)

    # ---------------- (2) Dillamore et al. (2025) Fig. 4 layout ----------------
    rows = [None] + [k for k in ("hunter24_vcfit", "hunter24", "sormani22") if k in tp.FITS and "slowing" in runs[k]]
    ext = [VB_D[0][0], VB_D[0][-1], VB_D[1][0], VB_D[1][-1]]
    if len(rows) > 1:
        fig, ax = plt.subplots(len(rows), 3, figsize=(15, 4.3 * len(rows) + 1.0), layout="constrained", squeeze=False)
        ims = [None, None, None]
        for i, k in enumerate(rows):
            if k is None:
                n, name = C["dill_n"], "Gaia DR4"
            else:
                sim, _ = load_sim(k, "slowing")
                rw = sim["rows"]
                m = (sim["pop"] >= 1) & (np.abs(rw[:, 0] - R0) < 1) & (np.abs(rw[:, 1]) < 15) & (np.abs(rw[:, 2]) < 2)
                n = np.histogram2d(rw[m, 3], rw[m, 0] * rw[m, 4] / R0, bins=VB_D)[0]
                name = f"{LABEL[k]}, slowing bar"
            ims[0] = ax[i, 0].imshow(np.ma.masked_equal(n / n.max(), 0).T, origin="lower", extent=ext, aspect="auto", cmap="Greys",
                                     norm=LogNorm(1e-4, 1))
            A = np.clip(n - n[::-1, :], 0, None)
            ims[1] = ax[i, 1].imshow(np.ma.masked_equal(A / max(A.max(), 1), 0).T, origin="lower", extent=ext, aspect="auto", cmap="Greys",
                                     norm=LogNorm(1e-3, 1))
            p = binom.sf(n - 1, n + n[::-1, :], 0.5)
            ims[2] = ax[i, 2].imshow(np.ma.masked_where(p >= 0.01, -np.log10(np.clip(p, 1e-30, 1))).T, origin="lower", extent=ext,
                                     aspect="auto", cmap="Greys", vmin=0, vmax=12)
            for a in ax[i]:
                if k is not None:
                    for (nm, rv), col in zip((("CR", 0.0), ("4:1 OLR", 0.25), ("OLR", 0.5), ("1:1", 1.0)),
                                             (ACCENT, BLUE_RAMP[3], BLUE_RAMP[5], "#2a9d5c")):
                        a.contourf(RL[k]["VR"], RL[k]["VP"], omega_band(RLE[k][0]["r"], RLE[k][1]["r"], rv), levels=[0.5, 1.5], colors=[col],
                                   alpha=0.18)
                        a.contour(RL[k]["VR"], RL[k]["VP"], RL[k]["r"], levels=[rv], colors=[col], linewidths=1.5, linestyles="--")
                a.set(xlabel=VR_LAB, ylabel=r"$L_z / R_0$ [km s$^{-1}$]", xlim=(-420, 420), ylim=(-150, 400))
                tag(a, name)
        for (nm, col) in (("CR", ACCENT), ("4:1 OLR", BLUE_RAMP[3]), ("OLR", BLUE_RAMP[5]), ("1:1", "#2a9d5c")):
            ax[1, 0].plot([], [], "--", color=col, lw=1.5, label=nm)
        ax[1, 0].legend(loc="lower right", fontsize=11)
        for j, (lab, ttl) in enumerate(((r"$n(v_R, L_z/R_0)$ / max", "density"),
                                        (r"$n(v_R) - n(-v_R)$ / max, positive part", "antisymmetric part"),
                                        (r"$-\log_{10} p$ where $p$ < 0.01", "significance of the excess"))):
            fig.colorbar(ims[j], ax=ax[:, j], location="bottom", shrink=0.85, aspect=35, pad=0.01, label=lab)
            ax[0, j].set_title(ttl, fontsize=13)
        fig.suptitle(r"Local velocity space ($|R - R_0|$ < 1 kpc, $|\phi - \phi_\odot|$ < 15°, $|z|$ < 2 kpc), as Dillamore et al. (2025) Fig. 4; "
                     r"shaded: each fit's resonances over its measured $\Omega_b$ 16–84%", fontsize=14)
        savefig(fig, "solar_neighbourhood_local_velocity_antisymmetry_gaia_dr4_vs_slowing_bar_test_particles_final_fits")
        plt.close(fig)

    # ---------------- (3) Dillamore et al. (2025) Fig. 6 layout + stream peaks ----------------
    peaks = {"data": stream_peaks(C["f6_R"], C["f6_vR"])}
    if len(rows) > 1:
        fig, ax = plt.subplots(len(rows), 2, figsize=(11.5, 4.3 * len(rows) + 1.0), layout="constrained", squeeze=False)
        ims = [None, None]
        for i, k in enumerate(rows):
            if k is None:
                R6, v6, name = C["f6_R"], C["f6_vR"], "Gaia DR4"
            else:
                sim, _ = load_sim(k, "slowing")
                rw = sim["rows"]
                Lz = rw[:, 0] * rw[:, 4]
                m = (sim["pop"] >= 1) & (Lz > 0) & (Lz < 500) & (np.abs(rw[:, 1]) < 15) & (np.abs(rw[:, 2]) < 2)
                R6, v6, name = rw[m, 0], rw[m, 3], f"{LABEL[k]}, slowing bar"
                peaks[f"{k}_slowing"] = stream_peaks(R6, v6, pid=sim["pid"][m])
            h6 = np.histogram2d(R6, v6, bins=(RB6, VB6))[0]
            hn = h6 / np.maximum(h6.sum(1, keepdims=True), 1)
            ims[0] = ax[i, 0].imshow(hn.T / np.percentile(hn[hn > 0], 99), origin="lower", extent=[RB6[0], RB6[-1], VB6[0], VB6[-1]],
                                     aspect="auto", cmap="Greys", vmin=0, vmax=1)
            A6 = (h6 - h6[:, ::-1]) / np.maximum(h6.sum(1, keepdims=True), 1)
            ims[1] = ax[i, 1].imshow(A6.T, origin="lower", extent=[RB6[0], RB6[-1], VB6[0], VB6[-1]], aspect="auto", cmap="RdBu_r",
                                     vmin=-0.02, vmax=0.02)
            kk = k or "hunter24"
            for a in ax[i]:
                if k is not None:
                    for nm, col in (("CR", ACCENT), ("OLR", BLUE_RAMP[5])):
                        a.fill_between(RL[k]["Rg"], RLE[k][0]["tracks"][nm], RLE[k][1]["tracks"][nm], color=col, alpha=0.22, lw=0)
                        a.plot(RL[k]["Rg"], RL[k]["tracks"][nm], "--", color=col, lw=1.6)
                a.set(xlabel="R [kpc]", ylabel=VR_LAB, xlim=(RB6[0], RB6[-1]), ylim=(-420, 420))
                tag(a, name)
        ax[1, 1].plot([], [], "--", color=ACCENT, lw=1.6, label=r"CR at $L_z$ = 250")
        ax[1, 1].plot([], [], "--", color=BLUE_RAMP[5], lw=1.6, label=r"OLR at $L_z$ = 250")
        ax[1, 1].legend(loc="lower right", fontsize=11)
        for j, (lab, ttl) in enumerate((("column-normalised density", r"$n(R, v_R)$"), (r"$[n(v_R) - n(-v_R)]$ / column total", "antisymmetric part"))):
            fig.colorbar(ims[j], ax=ax[:, j], location="bottom", shrink=0.85, aspect=30, pad=0.01, label=lab)
            ax[0, j].set_title(ttl, fontsize=13)
        fig.suptitle(r"$0 < L_z < 500$ kpc km s$^{-1}$, as Dillamore et al. (2025) Fig. 6; shaded: each fit's tracks over its measured $\Omega_b$ 16–84%",
                     fontsize=14)
        savefig(fig, "low_angular_momentum_radial_phase_space_gaia_dr4_vs_slowing_bar_test_particles_final_fits")
        plt.close(fig)

    # ---------------- (4) profiles with numbers ----------------
    fig, ax = plt.subplots(1, 3, figsize=(18, 5.6), layout="constrained")
    nd = np.histogram2d(C["loc_vR"], C["loc_vphi"], bins=e_loc)[0]
    pd_ = gaussian_filter(np.nan_to_num(frac_asym_profile(nd)), 1)
    ax[0].plot(vp_g, pd_, color=INK, lw=2.4, label="Gaia DR4")
    mvd = np.where(C["lz_prof_n"] >= 50, C["lz_prof_s"] / np.maximum(C["lz_prof_n"], 1), np.nan)
    ax[1].plot(lzc, mvd, color=INK, lw=2.4, label="Gaia DR4")
    summary["data"] = dict(asym_vphi_zero_crossings=zero_crossings(vp_g, pd_), asym_vphi_max=float(vp_g[np.argmax(pd_ * (vp_g < 230))]),
                           vR_Lz_zero_crossings=zero_crossings(lzc, mvd), stream_peaks=peaks["data"])
    for k in tp.FITS:
        for h in runs[k]:
            sim, bw = load_sim(k, h)
            col, ls = COL_MODEL[(k, h)], ("-" if h == "slowing" else ":")
            lab = f"{LABEL[k]}, {HLAB[h]}"
            tot = bw["fine_f_cold"].sum(0)                              # mask v_phi where the model has < 2% of its peak density
            pr = np.where(tot > 0.02 * tot.max(), gaussian_filter(np.nan_to_num(frac_asym_profile(bw["fine_f_cold"])), 1), np.nan)
            ax[0].plot(bw["fine_vphi"], pr, ls, color=col, lw=2.0, label=lab)
            Lzm, pm, vRm, w, _ = model_lzphi(sim, C, phi_max=5.0)
            nn = np.histogram(Lzm, bins=LZB)[0]
            sw = np.histogram(Lzm, bins=LZB, weights=w * vRm)[0]
            ww = np.histogram(Lzm, bins=LZB, weights=w)[0]
            mvm = np.where((nn >= 50) & (ww > 0), sw / np.where(ww > 0, ww, 1), np.nan)
            ax[1].plot(lzc, mvm, ls, color=col, lw=2.0, label=lab)
            summary[f"{k}_{h}"] = dict(asym_vphi_zero_crossings=zero_crossings(bw["fine_vphi"], pr),
                                       asym_vphi_max=float(bw["fine_vphi"][np.nanargmax(np.nan_to_num(pr) * (bw["fine_vphi"] < 230))]),
                                       vR_Lz_zero_crossings=zero_crossings(lzc, mvm))
            if f"{k}_{h}" in peaks:
                summary[f"{k}_{h}"]["stream_peaks"] = peaks[f"{k}_{h}"]
    q = peaks["data"]
    ax[2].errorbar(q["R"], q["iphicles"], yerr=q["iphicles_err"], fmt="o", color=INK, ms=7, capsize=2, label="Gaia DR4, CR stream (Iphicles)")
    ax[2].errorbar(q["R"], q["beret"], yerr=q["beret_err"], fmt="s", color=INK, ms=7, capsize=2, mfc="none", label="Gaia DR4, OLR stream (Beret)")
    for k in tp.FITS:
        if f"{k}_slowing" in peaks:
            q = peaks[f"{k}_slowing"]
            x = np.array(q["R"]) + (0.06 if k == "sormani22" else -0.06)
            ax[2].errorbar(x, q["iphicles"], yerr=q["iphicles_err"], fmt="o", color=COL_MODEL[(k, "slowing")], ms=6, capsize=2,
                           label=f"{LABEL[k]}, slowing bar")
            ax[2].errorbar(x, q["beret"], yerr=q["beret_err"], fmt="s", color=COL_MODEL[(k, "slowing")], ms=6, capsize=2, mfc="none")
    for a in ax[:2]:
        a.axhline(0, color=INK_2, lw=0.8)
    ax[0].set(xlabel=VP_LAB, ylabel=r"$[n(v_R>0) - n(v_R<0)] / n$", xlim=(100, 350), title=r"(a) $v_R$ asymmetry within 300 pc")
    ax[1].set(xlabel=LZ_LAB, ylabel=MVR_LAB, xlim=(1000, 2900), title=r"(b) $\langle v_R \rangle$ at $|\phi - \phi_\odot|$ < 5°, $|z|$ < 0.5 kpc")
    ax[2].set(xlabel="R [kpc]", ylabel=r"$v_R$ of the antisymmetric peak [km s$^{-1}$]", xlim=(5.8, 10.2), title=r"(c) low-$L_z$ inward streams")
    ax[0].legend(fontsize=10, loc="lower left")
    ax[2].legend(fontsize=10, loc="lower right")
    savefig(fig, "solar_neighbourhood_resonance_feature_profiles_gaia_dr4_vs_final_bar_fits")
    plt.close(fig)
    json.dump(summary, open(RESULTS_DIR / "solar_neighbourhood_resonance_feature_profiles.json", "w"), indent=1, default=float)
    with open(RESULTS_DIR / "solar_neighbourhood_resonance_feature_profiles.txt", "w") as fo:
        for key, row in summary.items():
            line = (f"{key}: v_R asymmetry max (v_phi < 230) at {row['asym_vphi_max']:.0f}; asymmetry zero crossings "
                    f"{np.round(row['asym_vphi_zero_crossings'], 0).tolist()}; <v_R>(L_z) zero crossings {np.round(row['vR_Lz_zero_crossings'], 0).tolist()}")
            if "stream_peaks" in row:
                q = row["stream_peaks"]
                line += f"; R {q['R']}: Iphicles {np.round(q['iphicles'], 0).tolist()}, Beret {np.round(q['beret'], 0).tolist()}"
            print(line)
            fo.write(line + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--prep", action="store_true")
    ap.add_argument("--plot", action="store_true")
    a = ap.parse_args()
    if a.prep:
        prep()
    if a.plot:
        plot()


if __name__ == "__main__":
    main()
