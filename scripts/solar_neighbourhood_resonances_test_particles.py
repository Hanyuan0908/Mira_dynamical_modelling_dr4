"""Do our FINAL bar fits explain the bar-resonance structure of the solar neighbourhood? Forward test-particle simulations of our two
fitted Milky Way bars, made and observed as in Chiba, Friske & Schoenrich (2021, MNRAS 500, 4710; their Fig. 1) and Dillamore et al.
(2025, arXiv:2503.02926; their Figs. 4 and 6), against Gaia DR4 (user, 2026-12-09: "If we fit the pattern speed correctly at the inner
disk, it should be capable to explain the resonance structure in the solar neighbourhood ... remake the figure in their paper to verify
our pattern speed"; "in Hunter+24 and Sormani+22 potential (both with bar strength prior) ... following Dillamore+25 and Chiba &
Schoenrich et al. 2021").

Bars = the final posteriors (DR4 Miras, frame fixed, regular grid, symmetrised chi2, +-30% potential-bar prior; chain medians of
results/potential_bar_prior_chain_dr4_<h24|s22>_potbar_prior_0p7_to_1p3.npy):
  Hunter+24   Omega_b 32.94, phi_b 23.56 deg, S 1.105, bar_frac 1.100
  Sormani+22  Omega_b 35.04, phi_b 22.75 deg, S 1.355, bar_frac 0.986
Potential (as Dillamore et al. 2025, Sect. 3): Phi = Phi_axi + beta(t) Phi_bar(R(t) x / L(t)), with Phi_axi = the family's azimuthally
averaged member (fixed + axisymmetrised baryons) and Phi_bar = bar_frac [Phi_bary_full(x/S) - Phi_bary_axi(x/S)] (exactly the fitted
trial potential's non-axisymmetric part, re-expanded as an mmax-8 CylSpline), rotated by the bar angle alpha(t) = int Omega_b dt.
  beta(t): Dehnen (2000) polynomial growth from 0 to 1 over 0 < t < T1 = 2 kpc/(km/s) (~2 Gyr) (both papers).
  constant bar:   Omega_b = Omega_0 throughout; snapshot window centred on t = T1 + 4 (~5.9 Gyr).
  slowing bar:    Dillamore et al. (2024) eq. C3 (used by Dillamore et al. 2025): Omega_b = 60 until T1, smooth onset until T2 = T1 + 1,
                  then eta = -dOmega/dt / Omega^2 = 0.003 constant; the bar length scales as L(t) = Omega_0 / Omega_b(t) (Dillamore 2025:
                  S_bar = Omega_0 / Omega_b; Chiba et al. 2021 keep R_b / R_CR constant); the fiducial snapshot is where Omega_b = Omega_0
                  (Hunter+24 t = 7.06, Sormani+22 t = 6.46 kpc/(km/s)). Chiba et al. (2021) Fig. 1 uses eta = 0.004 (80 -> 35); their
                  Hercules-asymmetry posterior is eta = 0.0036 +- 0.0011 (their Sect. 6), so 0.003 is within it.
Tracers (in equilibrium in Phi_axi; L_z > 0 prograde, rotation counter-clockwise):
  "cold"  Chiba et al. (2021) disc: QuasiIsothermal, R_disk 2.5 kpc, sigma_R = 40 km/s at R0 with R_sigma = R0, H 0.3 kpc (their DF is the
          2D Dehnen 1999 DF with the same Sigma and sigma_R profiles).
  "hot"   Dillamore et al. (2025) disc: Exponential DF, J_phi0 500, J_r0 800, J_z0 200 kpc km/s (sigma_R ~ 100 km/s locally).
  "halo"  Dillamore et al. (2025) halo: DoublePowerLaw, J0 500, slopes 1 / 4, h_r 0.2, h_z 2.5, the same mass as "hot".
Observation: the Sun at R0 = 8.178 kpc, phi_b behind the bar's major axis (near end at l > 0), z = 0. The m = 2-symmetric bar makes the
point opposite the Sun equivalent, so both are used. Snapshots in a short window around the fiducial time are rotated into the bar frame
and stacked (slowing bar: +-0.15 kpc/(km/s), Omega_b changes by <= +-0.5 km/s/kpc; constant bar: the last 0.6). Data: Gaia DR4 in the
standard solar frame (resonance_check_gaia_dr4.py extract), the same cuts as the papers.
Costs (H24, 6.9 Gyr, 15 threads, accuracy 1e-6): cold 2.5 (L_z > 600), hot 3.0, halo 1.9 ms per orbit -> ~50 min per run with
400k cold (L_z > 600 kpc km/s kept) + 400k hot + 400k halo. The 300 pc panels of Chiba et al. come from backward integration (below):
forward, only 15 of 3000 cold orbits fall within 300 pc of the Sun over 31 stacked snapshots.
Usage: python solar_neighbourhood_resonances_test_particles.py --test                  (checks + timing)
       python solar_neighbourhood_resonances_test_particles.py --run --backward --model hunter24 --history slowing [--n-cold N --n-hot N]
       python solar_neighbourhood_resonances_test_particles.py --plot
Output: $MIRA_DR4_RUNS/solar_neighbourhood_resonance_test_particles/<model>_<history>.npz (stacked samples near the Sun);
        figures listed in plot().
"""
import argparse
import os
import time
from pathlib import Path

import numpy as np
import agama

import steady_state_likelihood as ssl
import resonance_check_gaia_dr4 as rc
from common import RESULTS_DIR

agama.setUnits(mass=1, length=1, velocity=1)
OUT = Path(os.environ.get("MIRA_DR4_RUNS", Path.home() / "mira_dr4_runs")) / "solar_neighbourhood_resonance_test_particles"
R0 = rc.STANDARD_FRAME["R0"]
FITS = {"hunter24": dict(galaxy="mw", label="Hunter+24", chain="h24"), "sormani22": dict(galaxy="sormani22", label="Sormani+22", chain="s22"),
        # ADOPTED model (Decision (user) 2026-12-09): Hunter+24 bar4 + v_c library, v_c free + potential-bar prior, symmetrised; the whole
        # potential is scaled by vc^2 as in the Mira fit (dr4_h24_bar4_vc_search.py)
        "hunter24_vcfit": dict(galaxy="mw", label="Hunter+24, v_c × 1.026 (adopted)",
                               chain_file="gaia_dr4_mira_lmcw0686_hunter24_bar4_vc_phib15to30/chain_sym_r0.3_z2_dz2_B_vc_scale_free_with_potential_bar_prior.npy"),
        # Dillamore et al. (2025) configuration, for an exact reproduction of their Fig. 4 (user, 2026-12-13: "try to reproduce their result
        # exactly"): the PUBLISHED Hunter+24 bar (S = bar_frac = v_c scale = 1), Omega_b 32.5 at the fiducial time, Sun 30 deg from the bar
        # the adopted bar with the ORIGINAL Hunter+24 rotation curve (v_c scale fixed at 1; user, 2026-12-13: "make a resonance plot with the
        # original Hunter+24 rotation curve and we see")
        "hunter24_vcfit_vc1": dict(galaxy="mw", label="adopted bar, original Hunter+24 rotation curve", vc_fixed=1.0,
                                   chain_file="gaia_dr4_mira_lmcw0686_hunter24_bar4_vc_phib15to30/chain_sym_r0.3_z2_dz2_B_vc_scale_free_with_potential_bar_prior.npy"),
        "dillamore2025": dict(galaxy="mw", label="Dillamore et al. 2025 (published Hunter+24)",
                              fixed=dict(Omega=32.5, phi_b=30.0, S=1.0, f=1.0, vc=1.0))}
T1, T2, T_STEADY = 2.0, 3.0, 4.0                     # kpc/(km/s) (= 0.978 Gyr)
OMEGA_I, ETA = 60.0, 0.003
WINDOW = {"slowing": (0.15, 31), "constant": (0.30, 31)}     # half-width [kpc/(km/s)], number of snapshots
KEEP = dict(dphi_deg=25.0, R=(3.0, 14.0), z=2.5)
ACC = 1e-6                       # orbit accuracy (as the separatrix / backward runs); halves the cost against AGAMA's 1e-8
LZ_MIN_COLD = 600.0              # cold-disc stars with L_z < 600 kpc km/s are dropped (36% of the disc, the costliest orbits): they start
                                 # inside the ILR region; corotation sat at L_z ~ 870 when the bar was at 60 km/s/kpc and only moves out


OMEGA_OVERRIDE = None    # --omega: today's pattern speed for the (Omega_b, eta) grid (user, 2026-12-11); bar shape and v_c stay at the fit


def fit(k):
    if "fixed" in FITS[k]:
        b = dict(FITS[k]["fixed"])
        if OMEGA_OVERRIDE is not None:
            b["Omega"] = float(OMEGA_OVERRIDE)
        return b
    if "chain_file" in FITS[k]:
        m = np.median(np.load(RESULTS_DIR / FITS[k]["chain_file"]), 0)       # columns Omega, phi_b, S, bar_frac, vc_scale
        return dict(Omega=float(m[0]) if OMEGA_OVERRIDE is None else float(OMEGA_OVERRIDE), phi_b=float(m[1]), S=float(m[2]), f=float(m[3]),
                    vc=float(FITS[k].get("vc_fixed", m[4])))
    c = np.load(RESULTS_DIR / f"potential_bar_prior_chain_dr4_{FITS[k]['chain']}_potbar_prior_0p7_to_1p3.npy")
    m = np.median(c, 0)
    return dict(Omega=float(m[0]), phi_b=float(m[1]), S=float(m[2]), f=float(m[3]), vc=1.0)


def omega_interval(k, q=(16.0, 50.0, 84.0)):
    """Percentiles of Omega_b in model k's own posterior chain: the measurement error drawn as a band on every resonance plot
    (user, 2026-12-09). For the adopted model Omega_b and v_c are uncorrelated (r = 0.006) and Omega_b / v_c spans the same interval
    (31.67-34.08 vs 31.71-34.04), so the band is drawn by varying Omega_b at the fitted v_c."""
    c = np.load(RESULTS_DIR / FITS[k]["chain_file"]) if "chain_file" in FITS[k] else \
        np.load(RESULTS_DIR / f"potential_bar_prior_chain_dr4_{FITS[k]['chain']}_potbar_prior_0p7_to_1p3.npy")
    return tuple(float(v) for v in np.percentile(c[:, 0], q))


OUTER_CORRECTION = None   # optional spherical potential added to the axisymmetric part (rotation-curve tests,
                          # rotation_curve_outer_correction.py); None = the fitted model unchanged


def axi_potential(k):
    """The family's azimuthally averaged member (fixed + axisymmetrised baryons), times vc^2 for the v_c-scaled model
    (+ OUTER_CORRECTION if set)."""
    mo, b = FITS[k], fit(k)
    F = ssl.family_files(mo["galaxy"])
    fixed = agama.Potential(str(ssl.galaxy_info(mo["galaxy"])["pot_dir"] / "fixed.ini"))
    axi = agama.Potential(fixed, agama.Potential(file=str(F["baryon_axi"])))
    out = axi if b["vc"] == 1.0 else agama.Potential(potential=axi, scale=[b["vc"] ** 2, 1.0])
    return out if OUTER_CORRECTION is None else agama.Potential(out, OUTER_CORRECTION)


def omega_t(t, Om0, history):
    t = np.asarray(t, float)
    if history == "constant":
        return np.full_like(t, Om0)
    O2 = OMEGA_I / (1 + 0.5 * ETA * OMEGA_I * (T2 - T1))
    return np.where(t < T1, OMEGA_I, np.where(t < T2, OMEGA_I / (1 + 0.5 * ETA * OMEGA_I * (t - T1) ** 2 / (T2 - T1)),
                                             O2 / (1 + ETA * O2 * (t - T2))))


def t_fiducial(Om0, history):
    if history == "constant":
        return T1 + T_STEADY
    O2 = OMEGA_I / (1 + 0.5 * ETA * OMEGA_I * (T2 - T1))
    return T2 + (O2 / Om0 - 1) / (ETA * O2)


def history_tables(Om0, history):
    tf = t_fiducial(Om0, history)
    t_end = tf + WINDOW[history][0] + 0.05
    tt = np.linspace(0, t_end, 200001)
    Om = omega_t(tt, Om0, history)
    alpha = np.concatenate([[0], np.cumsum(0.5 * (Om[1:] + Om[:-1]) * np.diff(tt))])
    alpha -= np.interp(tf, tt, alpha)                                    # bar along +x at the fiducial time
    ts = np.linspace(0, t_end, 6001)
    xi = np.clip(2 * ts / T1 - 1, -1, 1)
    beta = 3 / 16 * xi ** 5 - 5 / 8 * xi ** 3 + 15 / 16 * xi + 0.5
    L = Om0 / omega_t(ts, Om0, history) if history == "slowing" else np.ones_like(ts)
    return dict(tf=tf, ts=ts, alpha=np.interp(ts, tt, alpha), beta=beta, L=L, alpha_fn=lambda t: np.interp(t, tt, alpha))


def potentials(k, history):
    mo, b = FITS[k], fit(k)
    F = ssl.family_files(mo["galaxy"])
    axi = axi_potential(k)
    q = b["vc"] ** 2                                                     # v_c scaling of the bar term too (whole potential x vc^2)
    diff = agama.Potential(agama.Potential(file=str(F["baryon_full"]), scale=[q * b["f"] * b["S"], b["S"]]),
                           agama.Potential(file=str(F["baryon_axi"]), scale=[-q * b["f"] * b["S"], b["S"]]))
    bar = agama.Potential(type="CylSpline", potential=diff, mmax=8, symmetry="triaxial", **ssl.NBODY_GRID)
    H = history_tables(b["Omega"], history)
    # AGAMA scale=[M, L] gives (M / L) Phi(x / L), so M = beta L keeps the amplitude: beta Phi_bar(x / L) (checked in --test)
    bar_t = agama.Potential(potential=bar, rotation=np.column_stack([H["ts"], H["alpha"]]),
                            scale=np.column_stack([H["ts"], H["beta"] * H["L"], H["L"]]))
    return axi, bar, agama.Potential(axi, bar_t), H, b


def dfs(axi):
    cold = agama.DistributionFunction(type="QuasiIsothermal", potential=axi, Sigma0=1.0, Rdisk=2.5, Hdisk=0.3, sigmar0=40.0 * np.e,
                                      Rsigmar=R0)
    hot = agama.DistributionFunction(type="Exponential", norm=1.0, Jphi0=500.0, Jr0=800.0, Jz0=200.0)
    halo = agama.DistributionFunction(type="DoublePowerLaw", norm=1.0, J0=500.0, slopeIn=1.0, slopeOut=4.0, coefJrIn=0.2, coefJzIn=2.5,
                                      coefJrOut=0.2, coefJzOut=2.5)
    return dict(cold=cold, hot=hot, halo=halo)


def dillamore_hot_disc(J):
    """Dillamore et al. (2025) eq. for f_disc (unnormalised); J columns (J_r, J_z, J_phi)."""
    Jr, Jz, Jp = J[:, 0], J[:, 1], J[:, 2]
    Jt = np.abs(Jp) + Jr + 0.25 * Jz
    K = np.where(Jp >= 0, Jr, Jr - Jp)
    return Jt ** 3 * np.exp(-Jt / 500.0) * np.exp(-Jt * K / 800.0 ** 2) * np.exp(-Jt * Jz / 200.0 ** 2)


def observe(xv, alpha, phi_b):
    """Snapshot (inertial, counter-clockwise) -> Sun-relative cylindrical quantities, using the Sun and its bar-symmetric point.
    Returns rows [R, dphi_deg (positive in the direction of rotation), z, v_R, v_phi (prograde > 0), v_z] and the kept mask."""
    c, s = np.cos(-alpha), np.sin(-alpha)
    x = c * xv[:, 0] - s * xv[:, 1]
    y = s * xv[:, 0] + c * xv[:, 1]
    vx = c * xv[:, 3] - s * xv[:, 4]
    vy = s * xv[:, 3] + c * xv[:, 4]
    R = np.hypot(x, y)
    psi_sun = -np.radians(phi_b)                       # the Sun trails the bar's major axis by phi_b
    d1 = np.angle(np.exp(1j * (np.arctan2(y, x) - psi_sun)))
    d2 = np.angle(np.exp(1j * (np.arctan2(y, x) - psi_sun - np.pi)))
    dphi = np.where(np.abs(d1) < np.abs(d2), d1, d2)
    vR = (x * vx + y * vy) / R
    vphi = (x * vy - y * vx) / R
    keep = (np.abs(np.degrees(dphi)) < KEEP["dphi_deg"]) & (R > KEEP["R"][0]) & (R < KEEP["R"][1]) & (np.abs(xv[:, 2]) < KEEP["z"])
    rows = np.column_stack([R, np.degrees(dphi), xv[:, 2], vR, vphi, xv[:, 5]])
    return rows[keep].astype(np.float32), keep


def integrate(pot, H, b, ic, history, chunk=40000, log=None):
    half, ns = WINDOW[history]
    ts0 = H["tf"] - half
    t_snap = ts0 + np.linspace(0, 2 * half, ns)
    rows, pid, snap = [], [], []
    t0 = time.time()
    for a in range(0, len(ic), chunk):
        o = agama.orbit(potential=pot, ic=ic[a:a + chunk], timestart=0.0, time=ts0, trajsize=2, accuracy=ACC, **ssl.ORBIT_KW)
        mid = np.stack([x[-1] for x in o[:, 1]])
        o = agama.orbit(potential=pot, ic=mid, timestart=ts0, time=2 * half, trajsize=ns, accuracy=ACC, **ssl.ORBIT_KW)
        tr = np.stack(o[:, 1])                                           # (n, ns, 6)
        for j in range(ns):
            r, kp = observe(tr[:, j], H["alpha_fn"](t_snap[j]), b["phi_b"])
            rows.append(r)
            pid.append((a + np.flatnonzero(kp)).astype(np.int32))
            snap.append(np.full(len(r), j, np.int16))
        if log:
            log(f"  {min(a + chunk, len(ic)):,} / {len(ic):,} orbits ({(time.time() - t0) / 60:.1f} min)")
    return np.vstack(rows), np.concatenate(pid), np.concatenate(snap), t_snap


SPIRALS = []          # optional rigid m = 2 spiral modes (dicts m, Om, contrast, phase, pitch; spiral_arms_with_final_bar_local_and_disc_vR)
SPIRAL_WINDOW_DEG, SPIRAL_NSNAP, SPIRAL_KS = 10.0, 11, (-1, 0, 1)


def spiral_windows(H, b, modes):
    """Snapshot windows for a bar + m = 2 spiral run. Stacking snapshots is valid only while the bar-spiral relative orientation (and hence
    the pattern seen from the Sun, defined relative to the bar) is unchanged; for an m = 2 spiral it repeats whenever the relative angle
    alpha_bar(t) - Omega_s (t - t_f) has advanced by k pi. Windows of +-SPIRAL_WINDOW_DEG of relative phase around t_k, k in SPIRAL_KS."""
    oms = {md["Om"] for md in modes}
    assert all(md["m"] == 2 for md in modes) and len(oms) == 1, "windows defined for one m = 2 pattern speed"
    Om_s = oms.pop()
    tt = np.linspace(H["tf"] - 0.4, H["ts"][-1], 40001)
    rel = H["alpha_fn"](tt) - Om_s * (tt - H["tf"])                      # 0 at t_f (bar along +x, spiral phase as specified)
    wins = []
    for k in SPIRAL_KS:
        tk = float(np.interp(k * np.pi, rel, tt))
        rate = float(omega_t(tk, fit_cache["Omega"], fit_cache["history"])) - Om_s
        w = np.radians(SPIRAL_WINDOW_DEG) / rate
        wins.append((tk - w, tk + w))
    return wins


fit_cache = {}


def integrate_windows(pot, H, b, ic, wins, ns, chunk=40000, log=None):
    """As integrate(), but snapshots in several short windows [(t0, t1), ...] (ns each), integrating the gaps in between."""
    t_snap = np.concatenate([np.linspace(t0, t1, ns) for t0, t1 in wins])
    rows, pid, snap = [], [], []
    t_start = time.time()
    for a in range(0, len(ic), chunk):
        cur, tcur = ic[a:a + chunk], 0.0
        j0 = 0
        for (t0, t1) in wins:
            o = agama.orbit(potential=pot, ic=cur, timestart=tcur, time=t0 - tcur, trajsize=2, accuracy=ACC, **ssl.ORBIT_KW)
            cur = np.stack([x[-1] for x in o[:, 1]])
            o = agama.orbit(potential=pot, ic=cur, timestart=t0, time=t1 - t0, trajsize=ns, accuracy=ACC, **ssl.ORBIT_KW)
            tr = np.stack(o[:, 1])
            for j in range(ns):
                r, kp = observe(tr[:, j], H["alpha_fn"](t_snap[j0 + j]), b["phi_b"])
                rows.append(r)
                pid.append((a + np.flatnonzero(kp)).astype(np.int32))
                snap.append(np.full(len(r), j0 + j, np.int16))
            cur, tcur, j0 = tr[:, -1], t1, j0 + ns
        if log:
            log(f"  {min(a + chunk, len(ic)):,} / {len(ic):,} orbits ({(time.time() - t_start) / 60:.1f} min)")
    return np.vstack(rows), np.concatenate(pid), np.concatenate(snap), t_snap


def sample(k, n_cold, n_hot, seed=1):
    axi = potentials(k, "constant")[0]
    D = dfs(axi)
    out = {}
    for name, n in (("cold", n_cold), ("hot", n_hot), ("halo", n_hot)):
        if not n:
            continue
        if name == "cold":                                               # oversample, then drop L_z < LZ_MIN_COLD
            xv = agama.GalaxyModel(axi, D[name]).sample(int(n / 0.6) + 1000)[0]
            xv = xv[xv[:, 0] * xv[:, 4] - xv[:, 1] * xv[:, 3] >= LZ_MIN_COLD][:n]
            assert len(xv) == n
            out[name] = xv
        else:
            out[name] = agama.GalaxyModel(axi, D[name]).sample(n)[0]
    return out


def backward(k, history):
    """Exact model f at the Sun at the fiducial time (Dehnen 2000): a velocity grid integrated BACKWARD to t = 0 (bar absent) in the same
    time-dependent potential; f = DF(actions in Phi_axi) there (Liouville), averaged over 2 x 2 sub-pixel velocities (coarse-graining).
    Grids: 'fine' v_R -150..150, v_phi 100..350 at 3 km/s for the cold disc (Chiba et al. 300 pc panels); 'wide' v_R -400..400,
    v_phi -150..400 at 5 km/s for the hot disc + halo (Dillamore et al.). Also the actions at the Sun (for the J_phi - J_R panel)."""
    axi, bar, pot, H, b = potentials(k, history)
    D = dfs(axi)
    af = agama.ActionFinder(axi)
    psi = -np.radians(b["phi_b"])
    out = {}
    for grid, (vr_g, vp_g, dv) in {"fine": (np.arange(-150, 150.01, 3.0), np.arange(100, 350.01, 3.0), 3.0),
                                    "wide": (np.arange(-400, 400.01, 5.0), np.arange(-150, 400.01, 5.0), 5.0)}.items():
        VR, VP = np.meshgrid(vr_g, vp_g, indexing="ij")
        off = np.array([-0.25, 0.25]) * dv
        oR, oP = np.meshgrid(off, off, indexing="ij")
        vR = (VR.ravel()[:, None] + oR.ravel()[None, :]).ravel()
        vP = (VP.ravel()[:, None] + oP.ravel()[None, :]).ravel()
        n = len(vR)
        c, s = np.cos(psi), np.sin(psi)
        ic = np.column_stack([np.full(n, R0 * c), np.full(n, R0 * s), np.zeros(n), vR * c - vP * s, vR * s + vP * c, np.zeros(n)])
        t0 = time.time()
        o = agama.orbit(potential=pot, ic=ic, timestart=H["tf"], time=-H["tf"], trajsize=2, accuracy=ACC, **ssl.ORBIT_KW)
        end = np.stack([x[-1] for x in o[:, 1]])
        J0 = af(end, actions=True)
        Jnow = af(ic, actions=True)
        for name in ("cold", "hot", "halo"):
            out[f"{grid}_f_{name}"] = D[name](J0).reshape(-1, 4).mean(1).reshape(VR.shape)
        out[f"{grid}_Jr_now"] = Jnow[:, 0].reshape(-1, 4).mean(1).reshape(VR.shape)
        out[f"{grid}_Jphi_now"] = Jnow[:, 2].reshape(-1, 4).mean(1).reshape(VR.shape)
        out[f"{grid}_vR"], out[f"{grid}_vphi"] = vr_g, vp_g
        print(f"backward {k} {history} {grid}: {n:,} orbits in {(time.time() - t0) / 60:.1f} min", flush=True)
    np.savez(OUT / f"{k}_{history}_backward_at_sun.npz", **out, **{f"fit_{a}": v for a, v in b.items()}, R0=R0, history=history)


def test():
    import matplotlib
    k = "hunter24"
    for hist in ("slowing", "constant"):
        axi, bar, pot, H, b = potentials(k, hist)
        print(f"{k} {hist}: fit {b}; fiducial t {H['tf']:.3f} kpc/(km/s) = {H['tf'] * ssl.TIME_UNIT_GYR:.2f} Gyr; Omega_b there "
              f"{float(omega_t(H['tf'], b['Omega'], hist)):.3f}; at t = 0, T1, T2: {np.round(omega_t([0, T1, T2], b['Omega'], hist), 2)}; "
              f"L at t = 0 / tf: {H['L'][0]:.3f} / {np.interp(H['tf'], H['ts'], H['L']):.3f}")
    # (1) at the fiducial time the potential is the fitted trial potential with the bar along x
    trial = ssl.bar_aligned_potential(b["f"], b["S"], FITS[k]["galaxy"])
    rng = np.random.default_rng(0)
    p = np.column_stack([rng.uniform(-9, 9, 2000), rng.uniform(-9, 9, 2000), rng.uniform(-1, 1, 2000)])
    for hist in ("slowing", "constant"):
        axi, bar, pot, H, b = potentials(k, hist)
        F1, F2 = pot.force(p, t=H["tf"]), trial.force(p)
        print(f"check 1 ({hist}): max |dF| / |F| between the time-dependent potential at t_f and the trial potential: "
              f"{np.max(np.linalg.norm(F1 - F2, axis=1) / np.linalg.norm(F2, axis=1)):.2e}")
    # (2) the scale modifier: bar term at an earlier time = beta * bar(x / L), rotated by alpha
    axi, bar, pot, H, b = potentials(k, "slowing")
    for t in (1.0, 2.5, 5.0):
        beta = np.interp(t, H["ts"], H["beta"])
        L = np.interp(t, H["ts"], H["L"])
        a = H["alpha_fn"](t)
        c, s = np.cos(-a), np.sin(-a)
        q = np.column_stack([c * p[:, 0] - s * p[:, 1], s * p[:, 0] + c * p[:, 1], p[:, 2]])
        want = beta * bar.potential(q / L)
        got = pot.potential(p, t=t) - axi.potential(p)
        print(f"check 2 (t = {t}): beta {beta:.3f}, L {L:.3f}, alpha {np.degrees(a) % 360:.1f} deg: max |got - want| "
              f"{np.max(np.abs(got - want)):.3g} (km/s)^2 of max |bar| {np.max(np.abs(want)):.0f}")
    # (3) bar axis direction at t_f via the potential minimum on a ring at R = 3 kpc
    ang = np.linspace(-np.pi, np.pi, 721)
    ring = np.column_stack([3 * np.cos(ang), 3 * np.sin(ang), 0 * ang])
    print(f"check 3: potential minimum on R = 3 kpc at t_f: {np.degrees(ang[np.argmin(pot.potential(ring, t=H['tf']))]):.1f} deg "
          f"(bar along x expected: 0 or +-180)")
    # (4) DFs: AGAMA 'Exponential' against Dillamore's formula (ratio constant if identical up to normalisation)
    D = dfs(axi)
    J = np.column_stack([rng.uniform(0, 1500, 500), rng.uniform(0, 300, 500), rng.uniform(-1500, 3000, 500)])
    rat = D["hot"](J) / dillamore_hot_disc(J)
    ok = np.isfinite(rat) & (dillamore_hot_disc(J) > 1e-200)
    print(f"check 4: AGAMA Exponential / Dillamore formula over 500 random actions: min {rat[ok].min():.4g}, max {rat[ok].max():.4g} "
          f"(retrograde part: {np.ptp(rat[ok & (J[:, 2] < 0)]) / np.mean(rat[ok & (J[:, 2] < 0)]) if (ok & (J[:, 2] < 0)).any() else np.nan:.2g} relative spread)")
    # (5) sampling and local velocity dispersions
    t0 = time.time()
    S = sample(k, 20000, 10000)
    print(f"check 5: sampled 20k cold + 10k hot + 10k halo in {time.time() - t0:.0f} s")
    for name, xv in S.items():
        R = np.hypot(xv[:, 0], xv[:, 1])
        vR = (xv[:, 0] * xv[:, 3] + xv[:, 1] * xv[:, 4]) / R
        vp = (xv[:, 0] * xv[:, 4] - xv[:, 1] * xv[:, 3]) / R
        m = (np.abs(R - R0) < 1) & (np.abs(xv[:, 2]) < 1)
        print(f"   {name}: {m.sum()} within |R - R0| < 1, |z| < 1: sigma_R {np.std(vR[m]):.1f}, <v_phi> {np.mean(vp[m]):.1f} km/s; "
              f"fraction of all within 3 < R < 14: {np.mean((R > 3) & (R < 14)):.2f}")
    # (6) timing: 3000 cold + 1500 hot + 1500 halo over the whole slowing history
    for hist in ("slowing",):
        axi, bar, pot, H, b = potentials(k, hist)
        ic = np.vstack([S["cold"][:3000], S["hot"][:1500], S["halo"][:1500]])
        t0 = time.time()
        rows, pid, snap, t_snap = integrate(pot, H, b, ic, hist, chunk=6000)
        dt = time.time() - t0
        print(f"check 6 ({hist}): {len(ic)} orbits to t = {H['tf'] + WINDOW[hist][0]:.2f} in {dt:.1f} s ({dt / len(ic) * 1e3:.2f} ms per orbit); "
              f"{len(rows)} kept samples ({len(rows) / len(ic) / WINDOW[hist][1]:.3f} per orbit per snapshot)")
        d = np.sqrt(rows[:, 0] ** 2 + R0 ** 2 - 2 * rows[:, 0] * R0 * np.cos(np.radians(rows[:, 1])) + rows[:, 2] ** 2)
        print(f"   samples within 0.3 kpc of the Sun (cold only): {np.sum((d < 0.3) & (pid < 3000))}; in the Dillamore volume (hot + halo): "
              f"{np.sum((np.abs(rows[:, 0] - R0) < 1) & (np.abs(rows[:, 1]) < 15) & (np.abs(rows[:, 2]) < 2) & (pid >= 3000))}")


def omega_i_for_age(Om0, eta, t_target):
    """Initial pattern speed such that a bar decelerating at eta (Dillamore et al. 2024 eq. C3) reaches Om0 at t_target (fixed bar age)."""
    from scipy.optimize import brentq
    global ETA, OMEGA_I
    e0, o0 = ETA, OMEGA_I

    def f(oi):
        globals()["ETA"], globals()["OMEGA_I"] = eta, oi
        return t_fiducial(Om0, "slowing") - t_target
    oi = brentq(f, Om0 * 1.0001, 200.0)
    globals()["ETA"], globals()["OMEGA_I"] = e0, o0
    return oi


def run(k, history, n_cold, n_hot, tag=""):
    OUT.mkdir(parents=True, exist_ok=True)
    log_f = open(OUT / f"{k}_{history}{tag}.log", "a")

    def log(s):
        print(s, flush=True)
        log_f.write(s + "\n")
        log_f.flush()
    axi, bar, pot, H, b = potentials(k, history)
    wins = None
    if SPIRALS:
        import spiral_arms_with_final_bar_local_and_disc_vR as SPI                     # local import (that module imports this one)
        fit_cache.update(Omega=b["Omega"], history=history)
        sps = []
        for md in SPIRALS:
            sp_, _, info = SPI.spiral_potential(axi, H, b, md, b["Omega"], sig_scale=b["vc"] ** 2)
            sps.append(sp_)
            log(f"spiral {md}: cut-offs {info['Rmin']:.2f}-{info['Rmax']:.2f} kpc, amplitude {info['amp']:.1f} (km/s)^2, F_R ratio {info['vR_force_ratio']:.3f}")
        pot = agama.Potential(pot, *sps)
        wins = spiral_windows(H, b, SPIRALS)
        log(f"snapshot windows (relative bar-spiral phase k pi +- {SPIRAL_WINDOW_DEG} deg): " + ", ".join(f"{t0:.4f}-{t1:.4f}" for t0, t1 in wins))
    log(f"=== {k} {history} {time.strftime('%F %T')}: fit {b}; fiducial t {H['tf']:.3f}; n_cold {n_cold:,}, n_hot {n_hot:,} (+ halo {n_hot:,})")
    t0 = time.time()
    S = sample(k, n_cold, n_hot)
    log(f"sampled in {time.time() - t0:.0f} s")
    names = [n for n in ("cold", "hot", "halo") if n in S]                 # a population can be switched off (n = 0)
    ic = np.vstack([S[n] for n in names])
    pop = np.concatenate([np.full(len(S[n]), {"cold": 0, "hot": 1, "halo": 2}[n], np.int8) for n in names])   # labels fixed
    if wins is None:
        rows, pid, snap, t_snap = integrate(pot, H, b, ic, history, log=log)
    else:
        rows, pid, snap, t_snap = integrate_windows(pot, H, b, ic, wins, SPIRAL_NSNAP, log=log)
    np.savez(OUT / f"{k}_{history}{tag}.npz", spirals=np.array([str(SPIRALS)]), rows=rows, pid=pid, snap=snap, pop=pop[pid], t_snap=t_snap, cols=np.array(["R", "dphi_deg", "z", "vR", "vphi", "vz"]),
             pops=np.array(["cold", "hot", "halo"]), n_pop=np.array([len(S[n]) if n in S else 0 for n in ("cold", "hot", "halo")]), history=history,
             omega_at_snap=omega_t(t_snap, b["Omega"], history), **{f"fit_{a}": v for a, v in b.items()}, R0=R0, eta=ETA, omega_i=OMEGA_I)
    log(f"saved {len(rows):,} samples -> {OUT / f'{k}_{history}{tag}.npz'} ({(time.time() - t0) / 60:.1f} min total); eta {ETA}, Omega_i {OMEGA_I:.2f}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--test", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--model", choices=list(FITS))
    ap.add_argument("--history", choices=["slowing", "constant"])
    ap.add_argument("--backward", action="store_true")
    ap.add_argument("--n-cold", type=int, default=400_000)
    ap.add_argument("--n-hot", type=int, default=400_000)
    ap.add_argument("--eta", type=float, default=None, help="deceleration rate; with --age-t the initial pattern speed is solved for")
    ap.add_argument("--age-t", type=float, default=None, help="fiducial (present-day) time in kpc/(km/s) to keep fixed when changing eta")
    ap.add_argument("--spiral", action="append", default=[], help="m,Omega_s,contrast,phase_deg,pitch_deg (rigid spiral mode; repeatable)")
    ap.add_argument("--tag", default="", help="suffix of the output file names")
    ap.add_argument("--omega", type=float, default=None, help="today's pattern speed (overrides the fit's; bar shape and v_c unchanged)")
    a = ap.parse_args()
    if a.omega is not None:
        global OMEGA_OVERRIDE
        OMEGA_OVERRIDE = a.omega
    if a.test:
        test()
    if a.run:
        tag = ""
        if a.eta is not None:
            global ETA, OMEGA_I
            Om0 = fit(a.model)["Omega"]
            OMEGA_I = omega_i_for_age(Om0, a.eta, a.age_t) if a.age_t else OMEGA_I
            ETA = a.eta
            tag = f"_eta{a.eta:g}"
        for sp in a.spiral:
            m_, om_, c_, ph_, p_ = [float(v) for v in sp.split(",")]
            SPIRALS.append(dict(m=int(m_), Om=om_, contrast=c_, phase=ph_, pitch=p_))
        run(a.model, a.history, a.n_cold, a.n_hot, tag=tag + a.tag)
    if a.backward:
        OUT.mkdir(parents=True, exist_ok=True)
        backward(a.model, a.history)


if __name__ == "__main__":
    main()
