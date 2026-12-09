"""What spiral arms does our final bar need to explain the disc's v_R signatures? (user, 2026-12-09: "Add spiral arm in and see what
spiral arm do we need.")

Bar: the Hunter+24 FINAL fit (Omega_b 32.94, phi_b 23.56, S 1.105, bar_frac 1.100), slowing bar as Dillamore et al. (2025) (the best
bar-only model for Hercules: bar_pattern_speed_scan_local_vR_asymmetry.py). Spirals: Khalil et al. (arXiv:2411.12800) modes, an
adaptation of Cox & Gomez (2002):
    Phi_s,m = Phi_0(R0) xi_m(R) H_m(R) cos[m (phi - phi_s,m,0 - Omega_s,m (t - t_now)) + m ln(R/R0) / tan p_m] [sech(K z / beta)]^beta,
    xi_m(R) = K_m (R0^2 s^2 + m h R0 s + 0.3 m^2 h^2) / (R^2 s^2 + m h R s + 0.3 m^2 h^2) * (R^3 s + 0.3 m h R^2) / (R0^3 s + 0.3 m h R0^2),
    s = sin p_m, h = 0.13 kpc, K = m / (R s), beta = K h (1 + 0.4 K h)   (Cox & Gomez vertical profile; xi = their 1/(K D) normalised at R0),
with phi measured from the Sun in the direction of rotation (Khalil: bar at +28 deg). Arms are the potential minima. Amplitude: set by
the LOCAL SURFACE-DENSITY CONTRAST Sigma_s / Sigma_baryon(R0), as Khalil report it (m = 2: 24.9%, m = 3: 9.3%), so that it does not
depend on the zero point of Phi_0; Sigma_s from the Poisson density of the expanded spiral potential. Radial cut-off H: inner =
max(bar CR, spiral ILR), outer = spiral OLR (Khalil's rule), computed in our potential, smoothed with tanh over 0.5 kpc (their
footnote's form; a hard step at the m = 3 inner cut-off, ~8 kpc, would put a force spike 0.2 kpc from the Sun). Growth: Dehnen
polynomial over the first half of one spiral rotation 2 pi / Omega_s, plateau for the second half (Khalil). Khalil fiducial: m = 2:
Omega_s 13.1, 24.9%, phi_0 47.8 deg, p 8.1 deg; m = 3: 16.4, 9.3%, 81.7 deg, 13.7 deg (fitted with THEIR bar at 37 km/s/kpc).
Model observables (backward integration, Dehnen 2000; cold Chiba et al. disc DF): the local fractional v_R asymmetry A(v_phi) at the
Sun (Hercules v_phi 140-210, Sirius/Horn 240-265, correlation with DR4 over 130-300); the MEDIAN v_R at 30 disc points (R 6-11 kpc,
phi - phi_sun = -20, -10, 0, 10, 20 deg, z = 0) from a velocity grid at each point (8 km/s).
Data: DR4 within 300 pc (A(v_phi)); median v_R of DR4 stars within 0.25 kpc (in-plane) and |z| < 0.5 of each point, from the
all-azimuth, radius-weighted sample of kawata2021_action_space_resonances_gaia_dr4.py (standard frame).
Usage: python spiral_arms_with_final_bar_local_and_disc_vR.py --test | --run [--models ...] | --plot
Output: results/spiral_arms_with_final_bar.{csv,txt,npz}, figures/spiral_arms_with_final_bar_*.png
"""
import argparse
import json
import time

import numpy as np
import pandas as pd
import agama
from scipy.ndimage import gaussian_filter

import steady_state_likelihood as ssl
import solar_neighbourhood_resonances_test_particles as tp
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
import kawata2021_action_space_resonances_gaia_dr4 as K
from common import RESULTS_DIR, set_style, savefig, INK, INK_2, ACCENT, BLUE_RAMP

agama.setUnits(mass=1, length=1, velocity=1)
R0 = tp.R0
H_S, DELTA_CUT = 0.13, 0.5
KHALIL = {2: dict(Om=13.1, contrast=0.249, phase=47.8, pitch=8.1), 3: dict(Om=16.4, contrast=0.093, phase=81.7, pitch=13.7)}
POINTS = [(R, d) for R in (6.0, 7.0, 8.0, 9.0, 10.0, 11.0) for d in (-20.0, -10.0, 0.0, 10.0, 20.0)]
VR_G, VP_G = np.arange(-150, 150.01, 3.0), np.arange(100, 350.01, 3.0)
VR_C, VP_C = np.arange(-200, 200.01, 8.0), np.arange(60, 360.01, 8.0)
MODELS = {
    "bar only": [],
    "bar + Khalil m=2": [dict(m=2, **KHALIL[2])],
    "bar + Khalil m=2 + m=3 (fiducial)": [dict(m=2, **KHALIL[2]), dict(m=3, **KHALIL[3])],
    "bar + m=2, Omega_s 18": [dict(m=2, **dict(KHALIL[2], Om=18.0))],
    "bar + m=2, Omega_s 23": [dict(m=2, **dict(KHALIL[2], Om=23.0))],
    "bar + m=2, Omega_s 28": [dict(m=2, **dict(KHALIL[2], Om=28.0))],
    "bar + m=2, phase 0": [dict(m=2, **dict(KHALIL[2], phase=0.0))],
    "bar + m=2, phase 90": [dict(m=2, **dict(KHALIL[2], phase=90.0))],
    "bar + m=2, phase 135": [dict(m=2, **dict(KHALIL[2], phase=135.0))],
    "bar + m=2, contrast x0.5": [dict(m=2, **dict(KHALIL[2], contrast=0.1245))],
    "bar + m=2, contrast x2": [dict(m=2, **dict(KHALIL[2], contrast=0.498))],
}


def axi_and_bar():
    axi, bar, pot, H, b = tp.potentials("hunter24", "slowing")
    return axi, pot, H, b


def resonance_radius(axi, Om_p, m, kind):
    R = np.linspace(1.0, 40.0, 4000)
    vc = np.sqrt(-R * axi.force(np.column_stack([R, 0 * R, 0 * R]))[:, 0])
    Om = vc / R
    kap = np.sqrt(R * np.gradient(Om ** 2, R) + 4 * Om ** 2)
    f = {"CR": Om, "ILR": Om - kap / m, "OLR": Om + kap / m}[kind] - Om_p
    j = np.flatnonzero(np.sign(f[:-1]) != np.sign(f[1:]))
    return float(R[j[0]]) if len(j) else np.nan


def spiral_function(m, pitch_deg, Rmin, Rmax):
    s = np.sin(np.radians(pitch_deg))
    xi0 = (R0 ** 3 * s + 0.3 * m * H_S * R0 ** 2) / (R0 ** 2 * s ** 2 + m * H_S * R0 * s + 0.3 * m ** 2 * H_S ** 2)

    def fn(xyz):
        x, y, z = xyz[:, 0], xyz[:, 1], xyz[:, 2]
        R = np.maximum(np.hypot(x, y), 1e-3)
        xi = (R ** 3 * s + 0.3 * m * H_S * R ** 2) / (R ** 2 * s ** 2 + m * H_S * R * s + 0.3 * m ** 2 * H_S ** 2) / xi0
        Hc = 0.25 * (1 + np.tanh((R - Rmin) / DELTA_CUT)) * (1 - np.tanh((R - Rmax) / DELTA_CUT))
        Kz = m / (R * s)
        beta = Kz * H_S * (1 + 0.4 * Kz * H_S)
        vert = np.cosh(np.clip(Kz * z / beta, -50, 50)) ** (-beta)
        return -xi * Hc * np.cos(m * np.arctan2(y, x) + m * np.log(R / R0) / np.tan(np.radians(pitch_deg))) * vert   # unit amplitude, arms = minima
    return fn


def spiral_potential(axi, H, b, mode, Om_bar, sig_scale=1.0):
    m = mode["m"]
    Rmin = max(resonance_radius(axi, Om_bar, 2, "CR"), resonance_radius(axi, mode["Om"], m, "ILR"))
    Rmax = resonance_radius(axi, mode["Om"], m, "OLR")
    if not np.isfinite(Rmax):
        Rmax = 40.0
    unit = agama.Potential(type="CylSpline", potential=spiral_function(m, mode["pitch"], Rmin, Rmax), mmax=m, symmetry="none",
                           gridSizeR=60, gridSizez=30, Rmin=0.3, Rmax=60.0, zmin=0.02, zmax=10.0)
    # amplitude from the local surface-density contrast
    zz = np.linspace(-3, 3, 601)
    ang = np.linspace(0, 2 * np.pi / m, 72, endpoint=False)
    Sig = np.array([np.trapezoid(unit.density(np.column_stack([np.full(len(zz), R0 * np.cos(a_)), np.full(len(zz), R0 * np.sin(a_)), zz])), zz)
                    for a_ in ang])
    F = ssl.family_files("mw")
    bary = agama.Potential(file=str(F["baryon_axi"]))
    Sig_b = sig_scale * np.trapezoid(bary.density(np.column_stack([np.full(len(zz), R0), np.zeros(len(zz)), zz])), zz)   # x v_c^2 for a rescaled model
    amp = mode["contrast"] / (0.5 * (Sig.max() - Sig.min()) / Sig_b)
    # pattern: arms at R0 at psi = psi_sun + phase at t_now, rotating at Omega_s; growth over one spiral rotation (half, then plateau)
    T = 2 * np.pi / mode["Om"]
    ts = np.linspace(0.0, H["tf"] + tp.WINDOW["slowing"][0] + 0.05, 4001)
    psi_sun = -np.radians(b["phi_b"])
    alpha = psi_sun + np.radians(mode["phase"]) + mode["Om"] * (ts - H["tf"])
    xi_ = np.clip((ts - (H["tf"] - T)) / (T / 2) * 2 - 1, -1, 1)
    G = np.where(ts < H["tf"] - T, 0.0, 3 / 16 * xi_ ** 5 - 5 / 8 * xi_ ** 3 + 15 / 16 * xi_ + 0.5)
    pot = agama.Potential(potential=unit, rotation=np.column_stack([ts, alpha]), scale=np.column_stack([ts, amp * G, np.ones_like(ts)]))
    info = dict(m=m, Rmin=Rmin, Rmax=Rmax, amp=float(amp), Sigma_baryon_R0=float(Sig_b),
                vR_force_ratio=float(amp * np.max(np.abs(np.gradient(spiral_function(m, mode["pitch"], Rmin, Rmax)(
                    np.column_stack([np.linspace(R0 - 0.5, R0 + 0.5, 201), np.zeros(201), np.zeros(201)])), 0.005))) / -axi.force([R0, 0, 0])[0]))
    return pot, unit, info


def backward_f(pot, axi, H, b, points_xy, vr, vp, nsub):
    cold = tp.dfs(axi)["cold"]
    af = agama.ActionFinder(axi)
    dv = vr[1] - vr[0]
    off = (np.arange(nsub) + 0.5) / nsub - 0.5
    oR, oP = np.meshgrid(off * dv, off * dv, indexing="ij")
    VRm, VPm = np.meshgrid(vr, vp, indexing="ij")
    vR = (VRm.ravel()[:, None] + oR.ravel()[None, :]).ravel()
    vP = (VPm.ravel()[:, None] + oP.ravel()[None, :]).ravel()
    out = []
    ics = []
    for (x, y) in points_xy:
        R, ps = np.hypot(x, y), np.arctan2(y, x)
        c, s = np.cos(ps), np.sin(ps)
        n = len(vR)
        ics.append(np.column_stack([np.full(n, x), np.full(n, y), np.zeros(n), vR * c - vP * s, vR * s + vP * c, np.zeros(n)]))
    ic = np.vstack(ics)
    o = agama.orbit(potential=pot, ic=ic, timestart=H["tf"], time=-H["tf"], trajsize=2, accuracy=tp.ACC, **ssl.ORBIT_KW)
    f = cold(af(np.stack([z[-1] for z in o[:, 1]]), actions=True))
    f = f.reshape(len(points_xy), -1, nsub * nsub).mean(2).reshape(len(points_xy), len(vr), len(vp))
    return f


def point_xy(b, R, dphi_deg):
    ps = -np.radians(b["phi_b"]) + np.radians(dphi_deg)          # sim frame: rotation counter-clockwise, Sun at -phi_b
    return R * np.cos(ps), R * np.sin(ps)


def median_vR(f, vr):
    c = np.cumsum(f.sum(1))
    return float(np.interp(0.5 * c[-1], c, vr)) if c[-1] > 0 else np.nan


def data_points():
    z = np.load(K.OUT / "sample.npz")
    xv = z["xv"]
    x, y, zz = xv[:, 0].astype(float), xv[:, 1].astype(float), xv[:, 2].astype(float)
    R = np.hypot(x, y)
    vR = (x * xv[:, 3] + y * xv[:, 4]) / R
    out = []
    for Rp, d in POINTS:
        ph = np.pi - np.radians(d)                                   # data (astropy) frame: Sun at phi = pi; rotation towards decreasing phi
        px, py = Rp * np.cos(ph), Rp * np.sin(ph)
        m = ((x - px) ** 2 + (y - py) ** 2 < 0.25 ** 2) & (np.abs(zz) < 0.5)
        v = vR[m]
        out.append(dict(R=Rp, dphi=d, n=int(m.sum()), median_vR=float(np.median(v)) if m.sum() > 30 else np.nan,
                        err=float(1.2533 * np.std(v) / np.sqrt(max(m.sum(), 1))) if m.sum() > 30 else np.nan))
    return pd.DataFrame(out)


def local_profile_data():
    C = np.load(P.CACHE)
    e = (np.append(VR_G - 1.5, VR_G[-1] + 1.5), np.append(VP_G - 1.5, VP_G[-1] + 1.5))
    n = np.histogram2d(C["loc_vR"], C["loc_vphi"], bins=e)[0]
    return prof(n)


def prof(n):
    A = P.frac_asym_profile(n)
    tot = n.sum(0)
    return np.where(tot > 0.02 * tot.max(), gaussian_filter(np.nan_to_num(A), 1), np.nan)


def evaluate(name, modes, axi, pot_bar, H, b, dpts, Ad):
    pots, infos = [pot_bar], []
    for md in modes:
        sp_, unit, info = spiral_potential(axi, H, b, md, b["Omega"])
        pots.append(sp_)
        infos.append(info)
    pot = agama.Potential(*pots) if len(pots) > 1 else pot_bar
    t0 = time.time()
    xs, ys = point_xy(b, R0, 0.0)
    fl = backward_f(pot, axi, H, b, [(xs, ys)], VR_G, VP_G, 2)[0]
    Am = prof(fl)
    fp = backward_f(pot, axi, H, b, [point_xy(b, R, d) for R, d in POINTS], VR_C, VP_C, 1)
    med = np.array([median_vR(fp[i], VR_C) for i in range(len(POINTS))])
    win = (VP_G > 130) & (VP_G < 300) & np.isfinite(Am) & np.isfinite(Ad)
    ok = np.isfinite(dpts.median_vR.values)
    resid = med[ok] - dpts.median_vR.values[ok]
    row = dict(model=name, A_hercules=float(np.nanmean(Am[(VP_G > 140) & (VP_G < 210)])), A_sirius_horn=float(np.nanmean(Am[(VP_G > 240) & (VP_G < 265)])),
               corr_local=float(np.corrcoef(Am[win], Ad[win])[0, 1]), rms_median_vR=float(np.sqrt(np.mean(resid ** 2))),
               chi2_median_vR=float(np.sum(resid ** 2 / (dpts.err.values[ok] ** 2 + 2.0 ** 2))), minutes=(time.time() - t0) / 60,
               spirals="; ".join(f"m={i['m']}: cut {i['Rmin']:.1f}-{i['Rmax']:.1f} kpc, amp {i['amp']:.0f} (km/s)^2, max F_R ratio {i['vR_force_ratio']:.3f}"
                                 for i in infos))
    return row, Am, med


def test():
    axi, pot_bar, H, b = axi_and_bar()
    for m in (2, 3):
        md = dict(m=m, **KHALIL[m])
        sp_, unit, info = spiral_potential(axi, H, b, md, b["Omega"])
        fn = spiral_function(m, md["pitch"], info["Rmin"], info["Rmax"])
        rng = np.random.default_rng(0)
        p = np.column_stack([rng.uniform(-14, 14, 3000), rng.uniform(-14, 14, 3000), rng.uniform(-0.5, 0.5, 3000)])
        Rr = np.hypot(p[:, 0], p[:, 1])
        p = p[(Rr > 5) & (Rr < 13)]
        d = unit.potential(p) - fn(p)
        print(f"m={m}: CylSpline vs analytic, max |dPhi| {np.max(np.abs(d)):.4f} of max |Phi| {np.max(np.abs(fn(p))):.3f} (unit amplitude); "
              f"cut-offs {info['Rmin']:.2f}-{info['Rmax']:.2f} kpc (Khalil: m=2 6.6-26.4, m=3 8.0-19.6 with their bar 37); amplitude {info['amp']:.1f} (km/s)^2; "
              f"Sigma_baryon(R0) {info['Sigma_baryon_R0']:.3g} Msun/kpc^2; peak radial-force ratio at R0 +-0.5 kpc {info['vR_force_ratio']:.4f}")
        ang = np.linspace(-np.pi, np.pi, 3601)
        ring = np.column_stack([R0 * np.cos(ang), R0 * np.sin(ang), 0 * ang])
        ph = sp_.potential(ring, t=H["tf"])
        mins = np.degrees(ang[1:-1][(ph[1:-1] < ph[:-2]) & (ph[1:-1] < ph[2:])] + np.radians(b["phi_b"]))
        print(f"   arms (potential minima) at R0 at the present time: phi - phi_sun = {np.round(np.sort((mins + 180) % 360 - 180), 1).tolist()} deg "
              f"(expected {md['phase']} + k 360/{m}); amplitude at t_now - 2pi/Omega_s - 0.1: "
              f"{np.max(np.abs(sp_.potential(ring, t=H['tf'] - 2 * np.pi / md['Om'] - 0.1))):.3g}")
    dpts = data_points()
    print(dpts.to_string(index=False, float_format=lambda v: f"{v:.2f}"))


def run(names):
    axi, pot_bar, H, b = axi_and_bar()
    dpts = data_points()
    Ad = local_profile_data()
    rows, profs, meds = [], {}, {}
    for name in names:
        row, Am, med = evaluate(name, MODELS[name], axi, pot_bar, H, b, dpts, Ad)
        rows.append(row)
        profs[name], meds[name] = Am, med
        print(f"{name:38s}: A_Herc {row['A_hercules']:+.3f}, A_Sirius/Horn {row['A_sirius_horn']:+.3f}, local corr {row['corr_local']:+.2f}, "
              f"median v_R rms {row['rms_median_vR']:.2f} km/s (chi2 {row['chi2_median_vR']:.0f}) [{row['minutes']:.1f} min] {row['spirals']}", flush=True)
    df = pd.DataFrame(rows)
    old = RESULTS_DIR / "spiral_arms_with_final_bar.csv"
    if old.exists():
        prev = pd.read_csv(old)
        df = pd.concat([prev[~prev.model.isin(df.model)], df], ignore_index=True)
    df.to_csv(old, index=False)
    d0 = dict(model="Gaia DR4", A_hercules=float(np.nanmean(Ad[(VP_G > 140) & (VP_G < 210)])), A_sirius_horn=float(np.nanmean(Ad[(VP_G > 240) & (VP_G < 265)])))
    with open(RESULTS_DIR / "spiral_arms_with_final_bar.txt", "w") as fo:
        fo.write(f"DR4: A_Hercules {d0['A_hercules']:+.3f}, A_Sirius/Horn {d0['A_sirius_horn']:+.3f}\n")
        fo.write(df.to_string(index=False, float_format=lambda v: f"{v:+.3f}") + "\n")
    npz = RESULTS_DIR / "spiral_arms_with_final_bar_profiles.npz"
    prevz = dict(np.load(npz)) if npz.exists() else {}
    prevz.update({f"prof::{k}": v for k, v in profs.items()})
    prevz.update({f"med::{k}": v for k, v in meds.items()})
    prevz.update(dict(data_prof=Ad, vphi=VP_G, data_median=dpts.median_vR.values, data_err=dpts.err.values, data_n=dpts.n.values,
                      points=np.array(POINTS)))
    np.savez(npz, **prevz)


def plot(names):
    import matplotlib.pyplot as plt
    set_style()
    z = np.load(RESULTS_DIR / "spiral_arms_with_final_bar_profiles.npz")
    df = pd.read_csv(RESULTS_DIR / "spiral_arms_with_final_bar.csv").set_index("model")
    pts = z["points"]
    fig = plt.figure(figsize=(18, 10.5), layout="constrained")
    gs = fig.add_gridspec(2, 3)
    a0 = fig.add_subplot(gs[0, :2])
    a0.plot(z["vphi"], z["data_prof"], color=INK, lw=2.6, label="Gaia DR4 (300 pc)")
    cols = [BLUE_RAMP[6], ACCENT, "#2a9d5c", BLUE_RAMP[3], "#8e44ad", "#c0392b"]
    for nm, col in zip(names, cols):
        if f"prof::{nm}" in z.files:
            a0.plot(z["vphi"], z[f"prof::{nm}"], color=col, lw=1.8,
                    label=f"{nm} (Sirius/Horn {df.loc[nm, 'A_sirius_horn']:+.2f}; disc median $v_R$ rms {df.loc[nm, 'rms_median_vR']:.1f})")
    a0.axhline(0, color=INK_2, lw=0.8)
    a0.axvspan(140, 210, color=ACCENT, alpha=0.07, lw=0)
    a0.axvspan(240, 265, color=BLUE_RAMP[4], alpha=0.12, lw=0)
    a0.set(xlabel=r"$v_\phi$ [km s$^{-1}$]", ylabel=r"$[n(v_R>0) - n(v_R<0)] / n$", xlim=(100, 340), ylim=(-0.6, 0.8),
           title=r"local $v_R$ asymmetry at the Sun (shaded: Hercules, Sirius/Horn; DR4 Sirius/Horn = " + f"{np.nanmean(z['data_prof'][(z['vphi'] > 240) & (z['vphi'] < 265)]):+.2f})")
    a0.legend(fontsize=10, loc="lower left")
    a1 = fig.add_subplot(gs[0, 2])
    for nm, col in zip(names, cols):
        if f"med::{nm}" in z.files:
            a1.plot(z["data_median"], z[f"med::{nm}"], "o", color=col, ms=5)
    lim = 12
    a1.plot([-lim, lim], [-lim, lim], color=INK_2, lw=0.8)
    a1.set(xlim=(-lim, lim), ylim=(-lim, lim), xlabel=r"DR4 median $v_R$ [km s$^{-1}$]", ylabel=r"model median $v_R$ [km s$^{-1}$]",
           title="30 disc points (R 6–11 kpc, ±20°); colours as left")
    axs = []
    for j, nm in enumerate([None] + names[:2]):
        a = fig.add_subplot(gs[1, j])
        axs.append(a)
        v = z["data_median"] if nm is None else z[f"med::{nm}"]
        sc = a.scatter(pts[:, 1], pts[:, 0], c=v, cmap="RdBu_r", vmin=-10, vmax=10, s=420, marker="s")
        a.set(xlabel=r"$\phi - \phi_\odot$ [deg]", ylabel="R [kpc]", xlim=(-25, 25), ylim=(5.4, 11.6),
              title="Gaia DR4: median $v_R$" if nm is None else nm)
    fig.colorbar(sc, ax=axs, location="right", shrink=0.9, label=r"median $v_R$ [km s$^{-1}$]")
    savefig(fig, "spiral_arms_with_final_bar_local_asymmetry_and_disc_median_vR")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--test", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--models", nargs="+", default=list(MODELS))
    a = ap.parse_args()
    if a.test:
        test()
    if a.run:
        run(a.models)
    if a.plot:
        plot(a.models)


if __name__ == "__main__":
    main()
