"""Scatter model (test-particle) samples by the distance errors of the Gaia DR4 sample they are compared with (user, 2026-12-10: "When you
make the comparison plot, remember to scatter the median distance error of the sample to the model").

(1) For each DR4 comparison sample of the solar-neighbourhood figures (resonance_check_gaia_dr4.py extract, standard frame, zero-point
    corrected parallaxes; columns x..vz, R, vR, vphi, Lz, mh, poe = parallax / error):
      local300  : 'disc' stars within 300 pc of the Sun (local velocity plane; parallax/error > 5)
      dillamore : 'halo' sample (Dillamore et al. Fig. 4 volume: |R - R0| < 1 kpc, |phi - phi_sun| < 15 deg, |z| < 2 kpc)
      fig6      : 'fig6' sample (0 < L_z < 500, |phi - phi_sun| < 15 deg, |z| < 2 kpc, parallax/error > 10)
      rvphi     : 'rvphi' sample (<v_R>(L_z, phi) maps)
    the median fractional parallax error 1 / poe in heliocentric-distance bins, and the sample's minimum poe (its cut).
(2) scatter_rows(rows, sample): model rows [R, dphi_deg (+ in the direction of rotation), z, v_R, v_phi, v_z] -> Galactocentric
    Cartesian (Sun at x = -R0, z_sun, rotation clockwise, as the data) -> heliocentric (l, b, d, mu_l*, mu_b, v_los) in the standard frame
    -> parallax 1/d scattered by a Gaussian of sigma = f(d) / d (f = the sample's median fractional error at that distance) -> the sample's
    poe cut applied to the scattered parallax / sigma -> back to R, dphi, z, v_R, v_phi, v_z with d' = 1 / parallax'. Proper motions and
    v_los are kept (their errors are not added: only the distance error, as asked).
Usage: python model_distance_error_scatter.py   (measures and saves the error profiles)
Output: results/dr4_comparison_samples_median_fractional_distance_error.json
"""
import json

import numpy as np

import observe
import resonance_check_gaia_dr4 as rc
from common import RESULTS_DIR

R0 = rc.STANDARD_FRAME["R0"]
OUTJ = RESULTS_DIR / "dr4_comparison_samples_median_fractional_distance_error.json"
DB = np.array([0.0, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0])


def _set_frame():
    observe.FRAME = dict(galcen_distance=R0, z_sun=rc.Z_SUN, galcen_v_sun=rc.STANDARD_FRAME["vsun"])


def measure(only=None):
    f = np.load(rc.DIR / "local_hunter24.npz")
    out = json.load(open(OUTJ)) if (only and OUTJ.exists()) else {}
    for name, key in (("local300", "disc"), ("local1kpc", "disc"), ("dillamore", "halo"), ("fig6", "fig6"), ("rvphi", "rvphi")):
        if only and name not in only:
            continue
        A = f[key]
        d = np.sqrt((A[:, 0].astype(float) + R0) ** 2 + A[:, 1].astype(float) ** 2 + (A[:, 2].astype(float) - rc.Z_SUN) ** 2)
        poe = A[:, 11].astype(float)
        if name in ("local300", "local1kpc"):
            m = d < (0.3 if name == "local300" else 1.0)
            d, poe = d[m], poe[m]
        del A
        idx = np.digitize(d, DB) - 1
        med = [float(np.median(1.0 / poe[idx == i])) if (idx == i).sum() >= 100 else None for i in range(len(DB) - 1)]
        out[name] = dict(edges=DB.tolist(), median_frac_error=med, n=[int((idx == i).sum()) for i in range(len(DB) - 1)],
                         poe_min=float(np.percentile(poe, 0.1)), median_frac_error_all=float(np.median(1.0 / poe)), n_total=int(len(d)),
                         median_distance=float(np.median(d)))
        o = out[name]
        print(f"{name}: {o['n_total']:,} stars, median d {o['median_distance']:.2f} kpc, median sigma_parallax/parallax {o['median_frac_error_all']:.4f}, "
              f"poe cut ~{o['poe_min']:.1f}; per distance bin: " +
              ", ".join(f"{DB[i]:g}-{DB[i + 1]:g}: {v:.3f}" for i, v in enumerate(med) if v is not None), flush=True)
    json.dump(out, open(OUTJ, "w"), indent=1)
    return out


POE_CUT = {"local300": 5.0, "local1kpc": 5.0, "dillamore": 10.0, "fig6": 10.0, "rvphi": 5.0, "kawata10": 10.0}   # the samples' documented parallax/error cuts
                                                                          # (resonance_check_gaia_dr4.extract: poe > 5; halo/fig6 base > 10)


def measure_kawata10():
    """The action-space sample (kawata2021_action_space_resonances_gaia_dr4 extract; radius-weighted draw) at parallax/error > 10 and
    |phi - phi_sun| < 25 deg, as in resonance_band_vR_sign_data_vs_adopted_model.py."""
    import kawata2021_action_space_resonances_gaia_dr4 as K
    z = np.load(K.OUT / "sample.npz")
    xv, poe = z["xv"], z["poe"].astype(float)
    x, y, zz = xv[:, 0].astype(float), xv[:, 1].astype(float), xv[:, 2].astype(float)
    dphi = np.degrees(np.angle(np.exp(1j * (np.arctan2(y, x) - np.pi))))
    m = (poe > 10) & (np.abs(dphi) < 25)
    d = np.sqrt((x[m] + R0) ** 2 + y[m] ** 2 + (zz[m] - rc.Z_SUN) ** 2)
    poe = poe[m]
    idx = np.digitize(d, DB) - 1
    med = [float(np.median(1.0 / poe[idx == i])) if (idx == i).sum() >= 100 else None for i in range(len(DB) - 1)]
    out = json.load(open(OUTJ))
    out["kawata10"] = dict(edges=DB.tolist(), median_frac_error=med, n=[int((idx == i).sum()) for i in range(len(DB) - 1)], poe_min=10.0,
                           median_frac_error_all=float(np.median(1.0 / poe)), n_total=int(len(d)), median_distance=float(np.median(d)))
    json.dump(out, open(OUTJ, "w"), indent=1)
    o = out["kawata10"]
    print(f"kawata10: {o['n_total']:,} stars, median d {o['median_distance']:.2f} kpc, median sigma/parallax {o['median_frac_error_all']:.4f}; " +
          ", ".join(f"{DB[i]:g}-{DB[i + 1]:g}: {v:.3f}" for i, v in enumerate(med) if v is not None), flush=True)


def profile(sample):
    o = json.load(open(OUTJ))[sample]
    e = np.array(o["edges"])
    c = 0.5 * (e[1:] + e[:-1])
    v = np.array([np.nan if x is None else x for x in o["median_frac_error"]])
    ok = np.isfinite(v)
    return c[ok], v[ok], POE_CUT[sample]


def scatter_rows(rows, sample, seed=11):
    """rows: [R, dphi_deg, z, v_R, v_phi, v_z] (model convention). Returns the scattered rows and the kept mask (poe cut)."""
    _set_frame()
    dc, fv, poe_min = profile(sample)
    R, dphi, z, vR, vphi, vz = [rows[:, i].astype(float) for i in range(6)]
    a = np.radians(dphi)
    x, y = -R * np.cos(a), R * np.sin(a)
    vx = -vR * np.cos(a) + vphi * np.sin(a)
    vy = vR * np.sin(a) + vphi * np.cos(a)
    g = observe.to_galactic(x, y, z, vx, vy, vz)
    l, b, d, pml, pmb, vlos = (g[k] for k in ("l", "b", "d", "pml", "pmb", "vlos"))
    frac = np.interp(d, dc, fv)                                        # median fractional error at this distance (flat beyond the ends)
    plx = 1.0 / d
    sig = frac * plx
    plx_obs = plx + sig * np.random.default_rng(seed).standard_normal(len(d))
    keep = (plx_obs > 0) & (plx_obs / sig > poe_min)
    d_obs = 1.0 / np.where(keep, plx_obs, np.nan)
    X = np.column_stack(observe.to_galactocentric(l, b, d_obs, pml, pmb, vlos))
    R2, phi2, z2, vR2, vphi2 = rc.to_cyl(*X.T)
    dphi2 = -np.degrees(np.angle(np.exp(1j * (phi2 - np.pi))))          # data convention -> + in the direction of rotation
    out = np.column_stack([R2, dphi2, z2, vR2, vphi2, X[:, 5]])
    return out, keep


def selftest():
    """Round trip without scatter must return the input; a fake star at the Sun's distance 1 kpc must move by f d in distance."""
    _set_frame()
    rng = np.random.default_rng(2)
    rows = np.column_stack([rng.uniform(7, 9.5, 2000), rng.uniform(-14, 14, 2000), rng.uniform(-1.5, 1.5, 2000), rng.normal(0, 40, 2000),
                            rng.normal(220, 30, 2000), rng.normal(0, 20, 2000)])
    R, dphi, z, vR, vphi, vz = rows.T
    a = np.radians(dphi)
    x, y = -R * np.cos(a), R * np.sin(a)
    vx, vy = -vR * np.cos(a) + vphi * np.sin(a), vR * np.sin(a) + vphi * np.cos(a)
    g = observe.to_galactic(x, y, z, vx, vy, vz)
    l, b, d, pml, pmb, vlos = (g[k] for k in ("l", "b", "d", "pml", "pmb", "vlos"))
    X = np.column_stack(observe.to_galactocentric(l, b, d, pml, pmb, vlos))
    R2, phi2, z2, vR2, vphi2 = rc.to_cyl(*X.T)
    dphi2 = -np.degrees(np.angle(np.exp(1j * (phi2 - np.pi))))
    err = np.max(np.abs(np.column_stack([R2, dphi2, z2, vR2, vphi2, X[:, 5]]) - rows), 0)
    print("round-trip max |error| per column (R, dphi, z, vR, vphi, vz):", np.round(err, 6))


if __name__ == "__main__":
    selftest()
    measure()
