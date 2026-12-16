"""The small red spot in the <v_R> panel (upper-right lobe of the quadrupole, (x, y) ~ (2.3, 1.0) kpc): kernel noise or a real feature, and
which kernel setting removes it without washing out the bar quadrupole.

Asked by the user (2026-12-16): "There is a little red dot in the upper right quadrupole feature. Is that a kernel smoothing issue? Can we
remove that problem?"
Facts first (new sample, outliers removed): the spot is +46.7 km/s at (2.3, 1.0) kpc where the bandwidth sits at its floor (h = H_MIN = 0.20
kpc, N_eff 144); the 0.5-1 kpc annulus around it averages +19.0; the same spot was in the original-sample map (+45.4 at (2.4, 1.0)).
Tests:
  1. bootstrap (500 resamples, seed 1) of the stars within 3h of the spot: the standard error of the kernel-weighted <v_R> there, and the
     spot's excess over the annulus in units of it;
  2. the Gaussian-kernel maps rebuilt with (N_EFF, H_MIN) = (150, 0.2) [current], (300, 0.2), (150, 0.3), (300, 0.3):
     - the spot (max <v_R> within 0.5 kpc of (2.3, 1.0)) and its excess over the annulus;
     - the small-scale roughness inside R < 5 kpc: robust sd of <v_R> minus the same map smoothed by a further 0.5 kpc Gaussian;
     - the bar quadrupole: <v_R> m = 2 at R 1-4 kpc (amplitude, phase);
     - the bandwidth at the spot and the median h at R < 2 kpc.
Out: printed; results/kinematic_map_red_spot_kernel_bandwidth_tests.json
Run: python check_kinematic_map_red_spot_kernel_bandwidth.py
"""
import json

import numpy as np
from scipy.ndimage import gaussian_filter

import plot_dr4_mira_bar_kinematic_maps_publication as K
from common import RESULTS_DIR

SPOT = (2.3, 1.0)


def nan_smooth(M, sig):
    ok = np.isfinite(M)
    num = gaussian_filter(np.where(ok, M, 0.0), sig)
    den = gaussian_filter(ok.astype(float), sig)
    return np.where(ok, num / np.maximum(den, 1e-9), np.nan)


def main():
    s, bad = K.load_stars()
    s = s[~bad].reset_index(drop=True)
    out = {}
    # 1. bootstrap at the spot (current bandwidth there, 0.20 kpc)
    h = 0.20
    d = np.hypot(s.x - SPOT[0], s.y - SPOT[1]).to_numpy()
    k = d < 3 * h
    w, v = np.exp(-d[k] ** 2 / (2 * h ** 2)), s.vR.to_numpy()[k]
    rng = np.random.default_rng(1)
    bs = []
    for _ in range(500):
        i = rng.integers(0, k.sum(), k.sum())
        bs.append(np.sum(w[i] * v[i]) / np.sum(w[i]))
    mean = float(np.sum(w * v) / w.sum())
    se = float(np.std(bs))
    ann = (d > 0.5) & (d < 1.0)
    print(f"spot: {int(k.sum())} stars within 3h = {3 * h:.2f} kpc; kernel-weighted <v_R> {mean:.1f} +- {se:.1f} km/s (bootstrap); plain mean of "
          f"the stars at 0.5-1 kpc {s.vR.to_numpy()[ann].mean():.1f} ({int(ann.sum())} stars)")
    out["bootstrap"] = dict(n_stars=int(k.sum()), weighted_mean=mean, se=se, annulus_plain_mean=float(s.vR.to_numpy()[ann].mean()))
    # 2. bandwidth variants
    c = np.arange(-K.LIM - 1, K.LIM + 1 + 1e-9, K.STEP)
    X, Y = np.meshgrid(c, c, indexing="ij")
    Rn = np.hypot(X, Y)
    dsp = np.hypot(X - SPOT[0], Y - SPOT[1])
    out["variants"] = {}
    n0, h0 = K.N_EFF, K.H_MIN
    for neff, hmin in ((150, 0.2), (300, 0.2), (150, 0.3), (300, 0.3)):
        K.N_EFF, K.H_MIN = neff, hmin
        H = K.bandwidth_map(s.x.to_numpy(), s.y.to_numpy(), c)
        _, _, mp = K.kernel_maps(s, c, H)
        vR = mp["vR"]
        isp = np.nanargmax(np.where(dsp < 0.5, vR, -np.inf))
        spot = float(vR.ravel()[isp])
        annv = float(np.nanmean(vR[(dsp > 0.5) & (dsp < 1.0)]))
        rough = vR - nan_smooth(vR, 0.5 / K.STEP)
        inner = (Rn < 5) & np.isfinite(rough)
        r_sd = float(1.4826 * np.nanmedian(np.abs(rough[inner] - np.nanmedian(rough[inner]))))
        a, ph = K.m024(X, Y, vR, 1, 4)
        hs = float(H.ravel()[isp])
        r = dict(spot=spot, annulus=annv, excess=spot - annv, roughness_R5=r_sd, m2_amp=float(a), m2_phase=float(ph), h_spot=hs,
                 h_med_R2=float(np.median(H[Rn < 2])))
        out["variants"][f"N_EFF {neff}, H_MIN {hmin}"] = r
        print(f"N_EFF {neff:3d}, H_MIN {hmin:.1f}: spot {spot:5.1f} (annulus {annv:4.1f}, excess {spot - annv:4.1f} = {(spot - annv) / se:.1f} x the "
              f"bootstrap SE at h 0.2); roughness (R < 5, vs 0.5 kpc smoothing) {r_sd:.2f} km/s; v_R m = 2 (R 1-4) {a:.1f} at {ph:+.1f} deg; "
              f"h at the spot {hs:.2f}, median h at R < 2 {r['h_med_R2']:.2f} kpc")
    K.N_EFF, K.H_MIN = n0, h0
    json.dump(out, open(RESULTS_DIR / "kinematic_map_red_spot_kernel_bandwidth_tests.json", "w"), indent=1)


if __name__ == "__main__":
    main()
