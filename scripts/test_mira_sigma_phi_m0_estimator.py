"""Why is the m > 0 residual of sigma_phi unclear when the sigma_phi map itself shows a bisymmetric pattern? (user, 2026-12-03)

The residual map (plot_dr4_mira_face_on_maps_m_above_0_residuals.py) removes sigma_{m=0}(R) = a0 of a fit of
a0 + m = 2, 4 terms to the robust sigma of 24 azimuthal sectors per 0.5 kpc ring, weighted by n / sigma^2. Two suspects:
  - the weighting: dense, low-sigma sectors dominate, so a0 is pulled to the near side;
  - the missing m = 1: the far side is hotter (PROGRESS 2026-12-03), and with unequal weights an m = 1 leaks into a0.
Per ring (R < 6 kpc) the sector sigma_phi and sigma_R and four estimates of the m = 0 level:
  A  weighted m = 0, 2, 4 (as used);  B  unweighted m = 0, 2, 4;  C  unweighted m = 0, 1, 2, 3, 4;  D  plain mean of the sectors.
For C also |m = 1|, |m = 2| and the angles of their maxima (bar major axis at -27 deg; near side phi = 180 deg).
Distance-error propagation: each star's distance moved by +1 dm_err (all else fixed) and its 6D recomputed
(observe.to_galactocentric); the rms change of v_phi and v_R per ring on the near (x < 0) and far (x > 0) side, and the sigma
inflation sqrt(sigma^2 + err^2) - sigma this would cause at the near side's sigma (a one-sigma, linear estimate).
v_phi check: the per-star m = 0, 2, 4 fit of panel (c) (vphi_m0) against the unweighted mean of 24 sector medians.
Figure: figures/gaia_dr4_lpv/mira_sigma_phi_and_sigma_R_against_azimuth_per_ring_m0_estimators.png
Run: python scripts/test_mira_sigma_phi_m0_estimator.py
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import ACCENT, INK_2, BLUE_RAMP, set_style, savefig
from observe import to_galactocentric
from dr4_mira_6d_and_kinematic_maps_mira_lc_vlos import robust_sd, vphi_m0
from plot_dr4_mira_face_on_maps_m_above_0_residuals import CAT, ZMAX, NSEC, NSEC_MIN, mad_correction

RINGS = np.arange(0.5, 6.01, 0.5)


def basis(ph, ms):
    cols = [np.ones(len(ph))]
    for m in ms:
        cols += [np.cos(m * ph), np.sin(m * ph)]
    return np.column_stack(cols)


def sector_sigma(R, phi, v, lo, hi, cf):
    sec = np.linspace(-np.pi, np.pi, NSEC + 1)
    out = []
    for s0, s1 in zip(sec[:-1], sec[1:]):
        k = (R >= lo) & (R < hi) & (phi >= s0) & (phi < s1) & np.isfinite(v)
        if k.sum() >= NSEC_MIN:
            out.append((0.5 * (s0 + s1), robust_sd(v[k]) * cf[min(int(k.sum()), len(cf) - 1)], int(k.sum())))
    return np.array(out)


def fits(t):
    ph, s, n = t[:, 0], t[:, 1], t[:, 2]
    w = np.sqrt(n) / s
    cA = np.linalg.lstsq(basis(ph, [2, 4]) * w[:, None], s * w, rcond=None)[0]
    cB = np.linalg.lstsq(basis(ph, [2, 4]), s, rcond=None)[0]
    cC = np.linalg.lstsq(basis(ph, [1, 2, 3, 4]), s, rcond=None)[0]
    return cA, cB, cC


def main():
    c = pd.read_csv(CAT, low_memory=False)
    sz = c[c["in_galactic_6d_sample"] & (c["z"].abs() < ZMAX)]
    R, phi = sz["R"].to_numpy(), sz["phi"].to_numpy()
    cf = mad_correction(ndraw=3000)
    res = {}
    for q, lab in [("vphi", "sigma_phi"), ("vR", "sigma_R")]:
        v = sz[q].to_numpy()
        print(f"\n{lab} per ring: m = 0 level A (weighted 0,2,4; used) / B (unweighted 0,2,4) / C (unweighted 0-4) / D (sector mean); "
              f"C: |m=1| at angle, |m=2| at angle (bar axis -27) [sectors; near-side / far-side sector mean]")
        res[q] = []
        for lo in RINGS[:-1]:
            hi = lo + 0.5
            t = sector_sigma(R, phi, v, lo, hi, cf)
            if len(t) < 12:
                continue
            cA, cB, cC = fits(t)
            a1, p1 = np.hypot(cC[1], cC[2]), np.degrees(np.arctan2(cC[2], cC[1]))
            a2, p2 = np.hypot(cC[3], cC[4]), np.degrees(0.5 * np.arctan2(cC[4], cC[3]))
            nr, fr = t[np.cos(t[:, 0]) < 0, 1].mean(), t[np.cos(t[:, 0]) > 0, 1].mean()
            res[q].append((lo, hi, t, cA, cB, cC))
            print(f"  R {lo:.1f}-{hi:.1f}: A {cA[0]:6.1f}  B {cB[0]:6.1f}  C {cC[0]:6.1f}  D {t[:, 1].mean():6.1f} | |m=1| {a1:5.1f} at {p1:+5.0f}, "
                  f"|m=2| {a2:5.1f} at {p2:+4.0f} [{len(t)}; near {nr:5.1f} / far {fr:5.1f}; n {int(t[:, 2].min())}-{int(t[:, 2].max())}]")

    # distance-error propagation
    d1 = sz["d_kpc"].to_numpy() * 10 ** (sz["dm_err"].to_numpy() / 5)
    x, y, z, vx, vy, vz = to_galactocentric(sz["l"].to_numpy(), sz["b"].to_numpy(), d1, sz["pml"].to_numpy(), sz["pmb"].to_numpy(),
                                            sz["v0"].to_numpy())
    R1 = np.hypot(x, y)
    dvR = (x * vx + y * vy) / R1 - sz["vR"].to_numpy()
    dvphi = -(x * vy - y * vx) / R1 - sz["vphi"].to_numpy()
    X = sz["x"].to_numpy()
    print("\ndistance +1 dm_err: rms change of v_phi / v_R (km/s) near (x < 0) | far (x > 0), and the implied sigma_phi inflation at the near "
          "side's sigma_phi, near | far:")
    for lo in np.arange(1.0, 5.6, 0.5):
        m = (R >= lo) & (R < lo + 0.5)
        n_, f_ = m & (X < 0), m & (X > 0)
        rn, rf = [np.sqrt(np.mean(dvphi[k] ** 2)) for k in (n_, f_)]
        qn, qf = [np.sqrt(np.mean(dvR[k] ** 2)) for k in (n_, f_)]
        sn = robust_sd(sz["vphi"].to_numpy()[n_])
        print(f"  R {lo:.1f}-{lo + 0.5:.1f}: v_phi {rn:5.1f} | {rf:5.1f};  v_R {qn:5.1f} | {qf:5.1f};  sigma_phi inflation at {sn:5.1f}: "
              f"{np.hypot(sn, rn) - sn:+5.1f} | {np.hypot(sn, rf) - sn:+5.1f}  [N {int(n_.sum())} | {int(f_.sum())}]")
    # v_phi m = 0: per-star fit (panel c) vs unweighted sector mean
    a0s, rows_v = vphi_m0(sz)
    print("\nv_phi m = 0: per-star m = 0, 2, 4 fit (panel c) vs unweighted mean of 24 sector medians:")
    vp = sz["vphi"].to_numpy()
    sec = np.linspace(-np.pi, np.pi, NSEC + 1)
    for r0, a0, _, _ in rows_v:
        if r0 > 6:
            break
        meds = [np.median(vp[(R >= r0 - 0.25) & (R < r0 + 0.25) & (phi >= s0) & (phi < s1)]) for s0, s1 in zip(sec[:-1], sec[1:])
                if ((R >= r0 - 0.25) & (R < r0 + 0.25) & (phi >= s0) & (phi < s1)).sum() >= NSEC_MIN]
        print(f"  R {r0:.2f}: per-star fit {a0:6.1f}, sector mean {np.mean(meds):6.1f} ({len(meds)} sectors), difference {a0 - np.mean(meds):+5.1f}")

    set_style()
    rows = [r for r in res["vphi"] if r[0] < 4.5]
    fig, axs = plt.subplots(2, 4, figsize=(22, 9.5), sharex=True)
    xx = np.linspace(-np.pi, np.pi, 361)
    for ax, (lo, hi, t, cA, cB, cC) in zip(axs.flat, rows):
        ax.scatter(np.degrees(t[:, 0]), t[:, 1], s=8 + 40 * t[:, 2] / t[:, 2].max(), color=INK_2, zorder=3, label="sector robust σ_φ (size: N)")
        ax.plot(np.degrees(xx), basis(xx, [2, 4]) @ cA, color=BLUE_RAMP[5], lw=1.6, label=f"A weighted m = 0, 2, 4 (used): a0 {cA[0]:.1f}")
        ax.plot(np.degrees(xx), basis(xx, [1, 2, 3, 4]) @ cC, color=ACCENT, lw=1.6, label=f"C unweighted m = 0–4: a0 {cC[0]:.1f}")
        ax.axhline(cA[0], color=BLUE_RAMP[5], lw=0.8, ls="--")
        ax.axhline(cC[0], color=ACCENT, lw=0.8, ls="--")
        for b in (-27, 153):
            ax.axvline(b, color="k", lw=1.2, ls=(0, (6, 3)))
        ax.axvspan(90, 180, color="#e8e7e2", lw=0, zorder=0)
        ax.axvspan(-180, -90, color="#e8e7e2", lw=0, zorder=0)
        ax.set_title(f"σ_φ, R {lo:.1f}–{hi:.1f} kpc", loc="left")
        ax.legend(fontsize=7, loc="upper left")
        ax.set_xlim(-180, 180)
        ax.set_xticks([-180, -90, 0, 90, 180])
    for ax in axs[1]:
        ax.set_xlabel("Galactocentric azimuth φ (deg; 0 = far side, ±180 = near side)")
    for ax in axs[:, 0]:
        ax.set_ylabel(r"robust $\sigma_\phi$ (km/s)")
    fig.text(0.01, 0.003, "24 sectors per 0.5 kpc ring (≥ 15 stars; robust σ corrected for N). Dashed black: bar major axis (φ = −27° and 153°). "
             "Shaded: near side (x < 0). Horizontal dashed: the two m = 0 levels.", fontsize=8, color=INK_2)
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    savefig(fig, "gaia_dr4_lpv/mira_sigma_phi_and_sigma_R_against_azimuth_per_ring_m0_estimators")


if __name__ == "__main__":
    main()
