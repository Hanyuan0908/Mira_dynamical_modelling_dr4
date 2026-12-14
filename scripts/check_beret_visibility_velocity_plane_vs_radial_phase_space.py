"""Where is the Beret in DR4's v_R - L_z/R0 plane, and why is it so faint there when it is clear in the R - v_R plane?

Asked by the user (2026-12-14): "And where is Beret in this vR-vphi? Why we can't see it here?"
Samples (resonance_check_gaia_dr4.py; DR4 RV, (plx - bias)/sigma > 10, RUWE < 1.4, |phi - phi_sun| < 15 deg, |z| < 2):
  'halo' (the v_R - v_phi panels): |R - R0| < 1 kpc, all L_z, binned 10 x 10 km/s in (v_R, L_z/R0);
  'fig6' (the R - v_R panel): 0 < L_z < 500 kpc km/s, all R.
Numbers: counts n(v_R) and mirror n(-v_R) in feature boxes with the binomial p of the excess (both summed over the box and per pixel);
the significant pixels kept by the paper figure's excess() (p < 0.01, islands >= 4 px); the R-dependence of the Beret's v_R in the Fig. 6
sample (KDE peak per 0.5 kpc R bin, as stream_peaks) and how much it smears the feature over |R - R0| < 1.
Run: python check_beret_visibility_velocity_plane_vs_radial_phase_space.py -> results/beret_visibility_velocity_plane_vs_radial_phase_space.json
"""
import json

import numpy as np
from scipy.stats import binom

import dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models as D
import plot_paper_dillamore_style_resonances_dr4_vs_best_model as F
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
import solar_neighbourhood_resonances_test_particles as tp
from common import RESULTS_DIR

FEAT = {"Beret": ((-330, -240), (0, 70)), "Iphicles": ((-200, -40), (0, 100)), "Hercules": ((20, 200), (120, 230)),
        "Hat": ((0, 150), (270, 340))}


def main():
    C = np.load(P.CACHE)
    n = C["dill_n"].astype(float)
    xc, yc = 0.5 * (D.VB[0][1:] + D.VB[0][:-1]), 0.5 * (D.VB[1][1:] + D.VB[1][:-1])
    d = D.maps_from(n)
    ex = F.excess(n)
    out = dict(n_halo_sample=int(n.sum()), features={})
    print(f"v_R - L_z/R0 sample (|R - R0| < 1): {int(n.sum()):,} stars; total significant excess {ex.sum():.0f}")
    for nm, (vr, lz) in FEAT.items():
        box = ((xc >= vr[0]) & (xc < vr[1]))[:, None] & ((yc >= lz[0]) & (yc < lz[1]))[None, :]
        a, b = n[box].sum(), n[::-1][box].sum()
        p = float(binom.sf(a - 1, a + b, 0.5))
        npx = int(box.sum())
        sig_px = int(((d["p"] < F.P_SIG) & box).sum())
        kept = int(((ex > 0) & box).sum())
        r = dict(vR=vr, Lz_over_R0=lz, n=int(a), n_mirror=int(b), excess=int(a - b), frac_excess=float((a - b) / max(a, 1)), p_box=p,
                 pixels=npx, mean_n_per_pixel=float(a / npx), pixels_p_lt_0p01=sig_px, pixels_kept_in_contours=kept,
                 share_of_all_contoured_excess=float(ex[box].sum() / ex.sum()))
        out["features"][nm] = r
        print(f"{nm:9s} box v_R {vr}, L_z/R0 {lz}: n {a:6.0f} vs mirror {b:6.0f} (excess {a - b:+5.0f}, {100 * (a - b) / max(a, 1):4.1f}%, "
              f"p {p:.1e}); {a / npx:6.1f} stars/pixel over {npx} px; pixels p < 0.01: {sig_px}; kept in contours: {kept}; "
              f"share of contoured excess {100 * r['share_of_all_contoured_excess']:.1f}%")
    # the Fig. 6 sample: the Beret's v_R vs R, and what |R - R0| < 1 does to it
    R6, v6 = C["f6_R"].astype(float), C["f6_vR"].astype(float)
    pk = P.stream_peaks(R6, v6, nboot=0)
    Rc, be = np.array(pk["R"]), np.array(pk["beret"], float)
    near = np.abs(Rc - tp.R0) < 1
    ok = near & np.isfinite(be)
    slope = float(np.polyfit(Rc[ok], be[ok], 1)[0])
    out["fig6"] = dict(n_fig6=int(len(R6)), R=Rc.tolist(), beret_peak_vR=be.tolist(), slope_km_s_per_kpc_within_1kpc=slope,
                       vR_range_within_1kpc=[float(np.nanmin(be[ok])), float(np.nanmax(be[ok]))])
    print(f"Fig. 6 sample: {len(R6):,} stars; Beret peak v_R by R: " + ", ".join(f"{r:.2f}: {v:.0f}" for r, v in zip(Rc, be) if np.isfinite(v)))
    print(f"  within |R - R0| < 1: v_R {np.nanmin(be[ok]):.0f} to {np.nanmax(be[ok]):.0f} ({slope:+.1f} km/s per kpc)")
    m1 = np.abs(R6 - tp.R0) < 1
    for lo, hi in ((-320, -250),):
        a, b = int(((v6 >= lo) & (v6 < hi) & m1).sum()), int(((v6 > -hi) & (v6 <= -lo) & m1).sum())
        print(f"  Fig. 6 stars at |R - R0| < 1, v_R {lo}..{hi}: {a} vs mirror {b} (p {binom.sf(a - 1, a + b, 0.5):.1e})")
        out["fig6"]["within_1kpc_box"] = dict(vR=[lo, hi], n=a, n_mirror=b, p=float(binom.sf(a - 1, a + b, 0.5)))
    json.dump(out, open(RESULTS_DIR / "beret_visibility_velocity_plane_vs_radial_phase_space.json", "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
