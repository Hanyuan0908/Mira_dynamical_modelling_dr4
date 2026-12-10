"""Can ANY single bar pattern speed reproduce the local v_R asymmetry of Gaia DR4? (user, 2026-12-09: "Is it possible to explain all
these vR asymmetric signatures with one pattern speed or one model? If not, what do we need? Spiral arms with what pattern speed?")

Scan of Omega_b with the Hunter+24 FINAL bar shape (phi_b 23.56, S 1.105, bar_frac 1.100), constant bar (2 Gyr growth + 4 steady) and
slowing bar (Dillamore et al. 2024 eq. C3 from 60, eta 0.003, ending at Omega_b), with backward integration at the Sun (Dehnen 2000;
cold Chiba et al. disc DF, 3 km/s grid, 2 x 2 sub-pixels; solar_neighbourhood_resonances_test_particles.py). For each Omega_b: the
fractional v_R asymmetry A(v_phi) = [n(v_R > 0) - n(v_R < 0)] / n over |v_R| < 150, against DR4 within 300 pc (1,783,658 stars):
  A_Hercules = A over v_phi 140-210 (DR4 outward), A_Sirius/Horn = A over 240-265 (DR4 inward), and the Pearson correlation of the
  smoothed profiles over v_phi 130-300.
Usage: python bar_pattern_speed_scan_local_vR_asymmetry.py   -> results/bar_pattern_speed_scan_local_vR_asymmetry.{csv,txt},
       figures/bar_pattern_speed_scan_local_vR_asymmetry_hunter24_vs_gaia_dr4.png
"""
import time

import numpy as np
import pandas as pd
import agama
from scipy.ndimage import gaussian_filter

import solar_neighbourhood_resonances_test_particles as tp
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
import steady_state_likelihood as ssl
from common import RESULTS_DIR, set_style, savefig, INK, BLUE_RAMP, ACCENT

OMEGAS = [26, 28, 30, 32, 33, 34, 36, 38, 40, 42, 45]
VR_G, VP_G = np.arange(-150, 150.01, 3.0), np.arange(100, 350.01, 3.0)


def f_at_sun(k, history, Om):
    base = tp.fit.__wrapped__(k) if hasattr(tp.fit, "__wrapped__") else ORIG_FIT(k)
    tp.fit = lambda kk: dict(base, Omega=float(Om))
    axi, bar, pot, H, b = tp.potentials(k, history)
    cold = tp.dfs(axi)["cold"]
    af = agama.ActionFinder(axi)
    VR, VP = np.meshgrid(VR_G, VP_G, indexing="ij")
    off = np.array([-0.75, 0.75])
    oR, oP = np.meshgrid(off, off, indexing="ij")
    vR = (VR.ravel()[:, None] + oR.ravel()[None, :]).ravel()
    vP = (VP.ravel()[:, None] + oP.ravel()[None, :]).ravel()
    psi = -np.radians(b["phi_b"])
    c, s = np.cos(psi), np.sin(psi)
    n = len(vR)
    ic = np.column_stack([np.full(n, tp.R0 * c), np.full(n, tp.R0 * s), np.zeros(n), vR * c - vP * s, vR * s + vP * c, np.zeros(n)])
    o = agama.orbit(potential=pot, ic=ic, timestart=H["tf"], time=-H["tf"], trajsize=2, accuracy=tp.ACC, **ssl.ORBIT_KW)
    end = np.stack([x[-1] for x in o[:, 1]])
    return cold(af(end, actions=True)).reshape(-1, 4).mean(1).reshape(VR.shape)


def profile(n):
    A = P.frac_asym_profile(n)
    tot = n.sum(0)
    return np.where(tot > 0.02 * tot.max(), gaussian_filter(np.nan_to_num(A), 1), np.nan)


def box(A, lo, hi):
    m = (VP_G > lo) & (VP_G < hi) & np.isfinite(A)
    return float(np.mean(A[m]))


ORIG_FIT = tp.fit


def main():
    C = np.load(P.CACHE)
    e = (np.append(VR_G - 1.5, VR_G[-1] + 1.5), np.append(VP_G - 1.5, VP_G[-1] + 1.5))
    Ad = profile(np.histogram2d(C["loc_vR"], C["loc_vphi"], bins=e)[0])
    rows, prof = [], {}
    win = (VP_G > 130) & (VP_G < 300)
    rows.append(dict(model="Gaia DR4", history="", Omega=np.nan, A_hercules=box(Ad, 140, 210), A_sirius_horn=box(Ad, 240, 265), corr=1.0))
    for h in ("constant", "slowing"):
        for Om in OMEGAS:
            t0 = time.time()
            Am = profile(f_at_sun("hunter24", h, Om))
            prof[(h, Om)] = Am
            ok = win & np.isfinite(Am) & np.isfinite(Ad)
            r = float(np.corrcoef(Am[ok], Ad[ok])[0, 1])
            rows.append(dict(model="Hunter+24 final bar shape", history=h, Omega=Om, A_hercules=box(Am, 140, 210),
                             A_sirius_horn=box(Am, 240, 265), corr=r))
            print(f"{h:8s} Omega {Om:4.0f}: A_Hercules {rows[-1]['A_hercules']:+.3f}, A_Sirius/Horn {rows[-1]['A_sirius_horn']:+.3f}, "
                  f"correlation with DR4 {r:+.2f} ({time.time() - t0:.0f} s)", flush=True)
    tp.fit = ORIG_FIT
    df = pd.DataFrame(rows)
    df.to_csv(RESULTS_DIR / "bar_pattern_speed_scan_local_vR_asymmetry.csv", index=False)
    with open(RESULTS_DIR / "bar_pattern_speed_scan_local_vR_asymmetry.txt", "w") as fo:
        fo.write(df.to_string(index=False, float_format=lambda v: f"{v:+.3f}") + "\n")
    print(df.to_string(index=False, float_format=lambda v: f"{v:+.3f}"))
    np.savez(RESULTS_DIR / "bar_pattern_speed_scan_local_vR_asymmetry_profiles.npz", vphi=VP_G, data=Ad,
             **{f"{h}_{Om}": v for (h, Om), v in prof.items()})
    plot(df, Ad, prof)


def plot(df, Ad, prof):
    import matplotlib.pyplot as plt
    set_style()
    fig, ax = plt.subplots(1, 3, figsize=(18, 5.4), layout="constrained")
    for a, h in zip(ax[:2], ("constant", "slowing")):
        a.plot(VP_G, Ad, color=INK, lw=2.6, label="Gaia DR4 (300 pc)")
        for Om, col in zip((28, 32, 36, 40, 45), BLUE_RAMP[2:7]):
            a.plot(VP_G, prof[(h, Om)], color=col, lw=1.6, label=f"$\\Omega_b$ = {Om}")
        a.axhline(0, color="0.5", lw=0.8)
        a.axvspan(140, 210, color=ACCENT, alpha=0.08, lw=0)
        a.axvspan(240, 265, color=BLUE_RAMP[4], alpha=0.12, lw=0)
        a.set(xlabel=r"$v_\phi$ [km s$^{-1}$]", ylabel=r"$[n(v_R>0) - n(v_R<0)] / n$", xlim=(100, 340), ylim=(-0.6, 0.8),
              title=f"Hunter+24 bar, {'constant' if h == 'constant' else 'slowing (η = 0.003)'}; shaded: Hercules, Sirius/Horn")
        a.legend(fontsize=10, loc="upper right")
    for h, ls in (("constant", "o-"), ("slowing", "s--")):
        d = df[df.history == h]
        ax[2].plot(d.Omega, d.A_hercules, ls, color=ACCENT, label=f"Hercules ({h})")
        ax[2].plot(d.Omega, d.A_sirius_horn, ls, color=BLUE_RAMP[5], label=f"Sirius/Horn ({h})")
    d0 = df[df.model == "Gaia DR4"].iloc[0]
    ax[2].axhline(d0.A_hercules, color=ACCENT, lw=2.4, alpha=0.5, label="DR4 Hercules")
    ax[2].axhline(d0.A_sirius_horn, color=BLUE_RAMP[5], lw=2.4, alpha=0.5, label="DR4 Sirius/Horn")
    ax[2].axhline(0, color="0.5", lw=0.8)
    oms = tp.omega_interval("hunter24")                               # the measurement for this bar (Hunter+24 final fit), 16 / 50 / 84 %
    ax[2].axvspan(oms[0], oms[2], color="0.5", alpha=0.18, lw=0, label=f"measured $\\Omega_b$ 16–84% ({oms[0]:.1f}–{oms[2]:.1f})")
    ax[2].axvline(oms[1], color="0.4", ls=":", lw=1.4)
    ax[2].set(xlabel=r"$\Omega_b$ [km s$^{-1}$ kpc$^{-1}$]", ylabel="mean asymmetry in the range", title="bar-only scan",
              ylim=(-0.36, 0.62))
    ax[2].legend(fontsize=9, ncol=2, loc="upper left")
    savefig(fig, "bar_pattern_speed_scan_local_vR_asymmetry_hunter24_vs_gaia_dr4")


if __name__ == "__main__":
    import sys
    if "--replot" in sys.argv:
        z = np.load(RESULTS_DIR / "bar_pattern_speed_scan_local_vR_asymmetry_profiles.npz")
        prof = {(k.split("_")[0], int(k.split("_")[1])): z[k] for k in z.files if k.startswith(("constant_", "slowing_"))}
        plot(pd.read_csv(RESULTS_DIR / "bar_pattern_speed_scan_local_vR_asymmetry.csv"), z["data"], prof)
    else:
        main()
