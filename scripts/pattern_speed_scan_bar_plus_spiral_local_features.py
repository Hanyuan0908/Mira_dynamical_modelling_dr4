"""Are the bar's CR and OLR features too high in v_phi in the adopted bar + spiral model, and would a different pattern speed put them in
place? (user, 2026-12-10: "The pattern still doesn't agree well, right? It seems CR is too high up in vphi, and so does the bar OLR")

Measured at the Sun (300 pc; backward integration, cold disc sigma_R 40; same code as local_velocity_plane_bar_plus_spiral_vs_dr4.model_f):
the local fractional asymmetry A(v_phi) = [n(v_R > 0) - n(v_R < 0)] / n, and its features in 140 < v_phi < 300: sign changes, maxima
(A > 0.05), minima (A < -0.05). DR4 (300 pc): sign changes 210, 223, 237, 268, 279; maxima 169, 196, 229, 271; minima 217, 250.
Scan: Omega_b = 32.91 (adopted), 34, 35, 36, 37, everything else of the adopted model fixed (bar shape, v_c, slowing history eta 0.003
from 60 km/s/kpc, so the bar age changes with Omega_b as in bar_pattern_speed_scan_local_vR_asymmetry.py); bar only, and bar + the m = 2
spiral of solution #69 (10.1 km/s/kpc, contrast 0.144, arm 12 deg ahead, pitch 14.1 deg; its phase defined relative to the Sun today).
Usage: python pattern_speed_scan_bar_plus_spiral_local_features.py
Output: figures/pattern_speed_scan_bar_plus_spiral_local_vR_asymmetry_features_vs_gaia_dr4.png,
        results/pattern_speed_scan_bar_plus_spiral_local_features.json
"""
import json

import numpy as np
import agama

import solar_neighbourhood_resonances_test_particles as tp
import spiral_arm_parameter_search_with_adopted_bar as SS
import spiral_arms_with_final_bar_local_and_disc_vR as S
import local_velocity_plane_bar_plus_spiral_vs_dr4 as LV
from common import RESULTS_DIR, set_style, savefig, INK, BLUE_RAMP

KEY = "hunter24_vcfit"
OMEGAS = [32.91, 34.0, 35.0, 36.0, 37.0]
THETA = {"bar only": [0, 0, 0, 10, 20, 0, 0, 10], "bar + spiral #69": [10.126, 0.144, 12.069, 14.085, 20, 0, 0, 10]}
VP = S.VP_G
ORIG_FIT = tp.fit


def features(A):
    ok = np.isfinite(A) & (VP > 140) & (VP < 300)
    x, y = VP[ok], A[ok]
    zc = [float(x[i] - y[i] * (x[i + 1] - x[i]) / (y[i + 1] - y[i])) for i in range(len(y) - 1) if np.sign(y[i]) != np.sign(y[i + 1])]
    mx = [(float(x[i]), float(y[i])) for i in range(1, len(y) - 1) if y[i] > y[i - 1] and y[i] > y[i + 1] and y[i] > 0.05]
    mn = [(float(x[i]), float(y[i])) for i in range(1, len(y) - 1) if y[i] < y[i - 1] and y[i] < y[i + 1] and y[i] < -0.05]
    return dict(sign_changes=zc, maxima=mx, minima=mn)


def ctx_for(Om):
    base = ORIG_FIT(KEY)
    tp.fit = lambda k: dict(base, Omega=float(Om)) if k == KEY else ORIG_FIT(k)
    axi, bar, pot, H, b = tp.potentials(KEY, "slowing")
    return dict(axi=axi, pot_bar=pot, H=H, b=b, af=agama.ActionFinder(axi), dfs={s: SS.cold_df(axi, s) for s in SS.SIGMAS})


def main():
    import matplotlib.pyplot as plt
    set_style()
    Ad = S.local_profile_data()
    out = dict(DR4=features(Ad), models={})
    prof = {}
    for Om in OMEGAS:
        ctx = ctx_for(Om)
        for lab, th in THETA.items():
            A = S.prof(LV.model_f(np.array(th, float), ctx))
            prof[(lab, Om)] = A
            out["models"][f"{lab} @ {Om:g}"] = dict(Omega=Om, t_f=float(ctx["H"]["tf"]), **features(A))
            f = out["models"][f"{lab} @ {Om:g}"]
            print(f"{lab:18s} Omega_b {Om:5.2f} (t_f {ctx['H']['tf']:.2f}): sign changes {np.round(f['sign_changes'], 0).tolist()} | maxima "
                  f"{[int(a) for a, _ in f['maxima']]} | minima {[(int(a), round(b, 2)) for a, b in f['minima']]}", flush=True)
    tp.fit = ORIG_FIT
    json.dump(out, open(RESULTS_DIR / "pattern_speed_scan_bar_plus_spiral_local_features.json", "w"), indent=1)
    np.savez(RESULTS_DIR / "pattern_speed_scan_bar_plus_spiral_local_profiles.npz", vphi=VP, dr4=Ad,
             **{f"{lab.replace(' ', '_').replace('#', '')}_{Om:g}": v for (lab, Om), v in prof.items()})
    fig, ax = plt.subplots(1, 2, figsize=(19, 5.8), layout="constrained", sharey=True)
    cols = dict(zip(OMEGAS, BLUE_RAMP[2:7]))
    d = out["DR4"]
    for a, lab in zip(ax, THETA):
        a.plot(VP, Ad, color=INK, lw=2.8, label="Gaia DR4 (300 pc)")
        for Om in OMEGAS:
            a.plot(VP, prof[(lab, Om)], color=cols[Om], lw=1.8, label=f"$\\Omega_b$ = {Om:g}" + (" (adopted)" if Om == 32.91 else ""))
        for v in d["sign_changes"]:
            a.axvline(v, color="0.6", lw=0.8, ls=":")
        a.axhline(0, color="0.5", lw=0.8)
        a.set(xlabel=r"$v_\phi$ [km s$^{-1}$]", xlim=(130, 310), ylim=(-1.0, 0.8),
              title=f"adopted model, {lab}; dotted: DR4 sign changes ({', '.join(str(int(round(v))) for v in d['sign_changes'])})")
        a.legend(fontsize=9.5, loc="lower left", ncol=2)
    ax[0].set_ylabel(r"$[n(v_R>0) - n(v_R<0)] / n$")
    fig.suptitle(r"Local $v_R$ asymmetry at the Sun vs pattern speed (bar shape, $v_c$ and slowing history otherwise as adopted); cold disc, "
                 "backward integration", fontsize=13)
    savefig(fig, "pattern_speed_scan_bar_plus_spiral_local_vR_asymmetry_features_vs_gaia_dr4")


if __name__ == "__main__":
    main()
