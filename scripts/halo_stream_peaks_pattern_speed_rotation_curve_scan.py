"""Which bar pattern speed puts the model's low-L_z inward streams (Iphicles ~ CR, Beret ~ OLR; Dillamore et al. 2025) on the Gaia DR4
peaks, and does the rotation curve matter? (user, 2026-12-09: "for the halo chevron, it doesn't match well, right? What pattern speed
does that give? And will switching to the rotation curve in Dillamore et al. 2025 help?")

Model: our Hunter+24 FINAL bar shape (phi_b 23.56, S 1.105, bar_frac 1.100; the fitted trial potential's non-axisymmetric part) on an
axisymmetric potential, slowing bar as Dillamore et al. (2025) (60 km/s/kpc, eta 0.003, length ~ Omega_0 / Omega_b(t)), ending at the
scanned Omega_b; their DFs (hot Exponential disc + DoublePowerLaw halo, equal mass). Axisymmetric potentials:
  hunter24        fixed + axisymmetrised baryons (v_c(R0) 229 km/s);
  hunter24_vc103  the same scaled to v_c x 1.03 (what the Mira <v_phi> m0 term preferred: v_c scale 1.02-1.03);
  dillamore_nfw   Dillamore et al. (2025) fit: Hunter+24 baryons + NFW with v_c(R0) = 233.1 km/s and M(<20 kpc) = 2.17e11 Msun. Our fixed.ini
                  merges Sgr A*, NSC, NSD and the Einasto halo in one Multipole, so the central components are replaced by a point mass
                  (the fixed potential's enclosed mass within 0.3 kpc), adequate at R > 4 kpc.
Method (Dillamore et al. 2025 Sect. 6, their calibration): exact planar resonant orbits of the axisymmetric potential at L_z = 250
(resonance_check_stream_peaks_gaia_dr4.track) give the CR and OLR tracks v_R(R | Omega_b, potential); the offset between the
antisymmetric-KDE peaks of a forward test-particle simulation and its own exact tracks, Delta_l(R) = peak_sim - track, is calibrated
on our Hunter+24 slowing-bar run (Omega_b 32.94; solar_neighbourhood_resonances_test_particles.py) and ASSUMED to carry over to other
Omega_b and rotation curves (as Dillamore et al. assume across their snapshots 30.2-35.3). The Sormani+22 run (35.04, its own
potential) gives a second calibration, a check of that assumption. Predicted peak = track + Delta; the Omega_b where the mean
(predicted - DR4) crosses zero, per stream (Iphicles at R <= 8.5 as Dillamore; Beret at all R), and the joint chi2 minimum.
(A backward-integration grid at z = 0 was tried first and REJECTED: at 32.94 it put Iphicles ~40 km/s and Beret ~10 km/s away from
the forward test particles.)
Usage: python halo_stream_peaks_pattern_speed_rotation_curve_scan.py [--omegas ...] [--variants ...]
Output: results/halo_stream_peaks_pattern_speed_rotation_curve_scan.{csv,txt}, figures/halo_stream_peaks_vs_pattern_speed_and_rotation_curve.png
"""
import argparse
import json
import time

import numpy as np
import pandas as pd
import agama
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import brentq

import steady_state_likelihood as ssl
import resonance_check_stream_peaks_gaia_dr4 as sp
import solar_neighbourhood_resonances_test_particles as tp
from common import RESULTS_DIR, set_style, savefig, INK, ACCENT, BLUE_RAMP

agama.setUnits(mass=1, length=1, velocity=1)
G = 4.300917e-6                                                     # kpc (km/s)^2 / Msun
R_C = 0.5 * (sp.R_EDGES[1:] + sp.R_EDGES[:-1])
VR = np.arange(-460, 460.01, 4.0)
LZ = np.arange(50, 451, 100.0)
DPHI = np.radians([-10.0, 0.0, 10.0])
DATA = {"iphicles": [-203.0, -191.0, -172.0, -160.0, -148.0, -117.0, -71.0, -79.0],
        "beret": [-326.0, -320.0, -307.0, -296.0, -285.0, -273.0, -260.0, -233.0]}   # DR4, plot_..._test_particles stream_peaks


def axi_potential(variant):
    F = ssl.family_files("mw")
    fixed = agama.Potential(str(ssl.galaxy_info("mw")["pot_dir"] / "fixed.ini"))
    bary = agama.Potential(file=str(F["baryon_axi"]))
    h24 = agama.Potential(fixed, bary)
    if variant == "hunter24":
        return h24
    if variant == "sormani22":
        import resonance_check_gaia_dr4 as rc
        return rc.axi(rc.MODELS["sormani22"])                       # Sormani+22 family, bar_frac 0: fixed + axisymmetrised baryons
    if variant == "hunter24_vc103":
        return agama.Potential(potential=h24, scale=[1.03 ** 2, 1.0])
    if variant == "dillamore_nfw":
        r = 0.3
        m_c = -fixed.force([r, 0, 0])[0] * r * r / G                  # central mass (Sgr A*, NSC, NSD + a little DM) within 0.3 kpc
        core = agama.Potential(type="Plummer", mass=m_c, scaleRadius=0.05)
        R0 = tp.R0
        vb2 = -R0 * agama.Potential(bary, core).force([R0, 0, 0])[0]
        mb20 = -agama.Potential(bary, core).force([20, 0, 0])[0] * 400 / G          # spherical-equivalent enclosed mass (planar force)

        def nfw(rho0, a):
            return agama.Potential(type="NFW", mass=4 * np.pi * rho0 * a ** 3, scaleRadius=a)

        def eqs(a):
            mfun = lambda r_: np.log(1 + r_ / a) - r_ / (r_ + a)
            m_needed_R0 = (233.1 ** 2 - vb2) * R0 / G
            rho0 = m_needed_R0 / (4 * np.pi * a ** 3 * mfun(R0))
            return 4 * np.pi * rho0 * a ** 3 * mfun(20.0) + mb20 - 2.17e11, rho0
        a = brentq(lambda a_: eqs(a_)[0], 1.0, 200.0)
        rho0 = eqs(a)[1]
        pot = agama.Potential(bary, core, nfw(rho0, a))
        print(f"dillamore_nfw: central mass {m_c:.3g} Msun; NFW a = {a:.2f} kpc, rho0 = {rho0:.3g} Msun/kpc^3; check v_c(R0) = "
              f"{np.sqrt(-R0 * pot.force([R0, 0, 0])[0]):.1f} km/s, M(<20) (planar-force estimate) = {-pot.force([20, 0, 0])[0] * 400 / G:.3g}",
              flush=True)
        return pot
    raise ValueError(variant)


def barred(variant, Om):
    axi = axi_potential(variant)
    base = tp.fit("hunter24")
    F = ssl.family_files("mw")
    diff = agama.Potential(agama.Potential(file=str(F["baryon_full"]), scale=[base["f"] * base["S"], base["S"]]),
                           agama.Potential(file=str(F["baryon_axi"]), scale=[-base["f"] * base["S"], base["S"]]))
    bar = agama.Potential(type="CylSpline", potential=diff, mmax=8, symmetry="triaxial", **ssl.NBODY_GRID)
    H = tp.history_tables(Om, "slowing")
    bar_t = agama.Potential(potential=bar, rotation=np.column_stack([H["ts"], H["alpha"]]),
                            scale=np.column_stack([H["ts"], H["beta"] * H["L"], H["L"]]))
    return axi, agama.Potential(axi, bar_t), H, base


def sim_offsets(k):
    """Delta_l(R) = (forward-sim peak) - (exact track of that sim's own potential and Omega_b), for model k ('hunter24' or 'sormani22')."""
    import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
    import resonance_check_gaia_dr4 as rc
    sim = np.load(tp.OUT / f"{k}_slowing.npz")
    rw = sim["rows"]
    Lz = rw[:, 0] * rw[:, 4]
    m = (sim["pop"] >= 1) & (Lz > 0) & (Lz < 500) & (np.abs(rw[:, 1]) < 15) & (np.abs(rw[:, 2]) < 2)
    pk = P.stream_peaks(rw[m, 0], rw[m, 3], pid=sim["pid"][m], nboot=50)
    pot = rc.axi(rc.MODELS[k])
    af = agama.ActionFinder(pot)
    Om = float(sim["fit_Omega"])
    tr = {l: sp.track(pot, af, tp.R0, Om, r, R_C) for l, r in (("iphicles", 0.0), ("beret", 0.5))}
    return {l: np.array(pk[l]) - tr[l] for l in tr}, pk


def predicted(variant, Om, delta):
    pot = axi_potential(variant)
    af = agama.ActionFinder(pot)
    return {l: sp.track(pot, af, tp.R0, Om, r, R_C) + delta[l] for l, r in (("iphicles", 0.0), ("beret", 0.5))}, \
        float(np.sqrt(-tp.R0 * pot.force([tp.R0, 0, 0])[0]))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--omegas", type=float, nargs="+", default=list(np.arange(24, 40.01, 0.5)))
    ap.add_argument("--variants", nargs="+", default=["hunter24", "hunter24_vc103", "dillamore_nfw", "sormani22"])
    ap.add_argument("--replot", action="store_true", help="re-draw the figure from the saved CSV")
    a = ap.parse_args()
    if a.replot:
        plot(pd.read_csv(RESULTS_DIR / "halo_stream_peaks_pattern_speed_rotation_curve_scan.csv"))
        return
    prof = json.load(open(RESULTS_DIR / "solar_neighbourhood_resonance_feature_profiles.json"))["data"]["stream_peaks"]
    dat = {l: np.array(prof[l]) for l in ("iphicles", "beret")}
    err = {l: np.array(prof[f"{l}_err"]) for l in ("iphicles", "beret")}
    use = {"iphicles": R_C <= 8.5, "beret": np.ones(len(R_C), bool)}
    rows, lines = [], []
    for cal in ("hunter24", "sormani22"):
        delta, pk = sim_offsets(cal)
        lines.append(f"calibration on the {cal} slowing-bar run: Delta_CR(R) {np.round(delta['iphicles'], 0).tolist()}, "
                     f"Delta_OLR(R) {np.round(delta['beret'], 0).tolist()} km/s (R {R_C.tolist()})")
        for v in a.variants:
            for Om in a.omegas:
                pr, vc0 = predicted(v, Om, delta)
                row = dict(calibration=cal, variant=v, vc_R0=vc0, Omega=Om)
                chi2 = 0.0
                for l in pr:
                    d = (pr[l] - dat[l])[use[l]]
                    row[f"mean_model_minus_data_{l}"] = float(np.nanmean(d))
                    chi2 += float(np.sum(d ** 2 / (err[l][use[l]] ** 2 + 10.0 ** 2)))     # + 10 km/s model width (Dillamore: < 20); NaN if a track is missing
                row["chi2"] = chi2
                rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(RESULTS_DIR / "halo_stream_peaks_pattern_speed_rotation_curve_scan.csv", index=False)
    for (cal, v), d in df.groupby(["calibration", "variant"], sort=False):
        d = d.sort_values("Omega")
        out = []
        for l in ("iphicles", "beret"):
            y, x = d[f"mean_model_minus_data_{l}"].values, d.Omega.values
            sgn = np.flatnonzero(np.isfinite(y[:-1]) & np.isfinite(y[1:]) & (np.sign(y[:-1]) != np.sign(y[1:])))
            out.append(np.round([x[j] - y[j] * (x[j + 1] - x[j]) / (y[j + 1] - y[j]) for j in sgn], 2).tolist())
        best = d.Omega.values[np.nanargmin(d.chi2.values)]
        lines.append(f"{cal}-calibrated, {v} (v_c(R0) {d.vc_R0.iloc[0]:.1f}): zero offset at Omega_b: CR stream {out[0]}, OLR stream {out[1]}; "
                     f"joint chi2 minimum at {best:.1f} (chi2 {d.chi2.min():.1f})")
    with open(RESULTS_DIR / "halo_stream_peaks_pattern_speed_rotation_curve_scan.txt", "w") as fo:
        fo.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    plot(df)


def plot(df):
    import matplotlib.pyplot as plt
    set_style()
    oms = tp.omega_interval("hunter24_vcfit")                         # our measurement (adopted model), 16 / 50 / 84 %
    fig, ax = plt.subplots(1, 3, figsize=(19, 5.4), layout="constrained")
    cols = {"hunter24": BLUE_RAMP[5], "hunter24_vc103": BLUE_RAMP[3], "dillamore_nfw": ACCENT}
    cols["sormani22"] = "#2a9d5c"
    labs = {"sormani22": "Sormani+22 ($v_c$ 239)", "hunter24": "Hunter+24 ($v_c$ 229)", "hunter24_vc103": "Hunter+24 × 1.03 ($v_c$ 236)", "dillamore_nfw": "Dillamore+25 NFW fit ($v_c$ 233)"}
    for a_, col, ttl in zip(ax, ("mean_model_minus_data_iphicles", "mean_model_minus_data_beret", "chi2"),
                            ("CR stream (Iphicles), R ≤ 8.5 kpc", "OLR stream (Beret)", "both streams")):
        for (cal, v), d in df.groupby(["calibration", "variant"], sort=False):
            d = d.sort_values("Omega")
            a_.plot(d.Omega, d[col], "-" if cal == "hunter24" else "--", color=cols[v], lw=2 if cal == "hunter24" else 1.3,
                    label=f"{labs[v]}, {'H24' if cal == 'hunter24' else 'S22'}-sim offsets")
        if col != "chi2":
            a_.axhline(0, color=INK, lw=1)
        a_.axvspan(oms[0], oms[2], color="0.5", alpha=0.18, lw=0)
        a_.axvline(oms[1], color="0.4", ls=":", lw=1.4)
        a_.set(xlabel=r"$\Omega_b$ [km s$^{-1}$ kpc$^{-1}$]", title=ttl,
               ylabel=(r"mean predicted − DR4 peak $v_R$ [km s$^{-1}$]" if col != "chi2" else r"$\chi^2$ (13 peaks)"))
    ax[2].set_yscale("log")
    ax[0].legend(fontsize=9)
    from matplotlib.patches import Patch
    ax[1].legend(handles=[Patch(color="0.5", alpha=0.35, label=f"our measurement (adopted model):\n$\\Omega_b$ = {oms[1]:.1f}, 16–84% {oms[0]:.1f}–{oms[2]:.1f}")],
                 fontsize=10, loc="upper left")
    savefig(fig, "halo_stream_peaks_vs_pattern_speed_and_rotation_curve")


if __name__ == "__main__":
    main()
