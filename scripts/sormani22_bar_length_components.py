"""Why does the published Sormani+22 bar have A2/A0 < 0.2 by R ~ 3.6 kpc when its long bar is ~5 kpc? (user, 2026-12-04)

Sormani+22 (AGAMA example_mw_bar_potential.py, the analytic fit to the Portail+17 M2M model) builds the baryons from
separate analytic densities: an X-shaped bar, long bar 1, long bar 2, a disc with an inner cut-off, and a central mass
concentration (CMC). Our trial family uses them merged into one CylSpline (build_sormani22_potential.py), and
plot_library_density_best_fit_dr4.py measured A2/A0 of that total. Here each component is evaluated from the analytic
formulae (no CylSpline), Sigma = int rho dz over |z| < 3 kpc, and compared:
  - azimuthally averaged Sigma(R) of each component;
  - Sigma along the bar major axis (y = 0) and minor axis (x = 0), bar only and total;
  - A2/A0 of the bar only and of the total, with R_half (A2 at half its peak, beyond the peak);
  - where the bar ends in the density itself: the radius beyond which the bar's own surface density along the major axis
    falls below 10% (and 50%) of the disc's at the same radius, and where the total's major/minor contrast falls to 1.1.
Usage: python sormani22_bar_length_components.py
Output: figures/sormani22_bar_length_by_component.png, results/sormani22_bar_length_by_component.json
"""
import importlib.util
import json
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from common import RESULTS_DIR, set_style, savefig, INK, INK_2, ACCENT, BLUE_RAMP

SRC = Path.home() / "Desktop/PhD_projects/oCen_bar/agama_potentials/example_mw_bar_potential.py"
ZMAX = 3.0
spec = importlib.util.spec_from_file_location("s22", SRC)
s22 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s22)


def components():
    """The analytic densities, built with the example's own builders and its parameters (copied verbatim from it)."""
    params = np.array(
        [3.16273226e+09, 4.90209137e-01, 3.92017253e-01, 2.29482096e-01, 1.99110223e+00, 2.23179266e+00, 8.73227940e-01,
         4.36983774e+00, 6.25670015e-01, 1.34152138e+00, 1.94025114e+00, 7.50504078e-01, 4.68875471e-01] +
        [4.95381575e+08, 5.36363324e+00, 9.58522229e-01, 6.10542494e-01, 9.69645220e-01, 3.05125124e+00, 3.19043585e+00,
         5.58255674e-01, 1.67310332e+01, 3.19575493e+00] +
        [1.74304936e+13, 4.77961423e-01, 2.66853061e-01, 2.51516920e-01, 1.87882599e+00, 9.80136710e-01, 2.20415408e+00,
         7.60708626e+00, -2.72907665e+01, 1.62966434e+00])
    xb = s22.makeXBar(densityNorm=params[0], x0=params[1], y0=params[2], z0=params[3], cpar=params[4], cperp=params[5],
                      m=params[6], outerCutoffRadius=params[7], alpha=params[8], c=params[9], n=params[10],
                      xc=params[11], yc=params[12])
    lb = []
    for i in (13, 23):
        lb.append(s22.makeLongBar(densityNorm=params[i], x0=params[i + 1], y0=params[i + 2], scaleHeight=params[i + 3],
                                  cperp=params[i + 4], cpar=params[i + 5], outerCutoffRadius=params[i + 6],
                                  innerCutoffRadius=params[i + 7], outerCutoffStrength=params[i + 8],
                                  innerCutoffStrength=params[i + 9]))
    pd_ = [1.03063359e+09, 4.75409497e+00, 4.68804907e+00, 1.51100601e-01, 1.53608780e+00, 7.15915848e-01]
    disk = s22.makeDisk(surfaceDensity=pd_[0], scaleRadius=pd_[1], innerCutoffRadius=pd_[2], scaleHeight=pd_[3],
                        sersicIndex=pd_[4], verticalSersicIndex=pd_[5])
    cmc = s22.makeCMC(0.2e10, 0.25, 0.05, 0.5)
    return {"X-shaped bar": xb, "long bar 1": lb[0], "long bar 2": lb[1], "disc": disk, "CMC": cmc}


def sigma(f, x, y):
    z = 0.01 * np.sinh(np.linspace(-np.arcsinh(ZMAX / 0.01), np.arcsinh(ZMAX / 0.01), 241))
    pts = np.column_stack([np.repeat(x, len(z)), np.repeat(y, len(z)), np.tile(z, len(x))])
    return np.trapezoid(f(pts).reshape(len(x), len(z)), z, axis=1)


def r_half(R, a2):
    """R where A2 falls to half its peak (peak searched in 0.5-6 kpc); NaN if it never does inside the grid (a pure bar
    keeps A2/A0 high until its density vanishes, so the ratio alone does not end it)."""
    ip = np.nanargmax(np.where((R > 0.5) & (R < 6), a2, np.nan))
    below = np.flatnonzero(a2[ip:] < 0.5 * a2[ip])
    if not len(below):
        return np.nan, float(R[ip]), float(a2[ip])
    j = ip + below[0]
    return float(R[j - 1] + (a2[j - 1] - 0.5 * a2[ip]) / (a2[j - 1] - a2[j]) * (R[j] - R[j - 1])), float(R[ip]), float(a2[ip])


def first_below(R, v, thr, rmin=2.0):
    j = np.flatnonzero((R > rmin) & (v < thr))
    return float(R[j[0]]) if len(j) else np.nan


def main():
    C = components()
    R = np.arange(0.1, 8.001, 0.05)
    ph = np.linspace(0, 2 * np.pi, 72, endpoint=False)
    RR, PP = np.meshgrid(R, ph, indexing="ij")
    X, Y = (RR * np.cos(PP)).ravel(), (RR * np.sin(PP)).ravel()
    S = {k: sigma(f, X, Y).reshape(RR.shape) for k, f in C.items()}
    bar = S["X-shaped bar"] + S["long bar 1"] + S["long bar 2"]
    tot = bar + S["disc"] + S["CMC"]

    def a2(sig):
        return np.hypot((sig * np.cos(2 * PP)).sum(1), (sig * np.sin(2 * PP)).sum(1)) / sig.sum(1)

    a2_bar, a2_tot = a2(bar), a2(tot)
    maj = {k: sigma(f, R, np.zeros_like(R)) for k, f in C.items()}
    mnr = {k: sigma(f, np.zeros_like(R), R) for k, f in C.items()}
    bar_maj = maj["X-shaped bar"] + maj["long bar 1"] + maj["long bar 2"]
    bar_mnr = mnr["X-shaped bar"] + mnr["long bar 1"] + mnr["long bar 2"]
    tot_maj, tot_mnr = bar_maj + maj["disc"] + maj["CMC"], bar_mnr + mnr["disc"] + mnr["CMC"]
    res = {}
    for lab, a in (("bar only (X-bar + long bars)", a2_bar), ("total (bar + disc + CMC)", a2_tot)):
        rh, rp, pk = r_half(R, a)
        res[lab] = dict(A2_peak=pk, R_peak=rp, R_half=rh, R_where_A2_below_0p2=first_below(R, a, 0.2))
    res["bar end in the density"] = dict(
        R_bar_major_below_10pct_of_disc=first_below(R, bar_maj / maj["disc"], 0.10),
        R_bar_major_below_50pct_of_disc=first_below(R, bar_maj / maj["disc"], 0.50),
        R_total_major_over_minor_below_1p1=first_below(R, tot_maj / tot_mnr, 1.1),
        R_total_major_over_minor_below_1p25=first_below(R, tot_maj / tot_mnr, 1.25))
    res["azimuthal mean Sigma [Msun/pc^2] at R"] = {f"{r:g}": {k: float(S[k][np.argmin(abs(R - r))].mean() / 1e6) for k in S}
                                                   for r in (2, 3, 3.5, 4, 4.5, 5, 6)}
    res["major-axis Sigma [Msun/pc^2] at x"] = {f"{r:g}": dict(bar=float(bar_maj[np.argmin(abs(R - r))] / 1e6),
                                                              disc=float(maj["disc"][np.argmin(abs(R - r))] / 1e6),
                                                              total_major_over_minor=float((tot_maj / tot_mnr)[np.argmin(abs(R - r))]))
                                               for r in (2, 3, 3.5, 4, 4.5, 5, 5.5, 6)}
    for k, v in res.items():
        print(k, json.dumps(v, indent=None)[:600])
    json.dump(res, open(RESULTS_DIR / "sormani22_bar_length_by_component.json", "w"), indent=1)

    set_style()
    fig, ax = plt.subplots(1, 3, figsize=(17, 5.2), layout="constrained")
    cols = {"X-shaped bar": BLUE_RAMP[6], "long bar 1": BLUE_RAMP[4], "long bar 2": BLUE_RAMP[2], "disc": ACCENT, "CMC": INK_2}
    a = ax[0]
    for k in S:
        a.plot(R, S[k].mean(1) / 1e6, color=cols[k], lw=1.8, label=k)
    a.plot(R, tot.mean(1) / 1e6, color=INK, lw=2.2, label="total")
    a.set(yscale="log", ylim=(1, 3e4), xlim=(0, 8), xlabel="R [kpc]", ylabel="⟨Σ⟩_φ [M$_\\odot$ pc$^{-2}$], |z| < 3 kpc",
          title="Sormani+22 components, azimuthal mean")
    a.legend(frameon=False, fontsize=8)
    a = ax[1]
    for key, ls in (("R_bar_major_below_50pct_of_disc", ":"), ("R_total_major_over_minor_below_1p25", "-.")):
        a.axvline(res["bar end in the density"][key], color=INK_2, ls=ls, lw=1)
    a.text(res["bar end in the density"]["R_bar_major_below_50pct_of_disc"] + 0.08, 2e4, "bar < 50% of disc", fontsize=7.5,
           color=INK_2, va="top")
    a.text(res["bar end in the density"]["R_total_major_over_minor_below_1p25"] + 0.08, 9e3, "major/minor < 1.25", fontsize=7.5,
           color=INK_2, va="top")
    a.plot(R, bar_maj / 1e6, color=BLUE_RAMP[6], lw=2, label="bar only, major axis")
    a.plot(R, bar_mnr / 1e6, color=BLUE_RAMP[6], lw=1.4, ls="--", label="bar only, minor axis")
    a.plot(R, maj["disc"] / 1e6, color=ACCENT, lw=2, label="disc")
    a.plot(R, tot_maj / 1e6, color=INK, lw=2, label="total, major axis")
    a.plot(R, tot_mnr / 1e6, color=INK, lw=1.4, ls="--", label="total, minor axis")
    a.set(yscale="log", ylim=(1, 3e4), xlim=(0, 8), xlabel="distance from the centre along the axis [kpc]",
          ylabel="Σ [M$_\\odot$ pc$^{-2}$], |z| < 3 kpc", title="along the bar's major and minor axes")
    a.legend(frameon=False, fontsize=8, loc="lower left")
    a = ax[2]
    for lab, arr, c in (("bar only (X-bar + long bars)", a2_bar, BLUE_RAMP[6]), ("total (bar + disc + CMC)", a2_tot, INK)):
        rh = res[lab]["R_half"]
        a.plot(R, arr, color=c, lw=2, label=f"{lab}: R_half " + (f"{rh:.2f} kpc" if np.isfinite(rh) else "not reached"))
        if np.isfinite(rh):
            a.axvline(rh, color=c, ls=":", lw=1)
    a.axhline(0.2, color=INK_2, lw=0.8, ls="--")
    a.set(xlim=(0, 8), ylim=(0, 1), xlabel="R [kpc]", ylabel="A2 / A0 of Σ", title="m = 2 amplitude: the disc dilutes it")
    a.legend(frameon=False, fontsize=8, loc="upper right")
    fig.suptitle("Published Sormani+22 bar (analytic components, no CylSpline): where does the bar end, and why A2/A0 drops by "
                 "R ~ 3.6 kpc", fontsize=11, x=0.01, ha="left")
    savefig(fig, "sormani22_bar_length_by_component")


if __name__ == "__main__":
    main()
