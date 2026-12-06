"""Peaks of the low-L_z inward-moving streams ('Iphicles' ~ CR, 'Beret' ~ OLR; Dillamore et al. 2025) in Gaia DR4 against our
resonance tracks (2026-12-06; follow-up of resonance_check_gaia_dr4.py).

Recipe of Dillamore et al. (2025, Sect. 6.1): stars with 0 < L_z < 500 kpc km/s, |phi - phi_sun| < pi/12, |z| < 2 kpc, parallax/error
> 10 (the 'fig6' sample of resonance_check_gaia_dr4.py, in each model's own solar frame); bins in R; Gaussian KDE (sigma 10 km/s)
of v_R; antisymmetric part n(v_R | R) - n(-v_R | R); the most prominent peak (scipy find_peaks) inside the regions bounded by
    v_R = 40 (R - R0) - 50,  25 (R - R0) - 240,  25 (R - R0) - 330   [km/s, kpc]
(Iphicles between the first two, the Beret between the last two); 200 bootstrap resamples for the uncertainty. Here 0.5 kpc bins
over R 6-10 kpc (theirs: 12 bins over 6-12; Iphicles used only at R <= 8.5).
Tracks: the planar resonant orbits at L_z = 250 in each model's azimuthally averaged potential, CR (r = 0) and OLR (r = 1/2), for
a range of Omega_b (26-40) -- to see which pattern speed the measured peaks follow. Caveat (Dillamore et al. 2025, Sect. 6.2):
the exact axisymmetric resonant orbits sit at slightly larger |v_R| than the asymmetry peaks; they fit a linear offset per
resonance, so a direct comparison without it is indicative only.
Usage: python resonance_check_stream_peaks_gaia_dr4.py -> results/resonance_check_stream_peaks_gaia_dr4.json,
       figures/gaia_dr4_low_Lz_stream_peaks_vs_resonance_tracks.png
"""
import json
import os
from pathlib import Path

import numpy as np
import agama
from scipy.signal import find_peaks

import resonance_check_gaia_dr4 as rc
from common import RESULTS_DIR, set_style, savefig, INK, INK_2, ACCENT, BLUE_RAMP

R_EDGES = np.arange(6.0, 10.01, 0.5)
VG = np.arange(-450, 0.1, 1.0)
OMEGAS = (26, 29, 32.15, 35.5, 38)


def kde_antisym(v, grid, h=10.0):
    d = (grid[:, None] - v[None, :]) / h
    n_pos = np.exp(-0.5 * d ** 2).sum(1)
    d = (-grid[:, None] - v[None, :]) / h
    n_neg = np.exp(-0.5 * d ** 2).sum(1)
    return (n_pos - n_neg) / (len(v) * h * np.sqrt(2 * np.pi))


def peak_in(grid, a, lo, hi):
    pk, pr = find_peaks(a, prominence=0)
    m = (grid[pk] > lo) & (grid[pk] < hi)
    if not m.any():
        return np.nan
    return float(grid[pk[m][np.argmax(pr["prominences"][m])]])


def track(pot, af, R0, Om, r, Rg, Lz0=250.0):
    vr0 = np.linspace(-500, 0, 2001)
    xv0 = np.column_stack([np.full(len(vr0), -R0), np.zeros(len(vr0)), np.zeros(len(vr0)), -vr0, np.full(len(vr0), Lz0 / R0), np.zeros(len(vr0))])
    rr = rc.ratio(af, xv0, Om)[0] - r
    s = np.flatnonzero(np.sign(rr[:-1]) != np.sign(rr[1:]))
    if not len(s):
        return np.full(len(Rg), np.nan)
    j = s[-1]
    v_at = vr0[j] - rr[j] * (vr0[j + 1] - vr0[j]) / (rr[j + 1] - rr[j])
    E = pot.potential([-R0, 0, 0]) + 0.5 * (v_at ** 2 + (Lz0 / R0) ** 2)
    v2 = 2 * (E - pot.potential(np.column_stack([Rg, 0 * Rg, 0 * Rg]))) - Lz0 ** 2 / Rg ** 2
    return np.where(v2 > 0, -np.sqrt(np.clip(v2, 0, None)), np.nan)


def main():
    agama.setUnits(mass=1, length=1, velocity=1)
    rng = np.random.default_rng(3)
    out = {}
    import matplotlib.pyplot as plt
    set_style()
    fig, ax = plt.subplots(1, 2, figsize=(17, 6.4), layout="constrained")
    for a, (k, mo) in zip(ax, rc.MODELS.items()):
        f = np.load(rc.DIR / f"local_{k}.npz")
        c = list(f["cols"])
        F = f["fig6"]
        R, vR = F[:, c.index("R")].astype(float), F[:, c.index("vR")].astype(float)
        R0 = mo["R0"]
        res = dict(R=[], n=[], iphicles=[], iphicles_err=[], beret=[], beret_err=[])
        for lo_R, hi_R in zip(R_EDGES[:-1], R_EDGES[1:]):
            m = (R >= lo_R) & (R < hi_R)
            Rc = 0.5 * (lo_R + hi_R)
            b = [40 * (Rc - R0) - 50, 25 * (Rc - R0) - 240, 25 * (Rc - R0) - 330]
            v = vR[m]
            est = {"iphicles": [], "beret": []}
            for it in range(201):
                vv = v if it == 0 else v[rng.integers(0, len(v), len(v))]
                aa = kde_antisym(vv, VG)
                est["iphicles"].append(peak_in(VG, aa, b[1], b[0]))
                est["beret"].append(peak_in(VG, aa, b[2], b[1]))
            res["R"].append(Rc)
            res["n"].append(int(m.sum()))
            for s in ("iphicles", "beret"):
                arr = np.array(est[s][1:])
                res[s].append(float(np.nanmean(arr)))
                res[f"{s}_err"].append(float(np.nanstd(arr)))
        pot = rc.axi(mo)
        af = agama.ActionFinder(pot)
        Rg = np.linspace(5.5, 10.5, 101)
        tr = {}
        for Om in OMEGAS:
            tr[str(Om)] = dict(CR=track(pot, af, R0, Om, 0.0, Rg).tolist(), OLR=track(pot, af, R0, Om, 0.5, Rg).tolist())
        out[k] = dict(R0=R0, peaks=res, tracks_R=Rg.tolist(), tracks=tr)
        Rc = np.array(res["R"])
        a.errorbar(Rc, res["iphicles"], yerr=res["iphicles_err"], fmt="o", color=ACCENT, ms=5, capsize=2, label="DR4 peak, inward stream 1 (Iphicles)")
        a.errorbar(Rc, res["beret"], yerr=res["beret_err"], fmt="s", color=BLUE_RAMP[5], ms=5, capsize=2, label="DR4 peak, inward stream 2 (Beret)")
        cols = [BLUE_RAMP[1], BLUE_RAMP[2], BLUE_RAMP[4], BLUE_RAMP[5], BLUE_RAMP[6]]
        for (Om, t), col in zip(tr.items(), cols):
            lw = 2.2 if float(Om) == mo["Omega"] else 1.0
            a.plot(Rg, t["CR"], "-", color=col, lw=lw, label=f"Ω_b = {Om}: CR / OLR tracks" + (" (our fit)" if float(Om) == mo["Omega"] else ""))
            a.plot(Rg, t["OLR"], "--", color=col, lw=lw)
        a.set(xlabel="R [kpc]", ylabel="v_R [km/s]", xlim=(5.5, 10.5), ylim=(-380, -20),
              title=f"{mo['label']}, standard solar frame (R0 {R0} kpc)\nsolid: CR, dashed: OLR; planar resonant orbits at L_z = 250, azimuthally averaged potential")
        a.legend(frameon=False, fontsize=7.5, loc="lower right")
        print(k, "R:", res["R"], "\n  Iphicles:", np.round(res["iphicles"], 1), "+-", np.round(res["iphicles_err"], 1),
              "\n  Beret:", np.round(res["beret"], 1), "+-", np.round(res["beret_err"], 1), flush=True)
        for Om, t in tr.items():
            iCR = np.interp(Rc, Rg, t["CR"])
            iOLR = np.interp(Rc, Rg, t["OLR"])
            ok1, ok2 = Rc <= 8.5, np.isfinite(res["beret"])
            print(f"  Omega_b {Om}: mean (peak - track) Iphicles vs CR (R <= 8.5) {np.nanmean(np.array(res['iphicles'])[ok1] - iCR[ok1]):+.1f}; "
                  f"Beret vs OLR {np.nanmean(np.array(res['beret'])[ok2] - iOLR[ok2]):+.1f} km/s", flush=True)
    fig.suptitle("Gaia DR4 low-L_z inward streams (0 < L_z < 500, |φ − φ☉| < π/12, |z| < 2 kpc, (ϖ − bias)/σ > 10): antisymmetric-KDE peaks "
                 "(Dillamore et al. 2025 recipe) against resonance tracks", fontsize=10.5, x=0.01, ha="left")
    savefig(fig, "gaia_dr4_low_Lz_stream_peaks_vs_resonance_tracks")
    json.dump(out, open(RESULTS_DIR / "resonance_check_stream_peaks_gaia_dr4.json", "w"), indent=1)


if __name__ == "__main__":
    main()
