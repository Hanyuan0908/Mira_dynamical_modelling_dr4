"""Check (user, 2026-12-09: "The green point in the radial chevron plot doesn't seem to agree to the black point either. Are you sure you are
plotting the chevron points with the same definition? ... your resonance point doesn't seem to agree to the radial asymmetry in the
simulation perfectly too"): overlay the low-L_z stream peaks (plot_solar_neighbourhood_resonances_data_vs_test_particles.stream_peaks,
the SAME function and cuts for data and model) on the antisymmetric (R, v_R) maps of Gaia DR4 and of the adopted model's slowing-bar test
particles, with Dillamore et al.'s region boundaries and the exact resonant tracks (axisymmetrised potential, L_z = 250).
Antisymmetric map: n(v_R) - n(-v_R) per column / column total, 0.25 kpc x 10 km/s; additionally smoothed with a 10 km/s Gaussian in v_R
(the KDE width used for the peaks) so the map shows what the peak finder sees.
Usage: python check_stream_peaks_on_radial_phase_space.py -> figures/check_low_Lz_stream_peaks_on_radial_phase_space_dr4_vs_adopted_model.png
"""
import numpy as np
from scipy.ndimage import gaussian_filter1d

import resonance_check_stream_peaks_gaia_dr4 as sp
import solar_neighbourhood_resonances_test_particles as tp
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
from common import set_style, savefig, INK, ACCENT, BLUE_RAMP

KEY = "hunter24_vcfit"
RB, VB = np.arange(5.5, 10.51, 0.25), np.arange(-420, 421, 10)


def antisym_map(R, v):
    h = np.histogram2d(R, v, bins=(RB, VB))[0]
    h = gaussian_filter1d(h, 1.0, axis=1)                              # 10 km/s, as the KDE
    return (h - h[:, ::-1]) / np.maximum(h.sum(1, keepdims=True), 1)


def main():
    import matplotlib.pyplot as plt
    import agama
    set_style()
    C = np.load(P.CACHE)
    sim = np.load(tp.OUT / f"{KEY}_slowing.npz")
    rw = sim["rows"]
    Lz = rw[:, 0] * rw[:, 4]
    m = (sim["pop"] >= 1) & (Lz > 0) & (Lz < 500) & (np.abs(rw[:, 1]) < 15) & (np.abs(rw[:, 2]) < 2)
    samples = {"Gaia DR4": (C["f6_R"].astype(float), C["f6_vR"].astype(float), None),
               "adopted model (slowing bar, hot disc + halo)": (rw[m, 0].astype(float), rw[m, 3].astype(float), sim["pid"][m])}
    peaks = {k: P.stream_peaks(R, v, pid=pid, nboot=50) for k, (R, v, pid) in samples.items()}
    pot = tp.axi_potential(KEY)
    af = agama.ActionFinder(pot)
    Rg = np.linspace(5.5, 10.5, 101)
    Om = tp.fit(KEY)["Omega"]
    tracks = {nm: sp.track(pot, af, tp.R0, Om, r, Rg) for nm, r in (("CR", 0.0), ("OLR", 0.5))}
    oms = tp.omega_interval(KEY)                                      # measured Omega_b 16 / 84 % (user, 2026-12-09: error bands)
    tr_err = {nm: [sp.track(pot, af, tp.R0, oms[i], r, Rg) for i in (0, 2)] for nm, r in (("CR", 0.0), ("OLR", 0.5))}
    fig, ax = plt.subplots(1, 2, figsize=(16, 6.4), layout="constrained", sharey=True)
    for a, (k, (R, v, pid)) in zip(ax, samples.items()):
        A = antisym_map(R, v)
        lim = np.nanpercentile(np.abs(A), 99)
        im = a.imshow(A.T, origin="lower", aspect="auto", cmap="RdBu_r", vmin=-lim, vmax=lim, extent=[RB[0], RB[-1], VB[0], VB[-1]])
        Rc = np.linspace(5.5, 10.5, 50)
        for c_, ls in ((50, ":"), (240, ":"), (330, ":")):
            slope = 40 if c_ == 50 else 25
            a.plot(Rc, slope * (Rc - tp.R0) - c_, ls, color="0.35", lw=1.2)
        for nm, col in (("CR", ACCENT), ("OLR", BLUE_RAMP[5])):
            a.fill_between(Rg, tr_err[nm][0], tr_err[nm][1], color=col, alpha=0.22, lw=0)
            a.plot(Rg, tracks[nm], "--", color=col, lw=1.6, label=f"exact {nm} orbit, $L_z$ = 250 (shaded: $\\Omega_b$ {oms[0]:.1f}–{oms[2]:.1f})")
        q = peaks[k]
        a.errorbar(q["R"], q["iphicles"], yerr=q["iphicles_err"], fmt="o", color=INK, ms=7, capsize=2, label="peaks found (this sample)")
        a.errorbar(q["R"], q["beret"], yerr=q["beret_err"], fmt="s", color=INK, ms=7, capsize=2, mfc="none")
        if k != "Gaia DR4":
            d = peaks["Gaia DR4"]
            a.plot(d["R"], d["iphicles"], "o", color="#2a9d5c", ms=6, mfc="none", mew=1.6, label="DR4 peaks (for comparison)")
            a.plot(d["R"], d["beret"], "s", color="#2a9d5c", ms=6, mfc="none", mew=1.6)
        a.set(xlabel="R [kpc]", xlim=(5.5, 10.5), ylim=(-420, 50), title=k)
        a.legend(fontsize=9.5, loc="upper left")
        fig.colorbar(im, ax=a, label=r"$[n(v_R) - n(-v_R)]$ / column total (red: excess)")
    ax[0].set_ylabel(r"$v_R$ [km s$^{-1}$]")
    fig.suptitle(r"Low-$L_z$ stream peaks on the antisymmetric $(R, v_R)$ maps ($0 < L_z < 500$, $|\phi - \phi_\odot|$ < 15°, $|z|$ < 2 kpc); "
                 "dotted: Dillamore et al. region boundaries", fontsize=13)
    savefig(fig, "check_low_Lz_stream_peaks_on_radial_phase_space_dr4_vs_adopted_model")
    for k, q in peaks.items():
        print(k, "| Iphicles", np.round(q["iphicles"], 0).tolist(), "| Beret", np.round(q["beret"], 0).tolist())
    R = np.array(peaks["Gaia DR4"]["R"])
    for nm, key in (("CR", "iphicles"), ("OLR", "beret")):
        for k, q in peaks.items():
            off = np.array(q[key]) - np.interp(R, Rg, tracks[nm])
            print(f"{k}: {key} peak - exact {nm} track (L_z 250): {np.round(off, 0).tolist()}")


if __name__ == "__main__":
    main()
