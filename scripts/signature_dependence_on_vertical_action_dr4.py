"""Principle test, data only (user, 2026-12-09: "what is needed to explain those structures in the solar neighbourhood? ... we should be
able to make educated guesses and some principle proof to see what is needed"): does each local v_R signature depend on the stars'
VERTICAL ACTION J_z (an age proxy that does not select on in-plane velocities)?

Expectation (hypotheses): features driven by spiral arms / recent perturbations should be strongest in vertically cold (young) stars and
fade with J_z; resonances of a long-lived bar should persist in vertically hot (old) stars (Kawata et al. 2021's argument). The bar-only
model reproduces Hercules but not Sirius/Horn nor the <v_R>(L_z) wave (entries of 2026-12-09).

Data: Gaia DR4 (resonance_check_gaia_dr4.py extract; zero-point corrected, RUWE < 1.4, standard frame).
  (a) stars within 300 pc ('disc' sample, parallax/error > 5): A(v_phi) = [n(v_R > 0) - n(v_R < 0)] / n over |v_R| < 150, per J_z tercile;
      A_Hercules (v_phi 140-210), A_Sirius/Horn (240-265).
  (b) <v_R>(L_z) at |phi - phi_sun| < 5 deg, |z| < 0.5, 4 < R < 13 ('rvphi' sample; a random 4M subsample), per J_z tercile; the wave
      amplitude = rms of <v_R> minus its running mean (window 300 kpc km/s) over L_z 1400-2400.
J_z from AGAMA in the adopted model's azimuthally averaged potential (Hunter+24 x 1.026).
Usage: python signature_dependence_on_vertical_action_dr4.py -> figures/local_vR_signatures_by_vertical_action_gaia_dr4.png,
       results/local_vR_signatures_by_vertical_action_gaia_dr4.json
"""
import json

import numpy as np
import agama
from scipy.ndimage import gaussian_filter, uniform_filter1d

import resonance_check_gaia_dr4 as rc
import solar_neighbourhood_resonances_test_particles as tp
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
from common import RESULTS_DIR, set_style, savefig, INK, BLUE_RAMP

agama.setUnits(mass=1, length=1, velocity=1)
R0 = rc.STANDARD_FRAME["R0"]
COLS = {0: BLUE_RAMP[2], 1: BLUE_RAMP[4], 2: BLUE_RAMP[6]}


def rng_lab(r, i):
    return f"> {r[0]:.1f}" if i == 2 else f"{r[0]:.1f}–{r[1]:.1f}"


def main():
    import matplotlib.pyplot as plt
    set_style()
    af = agama.ActionFinder(tp.axi_potential("hunter24_vcfit"))
    f = np.load(rc.DIR / "local_hunter24.npz")
    D = f["disc"]
    d = np.sqrt((D[:, 0] + R0) ** 2 + D[:, 1] ** 2 + (D[:, 2] - rc.Z_SUN) ** 2)
    L = D[d < 0.3].astype(float)
    del D
    Jz = af(L[:, :6], actions=True)[:, 1]
    vR, vphi = L[:, 7], L[:, 8]
    qs = np.nanpercentile(Jz, [0, 33.33, 66.67, 100])
    vr_g, vp_g = np.arange(-150, 150.01, 3.0), np.arange(100, 350.01, 3.0)
    e = (np.append(vr_g - 1.5, vr_g[-1] + 1.5), np.append(vp_g - 1.5, vp_g[-1] + 1.5))
    out = dict(local={}, wave={}, Jz_edges_local=qs.tolist())
    prof = {}
    for i in range(3):
        m = (Jz >= qs[i]) & (Jz <= qs[i + 1])
        n = np.histogram2d(vR[m], vphi[m], bins=e)[0]
        A = P.frac_asym_profile(n)
        tot = n.sum(0)
        A = np.where(tot > 0.02 * tot.max(), gaussian_filter(np.nan_to_num(A), 1), np.nan)
        prof[i] = A
        out["local"][i] = dict(Jz_range=[float(qs[i]), float(qs[i + 1])], n=int(m.sum()), sigma_z=float(np.std(L[m, 5])),
                               A_hercules=float(np.nanmean(A[(vp_g > 140) & (vp_g < 210)])),
                               A_sirius_horn=float(np.nanmean(A[(vp_g > 240) & (vp_g < 265)])),
                               hercules_peak=float(np.nanmax(A[(vp_g > 140) & (vp_g < 210)])),
                               sirius_trough=float(np.nanmin(A[(vp_g > 230) & (vp_g < 275)])))   # extremes: insensitive to the drift shift
        o = out["local"][i]
        print(f"300 pc, J_z tercile {i + 1} ({o['Jz_range'][0]:.1f}-{o['Jz_range'][1]:.1f} kpc km/s, sigma_vz {o['sigma_z']:.1f}): "
              f"{o['n']:,} stars; A_Hercules {o['A_hercules']:+.3f} (peak {o['hercules_peak']:+.3f}), A_Sirius/Horn {o['A_sirius_horn']:+.3f} "
              f"(trough {o['sirius_trough']:+.3f})", flush=True)
    Q = f["rvphi"]
    rng = np.random.default_rng(4)
    Q = Q[rng.choice(len(Q), 4_000_000, replace=False)].astype(float)
    dphi = -np.degrees(np.angle(np.exp(1j * (np.arctan2(Q[:, 1], Q[:, 0]) - np.pi))))
    Q = Q[np.abs(dphi) < 5]
    JzQ = af(Q[:, :6], actions=True)[:, 1]
    qq = np.nanpercentile(JzQ, [0, 33.33, 66.67, 100])
    lzb = np.arange(1000, 2900.1, 25.0)
    lzc = 0.5 * (lzb[1:] + lzb[:-1])
    wav = {}
    for i in range(3):
        m = (JzQ >= qq[i]) & (JzQ <= qq[i + 1])
        nn = np.histogram(Q[m, 9], bins=lzb)[0]
        ss = np.histogram(Q[m, 9], bins=lzb, weights=Q[m, 7])[0]
        mv = np.where(nn >= 50, ss / np.maximum(nn, 1), np.nan)
        wav[i] = mv
        w = (lzc > 1400) & (lzc < 2400) & np.isfinite(mv)
        resid = mv[w] - uniform_filter1d(mv[w], 12, mode="nearest")
        sgn = np.flatnonzero(np.sign(mv[:-1]) != np.sign(mv[1:]))
        out["wave"][i] = dict(Jz_range=[float(qq[i]), float(qq[i + 1])], n=int(m.sum()), wave_rms=float(np.std(resid)),
                              zero_crossings=[float(lzc[j]) for j in sgn if np.isfinite(mv[j]) and np.isfinite(mv[j + 1])])
        o = out["wave"][i]
        print(f"<v_R>(L_z), J_z tercile {i + 1} ({o['Jz_range'][0]:.1f}-{o['Jz_range'][1]:.1f}): {o['n']:,} stars; wave rms {o['wave_rms']:.2f} km/s; "
              f"sign changes {np.round(o['zero_crossings'], 0).tolist()}", flush=True)
    json.dump(out, open(RESULTS_DIR / "local_vR_signatures_by_vertical_action_gaia_dr4.json", "w"), indent=1)
    fig, ax = plt.subplots(1, 2, figsize=(17, 5.6), layout="constrained")
    for i in range(3):
        o = out["local"][i]
        ax[0].plot(vp_g, prof[i], color=COLS[i], lw=2.2,
                   label=f"$J_z$ {rng_lab(o['Jz_range'], i)} ($\\sigma_{{v_z}}$ {o['sigma_z']:.0f}): Hercules peak {o['hercules_peak']:+.2f}, Sirius/Horn trough {o['sirius_trough']:+.2f}")
        o = out["wave"][i]
        ax[1].plot(lzc, wav[i], color=COLS[i], lw=2.2, label=f"$J_z$ {rng_lab(o['Jz_range'], i)}: wave rms {o['wave_rms']:.1f} km s$^{{-1}}$")
    for a in ax:
        a.axhline(0, color="0.5", lw=0.8)
    ax[0].axvspan(140, 210, color="#e8892b", alpha=0.08, lw=0)
    ax[0].axvspan(240, 265, color="#8e44ad", alpha=0.10, lw=0)
    ax[0].set(xlabel=r"$v_\phi$ [km s$^{-1}$]", ylabel=r"$[n(v_R>0) - n(v_R<0)] / n$", xlim=(100, 340),
              title="(a) local $v_R$ asymmetry within 300 pc, by vertical action (shaded: Hercules, Sirius/Horn)")
    ax[1].set(xlabel=r"$L_z$ [kpc km s$^{-1}$]", ylabel=r"$\langle v_R \rangle$ [km s$^{-1}$]", xlim=(1000, 2900),
              title=r"(b) $\langle v_R \rangle(L_z)$ at $|\phi-\phi_\odot|$ < 5°, $|z|$ < 0.5 kpc, by vertical action")
    ax[0].legend(fontsize=9.5, loc="lower left")
    ax[1].legend(fontsize=9.5, loc="lower left")
    fig.suptitle(r"Gaia DR4: do the local $v_R$ signatures fade with vertical action ($J_z$, kpc km s$^{-1}$; an age proxy)?", fontsize=13)
    savefig(fig, "local_vR_signatures_by_vertical_action_gaia_dr4")


if __name__ == "__main__":
    main()
