"""(1) Does the DR4 parallax zero-point correction change the low-L_z stream peaks? (2) Is the DR4 (R, v_R) pattern different from
Dillamore et al. (2025) with DR3? (user, 2026-12-09: "When you make the plot, did you correct the DR4 parallax zero-point? If not, do
correct it and then make the plot. So you are suggesting the R-vR pattern we see in this DR4 plot is different from Dillamore et al. 2025
with DR3?")

(1) The extraction behind every DR4 plot (resonance_check_gaia_dr4.py) ALREADY uses parallax - tentative_parallax_bias (the DR4
    prescription: DPACP-297 Sect. 5.1, DPACP-215 Sect. 4.1.1; median bias -58.2 microarcsec in the RV sample, 2026-12-08 census). Here the
    low-L_z sample is rebuilt from the raw download twice -- with and without that correction -- with the same cuts (all_source_astrometry,
    RUWE < 1.4, parallax/error > 10, 0 < L_z < 500, |phi - phi_sun| < 15 deg, |z| < 2 kpc, standard frame) and the stream peaks of both.
(2) Dillamore et al.'s DR3 result is represented by their fitted model: Hunter+24 baryons + NFW (v_c 233.1 km/s, M(<20 kpc) 2.17e11; our
    'dillamore_nfw' potential), Omega_b 31.9, exact planar resonant tracks at L_z = 250 plus their calibrated offsets m_l R + c_l (prior
    means, which their posterior follows: CR m0 = -2.01 /kpc, c0 = 34.2 km/s; OLR m1 = -1.32, c1 = 21.9), i.e. the black line through
    their DR3 points (their Fig. 11, left). The DR4 peaks are compared with it.
Usage: python check_dr4_zero_point_and_dillamore_dr3_streams.py -> figures/low_Lz_stream_peaks_dr4_zero_point_and_dillamore_dr3_model.png,
       results/low_Lz_stream_peaks_dr4_zero_point_and_dillamore_dr3_model.json
"""
import json

import numpy as np
import pyarrow.parquet as pq
import agama

import observe
import resonance_check_gaia_dr4 as rc
import resonance_check_stream_peaks_gaia_dr4 as sp
import halo_stream_peaks_pattern_speed_rotation_curve_scan as hs
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
from common import RESULTS_DIR, set_style, savefig, INK, ACCENT, BLUE_RAMP

agama.setUnits(mass=1, length=1, velocity=1)
R0 = rc.STANDARD_FRAME["R0"]
DILL = dict(Omega=31.9, CR=(-2.01, 34.2), OLR=(-1.32, 21.9))


def extract():
    out = {"corrected": [], "uncorrected": []}
    n_bias_nan = 0
    for p in sorted(rc.DIR.glob("chunk_*.parquet")):
        d = pq.read_table(p, columns=rc.COLS).to_pandas()
        d = d[(d.astrometry_origin == "all_source_astrometry") & (d.ruwe < 1.4)]
        n_bias_nan += int(d.tentative_parallax_bias.isna().sum())
        l, b, pml, pmb = agama.transformCelestialCoords(agama.fromICRStoGalactic, np.radians(d.ra.values), np.radians(d.dec.values),
                                                       d.pmra.values, d.pmdec.values)
        observe.FRAME = dict(galcen_distance=R0, z_sun=rc.Z_SUN, galcen_v_sun=rc.STANDARD_FRAME["vsun"])
        for key, plx in (("corrected", (d.parallax - d.tentative_parallax_bias).values), ("uncorrected", d.parallax.values)):
            ok = plx / d.parallax_error.values > 10
            xv = np.column_stack(observe.to_galactocentric(np.degrees(l[ok]), np.degrees(b[ok]), 1.0 / plx[ok], pml[ok], pmb[ok],
                                                           d.radial_velocity.values[ok]))
            R, phi, z, vR, vphi = rc.to_cyl(*xv.T)
            dphi = np.angle(np.exp(1j * (phi - np.pi)))
            Lz = R * vphi
            s = (np.abs(dphi) < np.pi / 12) & (np.abs(z) < 2) & (Lz > 0) & (Lz < 500)
            out[key].append(np.column_stack([R[s], vR[s]]))
    return {k: np.vstack(v) for k, v in out.items()}, n_bias_nan


def main():
    import matplotlib.pyplot as plt
    set_style()
    S, n_nan = extract()
    peaks = {k: P.stream_peaks(v[:, 0], v[:, 1], nboot=100) for k, v in S.items()}
    pot = hs.axi_potential("dillamore_nfw")
    af = agama.ActionFinder(pot)
    Rc = np.array(peaks["corrected"]["R"])
    Rg = np.linspace(5.8, 10.2, 89)
    dmod = {}
    for nm, r, key in (("CR", 0.0, "iphicles"), ("OLR", 0.5, "beret")):
        m_, c_ = DILL[nm]
        tr = sp.track(pot, af, R0, DILL["Omega"], r, Rg)
        dmod[key] = (tr, tr + m_ * Rg + c_)
    res = dict(n_corrected=int(len(S["corrected"])), n_uncorrected=int(len(S["uncorrected"])), n_bias_nan_in_AGIS_ruwe_cut=n_nan,
               peaks=peaks, dillamore_model_at_bins={k: np.interp(Rc, Rg, v[1]).tolist() for k, v in dmod.items()})
    lines = [f"stars: corrected {len(S['corrected']):,}, uncorrected {len(S['uncorrected']):,}; AGIS RUWE<1.4 rows without a bias value: {n_nan}"]
    for key in ("iphicles", "beret"):
        c, u = np.array(peaks["corrected"][key]), np.array(peaks["uncorrected"][key])
        dm = np.interp(Rc, Rg, dmod[key][1])
        use = Rc <= 8.5 if key == "iphicles" else np.ones(len(Rc), bool)
        lines.append(f"{key}: corrected {np.round(c, 0).tolist()}")
        lines.append(f"{key}: uncorrected {np.round(u, 0).tolist()}  (uncorrected - corrected: {np.round(u - c, 0).tolist()})")
        lines.append(f"{key}: Dillamore DR3 fitted model {np.round(dm, 0).tolist()}  (DR4 corrected - model: {np.round(c - dm, 0).tolist()}, "
                     f"mean over the bins they use {np.nanmean((c - dm)[use]):+.1f} km/s)")
    with open(RESULTS_DIR / "low_Lz_stream_peaks_dr4_zero_point_and_dillamore_dr3_model.txt", "w") as fo:
        fo.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    json.dump(res, open(RESULTS_DIR / "low_Lz_stream_peaks_dr4_zero_point_and_dillamore_dr3_model.json", "w"), indent=1, default=float)
    fig, ax = plt.subplots(1, 1, figsize=(10, 6.2), layout="constrained")
    for key, mk in (("iphicles", "o"), ("beret", "s")):
        c, u = peaks["corrected"], peaks["uncorrected"]
        ax.errorbar(np.array(c["R"]) - 0.04, c[key], yerr=c[f"{key}_err"], fmt=mk, color=INK, ms=7, capsize=2,
                    label="DR4, zero point corrected" if key == "iphicles" else None)
        ax.errorbar(np.array(u["R"]) + 0.04, u[key], yerr=u[f"{key}_err"], fmt=mk, color="0.6", ms=6, capsize=2, mfc="none",
                    label="DR4, NOT corrected" if key == "iphicles" else None)
    for key, col, nm in (("iphicles", ACCENT, "CR"), ("beret", BLUE_RAMP[5], "OLR")):
        ax.plot(Rg, dmod[key][1], "-", color=col, lw=2.2, label=f"Dillamore+25 DR3 fit: {nm} track + offset ($\\Omega_b$ 31.9, $v_c$ 233.1)")
        ax.plot(Rg, dmod[key][0], ":", color=col, lw=1.4, label=f"its exact {nm} orbit ($L_z$ = 250), no offset")
    ax.set(xlabel="R [kpc]", ylabel=r"$v_R$ of the antisymmetric peak [km s$^{-1}$]", xlim=(5.8, 10.2), ylim=(-380, -20),
           title=r"Low-$L_z$ inward streams (Iphicles: circles; Beret: squares), $\varpi/\sigma_\varpi$ > 10")
    ax.legend(fontsize=9.5, loc="upper left")
    savefig(fig, "low_Lz_stream_peaks_dr4_zero_point_and_dillamore_dr3_model")


if __name__ == "__main__":
    main()
