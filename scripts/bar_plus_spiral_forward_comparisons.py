"""Forward test-particle comparisons of the adopted bar alone and bar + slow m = 2 spiral (#69, #254) with Gaia DR4 (user-approved test 2,
2026-12-10: "redo every resonance comparison with the spiral included"), with every model SCATTERED by the matching DR4 sample's
distance errors first (user rule, 2026-12-10; model_distance_error_scatter).

Runs (solar_neighbourhood_resonances_test_particles.py; cold disc, hot disc, halo, 400k each; slowing bar eta 0.003, Omega_b 32.91 today):
  bar only: hunter24_vcfit_slowing.npz (snapshots t_f +- 0.15); bar + #69 / #254: ..._spiral{69,254}_m2.npz (three windows of equal
  bar-spiral orientation, +-10 deg of relative phase).
(a) Halo chevrons: pop >= 1, scattered with the 'fig6' profile (parallax/error > 10), 0 < L_z < 500, |phi - phi_sun| < 15 deg, |z| < 2;
    stream peaks (plot_solar_neighbourhood_resonances_data_vs_test_particles.stream_peaks) vs DR4: mean and rms offset (Iphicles R <= 8.5,
    Beret all R), chevron box strengths (CR box 120-200, OLR box 250-330 km/s at 7 < R < 9).
(b) <v_R>(L_z) at |phi - phi_sun| < 5 deg, |z| < 0.5, 4 < R < 13: cold disc, scattered with the 'rvphi' profile (parallax/error > 5);
    DR4 from the cache (lz_prof); correlation over L_z 1400-2600 after removing each profile's mean, sign changes, mean offset.
(c) v_R sign across CR / 4:1R / OLR in action space (resonance_band_vR_sign_data_vs_adopted_model.stats, J_R / L_z,0 < 0.06, radius
    weights): cold disc 4 < R < 12, |z| < 1, |phi - phi_sun| < 25 deg, scattered with the 'kawata10' profile (parallax/error > 10, the DR4
    selection of that test); inward fraction inside each separatrix band and the profile against Delta L_z.
Usage: python bar_plus_spiral_forward_comparisons.py
Output: figures/bar_plus_spiral_forward_comparisons_halo_chevrons_vR_wave_resonance_signs.png, results/bar_plus_spiral_forward_comparisons.json
"""
import json

import numpy as np
import agama

import solar_neighbourhood_resonances_test_particles as tp
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
import resonance_band_vR_sign_data_vs_adopted_model as RB
import kawata2021_action_space_resonances_gaia_dr4 as K
import model_distance_error_scatter as MS
from halo_chevrons_deceleration_scan_vs_dr4 import box_excess
from common import RESULTS_DIR, set_style, savefig, INK, ACCENT, BLUE_RAMP

KEY = "hunter24_vcfit"
RUNS = [("bar only", "hunter24_vcfit_slowing.npz"), ("bar + #69 spiral", "hunter24_vcfit_slowing_spiral69_m2.npz"),
        ("bar + #254 spiral", "hunter24_vcfit_slowing_spiral254_m2.npz")]
COL = {"bar only": "0.5", "bar + #69 spiral": ACCENT, "bar + #254 spiral": BLUE_RAMP[5]}
LZB = P.LZB
LZC = 0.5 * (LZB[1:] + LZB[:-1])


def scattered(rw, pre, sample):
    sc, kp = MS.scatter_rows(rw[pre], sample)
    return sc[kp], np.flatnonzero(pre)[kp]


def zero_crossings(x, y):
    ok = np.isfinite(y)
    x, y = x[ok], y[ok]
    return [float(x[i] - y[i] * (x[i + 1] - x[i]) / (y[i + 1] - y[i])) for i in range(len(y) - 1) if np.sign(y[i]) != np.sign(y[i + 1])]


def main():
    import matplotlib.pyplot as plt
    set_style()
    C = np.load(P.CACHE)
    out = dict(models={})
    # ---- DR4 references
    dpk = P.stream_peaks(C["f6_R"].astype(float), C["f6_vR"].astype(float), nboot=100)
    Rc = np.array(dpk["R"])
    use = {"iphicles": Rc <= 8.5, "beret": np.ones(len(Rc), bool)}
    d_cr, d_olr = box_excess(C["f6_R"], C["f6_vR"], 7, 9, 120, 200), box_excess(C["f6_R"], C["f6_vR"], 7, 9, 250, 330)
    mvd = np.where(C["lz_prof_n"] >= 50, C["lz_prof_s"] / np.maximum(C["lz_prof_n"], 1), np.nan)
    SB = np.load(RESULTS_DIR / "action_space_separatrix_bands_adopted_model.npz")
    axi = tp.axi_potential(KEY)
    vc0 = float(np.sqrt(-tp.R0 * axi.force([tp.R0, 0, 0])[0]))
    L0 = tp.R0 * vc0
    z = np.load(K.OUT / "sample.npz")
    xv = z["xv"].astype(float)
    Rd = np.hypot(xv[:, 0], xv[:, 1])
    dphi_d = np.degrees(np.angle(np.exp(1j * (np.arctan2(xv[:, 1], xv[:, 0]) - np.pi))))
    md = (z["poe"] > 10) & (np.abs(dphi_d) < 25)
    vRd = (xv[:, 0] * xv[:, 3] + xv[:, 1] * xv[:, 4]) / Rd
    sd, pdd = RB.stats(z[f"Lz_{KEY}"][md] / L0, z[f"Jr_{KEY}"][md] / L0, vRd[md], RB.rweights(Rd[md]), SB, L0)
    del z, xv
    out["DR4"] = dict(stream_peaks=dpk, cr_box=d_cr, olr_box=d_olr, vR_Lz_zero_crossings=zero_crossings(LZC, mvd), band_inward=sd)
    af = agama.ActionFinder(axi)
    prof_m, peaks_m, pb_m = {}, {}, {}
    for lab, fn in RUNS:
        sim = np.load(tp.OUT / fn)
        rw, pop, pid = sim["rows"], sim["pop"], sim["pid"]
        r = {}
        # (a) halo chevrons
        Lz0 = rw[:, 0] * rw[:, 4]
        sc, ix = scattered(rw, (pop >= 1) & (Lz0 > -300) & (Lz0 < 800) & (np.abs(rw[:, 1]) < 20) & (np.abs(rw[:, 2]) < 2.5), "fig6")
        Lz = sc[:, 0] * sc[:, 4]
        m = (Lz > 0) & (Lz < 500) & (np.abs(sc[:, 1]) < 15) & (np.abs(sc[:, 2]) < 2)
        q = P.stream_peaks(sc[m, 0], sc[m, 3], pid=pid[ix][m], nboot=50)
        peaks_m[lab] = q
        for k in ("iphicles", "beret"):
            dd = (np.array(q[k]) - np.array(dpk[k]))[use[k]]
            r[f"halo_mean_{k}"], r[f"halo_rms_{k}"] = float(np.nanmean(dd)), float(np.sqrt(np.nanmean(dd ** 2)))
        r["cr_box"], r["olr_box"] = box_excess(sc[m, 0], sc[m, 3], 7, 9, 120, 200), box_excess(sc[m, 0], sc[m, 3], 7, 9, 250, 330)
        # (b) <v_R>(L_z) near the Sun's azimuth, cold disc
        sc, ix = scattered(rw, (pop == 0) & (np.abs(rw[:, 1]) < 8) & (np.abs(rw[:, 2]) < 0.8) & (rw[:, 0] > 3.5) & (rw[:, 0] < 13.5), "rvphi")
        m = (np.abs(sc[:, 1]) < 5) & (np.abs(sc[:, 2]) < 0.5) & (sc[:, 0] > 4) & (sc[:, 0] < 13)
        # reweight the model to DR4's distribution over (R, phi) along the strip (as plot_..._test_particles.model_lzphi): the DR4 strip is
        # dominated by stars near the Sun (parallax selection), the model strip is filled evenly in R
        nmod = np.histogram2d(sc[m, 0], sc[m, 1], bins=(P.RB, P.PB))[0]
        ratio = np.where(nmod > 0, C["rphi_n"] / np.maximum(nmod, 1), 0.0)
        iR = np.clip(np.digitize(sc[m, 0], P.RB) - 1, 0, len(P.RB) - 2)
        iP = np.clip(np.digitize(sc[m, 1], P.PB) - 1, 0, len(P.PB) - 2)
        wgt = ratio[iR, iP]
        Lz = sc[m, 0] * sc[m, 4]
        nn = np.histogram(Lz, bins=LZB)[0]
        ww = np.histogram(Lz, bins=LZB, weights=wgt)[0]
        ss = np.histogram(Lz, bins=LZB, weights=wgt * sc[m, 3])[0]
        mv = np.where((nn >= 50) & (ww > 0), ss / np.where(ww > 0, ww, 1), np.nan)
        near = (np.abs(sc[m, 0] - tp.R0) < 0.5) & (Lz > 1950) & (Lz < 2150)
        r["vR_at_sirius_Lz_near_sun"] = float(sc[m, 3][near].mean())
        prof_m[lab] = mv
        w = (LZC > 1400) & (LZC < 2600) & np.isfinite(mv) & np.isfinite(mvd)
        r["vR_Lz_corr"] = float(np.corrcoef(mv[w] - mv[w].mean(), mvd[w] - mvd[w].mean())[0, 1])
        r["vR_Lz_mean_offset"] = float(np.mean(mv[w] - mvd[w]))
        r["vR_Lz_zero_crossings"] = zero_crossings(LZC, mv)
        # (c) v_R sign across the resonance bands, cold disc
        sc, ix = scattered(rw, (pop == 0) & (rw[:, 0] > 3.5) & (rw[:, 0] < 12.5) & (np.abs(rw[:, 2]) < 1.2) & (np.abs(rw[:, 1]) < 28), "kawata10")
        m = (sc[:, 0] > 4) & (sc[:, 0] < 12) & (np.abs(sc[:, 2]) < 1) & (np.abs(sc[:, 1]) < 25)
        Rm, ph = sc[m, 0], np.radians(sc[m, 1])
        vRm, vpm = sc[m, 3], sc[m, 4]
        xvm = np.column_stack([Rm * np.cos(ph), Rm * np.sin(ph), sc[m, 2], vRm * np.cos(ph) - vpm * np.sin(ph), vRm * np.sin(ph) + vpm * np.cos(ph), sc[m, 5]])
        act = af(xvm, actions=True)
        sm, pm = RB.stats(act[:, 2] / L0, act[:, 0] / L0, vRm, RB.rweights(Rm), SB, L0)
        pb_m[lab] = pm
        r["band_inward"] = sm
        for b in ("CR", "4:1R", "OLR"):                                   # profile SHAPE agreement (mean-subtracted), as the earlier test
            ok = np.isfinite(pdd[b]) & np.isfinite(pm[b])
            r["band_inward"][b]["shape_corr_with_DR4"] = float(np.corrcoef(pdd[b][ok] - pdd[b][ok].mean(), pm[b][ok] - pm[b][ok].mean())[0, 1])
        r["band_profiles"] = {b: pm[b].tolist() for b in pm}
        r["stream_peaks"] = q                                         # per-R peaks (for the summary figure)
        r["vR_Lz_profile"] = mv.tolist()
        out["models"][lab] = r
        print(f"{lab}: halo mean Iphicles {r['halo_mean_iphicles']:+.1f} (rms {r['halo_rms_iphicles']:.1f}), Beret {r['halo_mean_beret']:+.1f} "
              f"(rms {r['halo_rms_beret']:.1f}); CR / OLR box {r['cr_box']:+.3f} / {r['olr_box']:+.3f} (DR4 {d_cr:+.3f} / {d_olr:+.3f}) | <v_R>(L_z): "
              f"corr {r['vR_Lz_corr']:+.2f}, mean offset {r['vR_Lz_mean_offset']:+.1f} | band inward fraction CR / 4:1R / OLR: "
              + " / ".join(f"{sm[b]['f_in_band']:.3f}" for b in ('CR', '4:1R', 'OLR')) + " (DR4 " + " / ".join(f"{sd[b]['f_in_band']:.3f}" for b in ('CR', '4:1R', 'OLR')) + ")"
              + "; profile shape corr " + " / ".join(f"{sm[b]['shape_corr_with_DR4']:+.2f}" for b in ('CR', '4:1R', 'OLR')), flush=True)
    print("DR4 <v_R>(L_z) sign changes:", np.round(out["DR4"]["vR_Lz_zero_crossings"], 0).tolist())
    for lab in prof_m:
        print(f"  {lab}: sign changes {np.round(out['models'][lab]['vR_Lz_zero_crossings'], 0).tolist()}")
    out["DR4"]["vR_Lz_profile"] = mvd.tolist()
    out["DR4"]["band_profiles"] = {b: pdd[b].tolist() for b in pdd}
    out["Lz_centres"], out["band_offsets"] = LZC.tolist(), RB.DEL.tolist()
    json.dump(out, open(RESULTS_DIR / "bar_plus_spiral_forward_comparisons.json", "w"), indent=1, default=float)
    # ---- figure
    fig, ax = plt.subplots(2, 3, figsize=(21, 11), layout="constrained")
    a = ax[0, 0]
    a.plot(dpk["R"], dpk["iphicles"], "o", color=INK, ms=8, label="Gaia DR4: Iphicles (CR)")
    a.plot(dpk["R"], dpk["beret"], "s", color=INK, ms=8, mfc="none", label="Gaia DR4: Beret (OLR)")
    for k, (lab, q) in enumerate(peaks_m.items()):
        dx = (k - 1) * 0.07
        a.errorbar(np.array(q["R"]) + dx, q["iphicles"], yerr=q["iphicles_err"], fmt="o", color=COL[lab], ms=6, capsize=2, label=lab)
        a.errorbar(np.array(q["R"]) + dx, q["beret"], yerr=q["beret_err"], fmt="s", color=COL[lab], ms=6, capsize=2, mfc="none")
    a.set(xlabel="R [kpc]", ylabel=r"$v_R$ of the inward stream peak [km s$^{-1}$]", title="(a) halo streams (0 < $L_z$ < 500), models scattered")
    a.legend(fontsize=9.5, loc="lower right")
    a = ax[0, 1]
    a.plot(LZC, mvd, color=INK, lw=2.6, label="Gaia DR4")
    for lab, mv in prof_m.items():
        a.plot(LZC, mv, color=COL[lab], lw=1.8, label=f"{lab} (corr {out['models'][lab]['vR_Lz_corr']:+.2f})")
    a.axhline(0, color="0.5", lw=0.8)
    a.set(xlabel=r"$L_z$ [kpc km s$^{-1}$]", ylabel=r"$\langle v_R \rangle$ [km s$^{-1}$]", xlim=(1000, 2900),
          title=r"(b) $\langle v_R \rangle(L_z)$, strip $|\phi-\phi_\odot|$ < 5°, $|z|$ < 0.5, 4 < R < 13 (models reweighted to DR4's R, $\phi$)")
    a.legend(fontsize=9.5, loc="lower left")
    a = ax[0, 2]
    bands = ("CR", "4:1R", "OLR")
    labs = ["Gaia DR4"] + list(out["models"])
    cl = [INK] + [COL[l] for l in out["models"]]
    for j, (lab, c) in enumerate(zip(labs, cl)):
        vals = [out["DR4"]["band_inward"][b]["f_in_band"] if lab == "Gaia DR4" else out["models"][lab]["band_inward"][b]["f_in_band"] for b in bands]
        xs = np.arange(len(bands)) + 0.2 * (j - 1.5)
        a.bar(xs, vals, width=0.19, color=c, edgecolor=INK, lw=0.6,
              label=lab if lab == "Gaia DR4" else f"{lab} (shape corr " + ", ".join(f"{out['models'][lab]['band_inward'][b]['shape_corr_with_DR4']:+.2f}" for b in bands) + ")")
        for x_, v_ in zip(xs, vals):
            a.text(x_, v_ + 0.008, f"{v_:.2f}", ha="center", fontsize=8.5)
    a.axhline(0.5, color="0.4", lw=1, ls="--")
    a.set(xticks=np.arange(len(bands)), ylim=(0.25, 0.8), ylabel="inward fraction inside the separatrix band",
          title="(c) $v_R$ sign inside the resonance bands (J$_R$/L$_{z,0}$ < 0.06)")
    a.set_xticklabels(bands, fontsize=12)
    a.legend(fontsize=8.5, loc="upper left")
    for a, b in zip(ax[1], bands):
        a.plot(RB.DEL, pdd[b], color=INK, lw=2.4, label="Gaia DR4")
        for lab, pm in pb_m.items():
            a.plot(RB.DEL, pm[b], color=COL[lab], lw=1.8, ls="--", label=lab)
        a.axhline(0.5, color="0.5", lw=0.8)
        a.axvline(0, color="0.5", lw=0.8)
        a.set(xlabel=r"$(L_z - L_{z,\mathrm{res}}(J_R)) / L_{z,0}$", ylabel=r"inward fraction", title=f"{b}: inward fraction across the band")
        a.legend(fontsize=9.5, loc="upper left")
    fig.suptitle(r"Forward test particles: adopted bar alone vs bar + slow m = 2 spiral (#69, #254) against Gaia DR4; every model scattered by the "
                 "matching DR4 sample's distance errors", fontsize=14)
    savefig(fig, "bar_plus_spiral_forward_comparisons_halo_chevrons_vR_wave_resonance_signs")


if __name__ == "__main__":
    main()
