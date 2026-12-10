"""Can the adopted model (Hunter+24, v_c x 1.026, Omega_b 32.91 today) reproduce the solar-neighbourhood halo chevrons for SOME bar
deceleration rate? (user, 2026-12-09: "Run a few test particle simulations with pattern speed of 32.9 as we find with different
deceleration rate, and see if one can match the solar neighbourhood halo chevron well")

Runs (solar_neighbourhood_resonances_test_particles.py, run_adopted_model_deceleration_scan.sh; hot disc + halo, Dillamore et al. 2025 DFs):
  constant bar (Omega_b 32.91 throughout; grown over 2, steady 4 kpc/(km/s));
  eta = 0.001, 0.002, 0.003 with the bar age fixed (present = t 7.072 kpc/(km/s); initial Omega_b 38.7, 47.1, 60 solved so that each
  reaches 32.91 then; Dillamore et al. 2024 eq. C3; bar length ~ Omega_0 / Omega_b(t)).
Direct comparison, NO offsets: the same peak finder (plot_solar_neighbourhood_resonances_data_vs_test_particles.stream_peaks) on the
simulation and on Gaia DR4 (0 < L_z < 500, |phi - phi_sun| < 15 deg, |z| < 2 kpc; DR4 zero-point corrected, parallax/error > 10).
Measures: mean (model - DR4) peak v_R (Iphicles R <= 8.5 as Dillamore; Beret all R); chi2 with both bootstrap errors (model: over
particles); chevron strength = inward fraction excess in the CR box (R 7-9, 120 < |v_R| < 200) and the OLR box (250-330).
Usage: python halo_chevrons_deceleration_scan_vs_dr4.py -> figures/halo_chevrons_deceleration_scan_adopted_model_vs_gaia_dr4.png,
       results/halo_chevrons_deceleration_scan_vs_dr4.{json,txt}
"""
import json

import numpy as np
from scipy.ndimage import gaussian_filter1d

import solar_neighbourhood_resonances_test_particles as tp
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
from common import RESULTS_DIR, set_style, savefig, INK, ACCENT, BLUE_RAMP

KEY = "hunter24_vcfit"
RUNS = [("constant bar", f"{KEY}_constant.npz", 0.0), ("η = 0.001", f"{KEY}_slowing_eta0.001.npz", 0.001),
        ("η = 0.002", f"{KEY}_slowing_eta0.002.npz", 0.002), ("η = 0.003", f"{KEY}_slowing.npz", 0.003)]
RB, VB = np.arange(5.5, 10.51, 0.25), np.arange(-420, 421, 10)


def box_excess(R, v, Rlo, Rhi, v1, v2):
    m = (R > Rlo) & (R < Rhi)
    neg, pos = np.sum(m & (v < -v1) & (v > -v2)), np.sum(m & (v > v1) & (v < v2))
    return (neg - pos) / max(neg + pos, 1)


def amap(R, v):
    h = gaussian_filter1d(np.histogram2d(R, v, bins=(RB, VB))[0], 1.0, axis=1)
    return (h - h[:, ::-1]) / np.maximum(h.sum(1, keepdims=True), 1)


def main(scatter=False):
    """scatter: scatter each model by the DR4 low-L_z sample's median fractional distance error vs distance (model_distance_error_scatter,
    sample 'fig6', its parallax/error > 10 cut applied to the scattered model) BEFORE the cuts (user, 2026-12-10)."""
    import matplotlib.pyplot as plt
    import model_distance_error_scatter as MS
    sfx = "_with_dr4_distance_errors" if scatter else ""
    set_style()
    C = np.load(P.CACHE)
    Rd, vd = C["f6_R"].astype(float), C["f6_vR"].astype(float)
    dpk = P.stream_peaks(Rd, vd, nboot=100)
    Rc = np.array(dpk["R"])
    use = {"iphicles": Rc <= 8.5, "beret": np.ones(len(Rc), bool)}
    out = {"DR4": dict(peaks=dpk, cr_box=box_excess(Rd, vd, 7, 9, 120, 200), olr_box=box_excess(Rd, vd, 7, 9, 250, 330))}
    panels = [("Gaia DR4", Rd, vd, None)]
    for lab, fn, eta in RUNS:
        p = tp.OUT / fn
        if not p.exists():
            print(f"{lab}: {fn} missing, skipped", flush=True)
            continue
        sim = np.load(p)
        rw = sim["rows"]
        pidv = sim["pid"]
        pre = sim["pop"] >= 1
        if scatter:
            Lz0 = rw[:, 0] * rw[:, 4]
            pre &= (Lz0 > -300) & (Lz0 < 800) & (np.abs(rw[:, 1]) < 20) & (np.abs(rw[:, 2]) < 2.5)   # superset before scattering
            rw2, kp = MS.scatter_rows(rw[pre], "fig6")
            rw, pidv = rw2[kp], pidv[pre][kp]
            pre = np.ones(len(rw), bool)
        Lz = rw[:, 0] * rw[:, 4]
        m = pre & (Lz > 0) & (Lz < 500) & (np.abs(rw[:, 1]) < 15) & (np.abs(rw[:, 2]) < 2)
        R, v = rw[m, 0].astype(float), rw[m, 3].astype(float)
        q = P.stream_peaks(R, v, pid=pidv[m], nboot=50)
        row = dict(eta=eta, omega_i=float(sim["omega_i"]) if "omega_i" in sim.files else None, n=int(m.sum()), peaks=q,
                   cr_box=box_excess(R, v, 7, 9, 120, 200), olr_box=box_excess(R, v, 7, 9, 250, 330))
        chi2 = 0.0
        for key in ("iphicles", "beret"):
            d = (np.array(q[key]) - np.array(dpk[key]))[use[key]]
            e2 = (np.array(q[f"{key}_err"]) ** 2 + np.array(dpk[f"{key}_err"]) ** 2)[use[key]]
            row[f"mean_offset_{key}"] = float(np.nanmean(d))
            row[f"rms_offset_{key}"] = float(np.sqrt(np.nanmean(d ** 2)))   # per-bin scatter: a noisy chevron can average to ~0
            chi2 += float(np.nansum(d ** 2 / np.maximum(e2, 1.0)))
            row[f"n_missing_{key}"] = int(np.sum(~np.isfinite(d)))
        row["chi2"] = chi2
        out[lab] = row
        panels.append((lab, R, v, q))
        print(f"{lab}: {m.sum():,} samples; mean (rms) model - DR4: Iphicles {row['mean_offset_iphicles']:+.1f} ({row['rms_offset_iphicles']:.1f}), "
              f"Beret {row['mean_offset_beret']:+.1f} ({row['rms_offset_beret']:.1f}) km/s; "
              f"chi2 {chi2:.1f} (13 peaks); CR box {row['cr_box']:+.3f} (DR4 {out['DR4']['cr_box']:+.3f}), OLR box {row['olr_box']:+.3f} "
              f"(DR4 {out['DR4']['olr_box']:+.3f})", flush=True)
    json.dump(out, open(RESULTS_DIR / f"halo_chevrons_deceleration_scan_vs_dr4{sfx}.json", "w"), indent=1, default=float)
    fig = plt.figure(figsize=(24, 10.8), layout="constrained")
    top, bot = fig.subfigures(2, 1, height_ratios=[1.12, 1.0])
    axm = top.subplots(1, len(panels), sharey=True)
    ims = []
    for a, (lab, R, v, q) in zip(axm, panels):
        A = amap(R, v)
        ims.append(a.imshow(A.T, origin="lower", aspect="auto", cmap="RdBu_r", vmin=-0.012, vmax=0.012, extent=[RB[0], RB[-1], VB[0], VB[-1]]))
        if q is not None:
            a.errorbar(q["R"], q["iphicles"], yerr=q["iphicles_err"], fmt="o", color=INK, ms=6, capsize=2, label="peaks (this run)")
            a.errorbar(q["R"], q["beret"], yerr=q["beret_err"], fmt="s", color=INK, ms=6, capsize=2, mfc="none")
        a.plot(dpk["R"], dpk["iphicles"], "o", color="#2a9d5c", ms=7, mfc="none", mew=1.8, label="Gaia DR4 peaks")
        a.plot(dpk["R"], dpk["beret"], "s", color="#2a9d5c", ms=7, mfc="none", mew=1.8)
        if q is None:
            ttl = "Gaia DR4\n(circles: Iphicles / CR; squares: Beret / OLR)"
        else:
            o = out[lab]
            ttl = (f"{lab}: model − DR4, mean (rms) [km s$^{{-1}}$]\nIphicles {o['mean_offset_iphicles']:+.1f} ({o['rms_offset_iphicles']:.0f}), "
                   f"Beret {o['mean_offset_beret']:+.1f} ({o['rms_offset_beret']:.0f})")
        a.set(xlabel="R [kpc]", xlim=(RB[0], RB[-1]), ylim=(-400, 40))
        a.set_title(ttl, fontsize=12)
        a.legend(fontsize=9.5, loc="upper left")
    axm[0].set_ylabel(r"$v_R$ [km s$^{-1}$]")
    top.colorbar(ims[0], ax=axm.tolist(), location="bottom", shrink=0.5, aspect=50, pad=0.02,
                 label=r"$[n(v_R) - n(-v_R)]$ / column total, smoothed 10 km s$^{-1}$ (same scale in every map)")
    axs = bot.subplots(1, 3)
    labs = [lab for lab, _, _ in RUNS if lab in out]
    x = np.arange(len(labs))
    xt = ["constant" if out[l]["eta"] == 0 else f"{out[l]['eta']:g}" for l in labs]
    cI, cB = ACCENT, BLUE_RAMP[5]
    for a, kind, yl, ttl in ((axs[0], "mean_offset", r"mean peak offset, model − DR4 [km s$^{-1}$]", "(a) mean offset of the stream peaks"),
                             (axs[1], "rms_offset", r"rms peak offset, model − DR4 [km s$^{-1}$]", "(b) per-bin scatter of the offset")):
        a.plot(x, [out[l][f"{kind}_iphicles"] for l in labs], "o-", color=cI, lw=2, ms=8, label=r"Iphicles (CR stream, $R \leq 8.5$ kpc)")
        a.plot(x, [out[l][f"{kind}_beret"] for l in labs], "s-", color=cB, lw=2, ms=8, label="Beret (OLR stream)")
        if kind == "mean_offset":
            a.axhline(0, color=INK, lw=1)
        else:
            a.set_ylim(0, 1.12 * max(max(out[l]["rms_offset_iphicles"], out[l]["rms_offset_beret"]) for l in labs))
        a.set(xticks=x, xticklabels=xt, xlabel=r"bar deceleration $\eta$ ($\Omega_b$ today 32.91)", ylabel=yl)
        a.set_title(ttl, fontsize=12)
        a.legend(fontsize=10, loc="upper left" if kind == "mean_offset" else "lower right")
    a = axs[2]
    a.plot(x, [out[l]["cr_box"] for l in labs], "o-", color=cI, lw=2, ms=8, label=r"CR box ($120 < |v_R| < 200$), model")
    a.plot(x, [out[l]["olr_box"] for l in labs], "s-", color=cB, lw=2, ms=8, label=r"OLR box ($250 < |v_R| < 330$), model")
    a.axhline(out["DR4"]["cr_box"], color=cI, lw=1.6, ls="--", label=f"CR box, Gaia DR4 ({out['DR4']['cr_box']:+.3f})")
    a.axhline(out["DR4"]["olr_box"], color=cB, lw=1.6, ls="--", label=f"OLR box, Gaia DR4 ({out['DR4']['olr_box']:+.3f})")
    a.axhline(0, color=INK, lw=1)
    a.set(xticks=x, xticklabels=xt, xlabel=r"bar deceleration $\eta$ ($\Omega_b$ today 32.91)",
          ylabel=r"chevron strength $(n_{in} - n_{out}) / (n_{in} + n_{out})$")
    a.set_title(r"(c) chevron strength at $7 < R < 9$ kpc", fontsize=12)
    a.legend(fontsize=9.5, loc="upper left")
    fig.suptitle(r"Halo chevrons ($0 < L_z < 500$, $|\phi - \phi_\odot|$ < 15°, $|z|$ < 2 kpc): adopted model ($v_c$ × 1.026, $\Omega_b$ 32.91 today, "
                 r"hot disc + halo) with different bar deceleration vs Gaia DR4" +
                 ("\nmodels scattered by the DR4 sample's median fractional distance error vs distance (median 5.7%) and cut at "
                  r"$\varpi/\sigma_\varpi$ > 10, as the data" if scatter else ""), fontsize=14)
    savefig(fig, f"halo_chevrons_deceleration_scan_adopted_model_vs_gaia_dr4{sfx}")


if __name__ == "__main__":
    import sys
    main(scatter="--distance-errors" in sys.argv)
