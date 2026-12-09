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


def main():
    import matplotlib.pyplot as plt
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
        Lz = rw[:, 0] * rw[:, 4]
        m = (sim["pop"] >= 1) & (Lz > 0) & (Lz < 500) & (np.abs(rw[:, 1]) < 15) & (np.abs(rw[:, 2]) < 2)
        R, v = rw[m, 0].astype(float), rw[m, 3].astype(float)
        q = P.stream_peaks(R, v, pid=sim["pid"][m], nboot=50)
        row = dict(eta=eta, omega_i=float(sim["omega_i"]) if "omega_i" in sim.files else None, n=int(m.sum()), peaks=q,
                   cr_box=box_excess(R, v, 7, 9, 120, 200), olr_box=box_excess(R, v, 7, 9, 250, 330))
        chi2 = 0.0
        for key in ("iphicles", "beret"):
            d = (np.array(q[key]) - np.array(dpk[key]))[use[key]]
            e2 = (np.array(q[f"{key}_err"]) ** 2 + np.array(dpk[f"{key}_err"]) ** 2)[use[key]]
            row[f"mean_offset_{key}"] = float(np.nanmean(d))
            chi2 += float(np.nansum(d ** 2 / np.maximum(e2, 1.0)))
            row[f"n_missing_{key}"] = int(np.sum(~np.isfinite(d)))
        row["chi2"] = chi2
        out[lab] = row
        panels.append((lab, R, v, q))
        print(f"{lab}: {m.sum():,} samples; mean model - DR4: Iphicles {row['mean_offset_iphicles']:+.1f}, Beret {row['mean_offset_beret']:+.1f} km/s; "
              f"chi2 {chi2:.1f} (13 peaks); CR box {row['cr_box']:+.3f} (DR4 {out['DR4']['cr_box']:+.3f}), OLR box {row['olr_box']:+.3f} "
              f"(DR4 {out['DR4']['olr_box']:+.3f})", flush=True)
    json.dump(out, open(RESULTS_DIR / "halo_chevrons_deceleration_scan_vs_dr4.json", "w"), indent=1, default=float)
    n = len(panels) + 1
    ncol = 3
    nrow = int(np.ceil(n / ncol))
    fig, ax = plt.subplots(nrow, ncol, figsize=(19, 5.6 * nrow), layout="constrained", squeeze=False)
    axf = ax.ravel()
    for a in axf[n:]:
        a.set_axis_off()
    ims = []
    for a, (lab, R, v, q) in zip(axf, panels):
        A = amap(R, v)
        ims.append(a.imshow(A.T, origin="lower", aspect="auto", cmap="RdBu_r", vmin=-0.012, vmax=0.012, extent=[RB[0], RB[-1], VB[0], VB[-1]]))
        if q is not None:
            a.errorbar(q["R"], q["iphicles"], yerr=q["iphicles_err"], fmt="o", color=INK, ms=6, capsize=2, label="peaks (this run)")
            a.errorbar(q["R"], q["beret"], yerr=q["beret_err"], fmt="s", color=INK, ms=6, capsize=2, mfc="none")
        a.plot(dpk["R"], dpk["iphicles"], "o", color="#2a9d5c", ms=7, mfc="none", mew=1.8, label="Gaia DR4 peaks")
        a.plot(dpk["R"], dpk["beret"], "s", color="#2a9d5c", ms=7, mfc="none", mew=1.8)
        ttl = lab if q is None else (f"{lab}: Iphicles {out[lab]['mean_offset_iphicles']:+.1f}, Beret {out[lab]['mean_offset_beret']:+.1f} km/s, "
                                     f"$\\chi^2$ {out[lab]['chi2']:.0f}")
        a.set(xlabel="R [kpc]", ylabel=r"$v_R$ [km s$^{-1}$]", xlim=(RB[0], RB[-1]), ylim=(-400, 40))
        a.set_title(ttl, fontsize=12)
        a.legend(fontsize=9.5, loc="upper left")
    a = axf[len(panels)]
    rows = [(out[lab]["eta"], out[lab]) for lab, _, _ in RUNS if lab in out]
    et = np.array([r[0] for r in rows])
    a.plot(et, [r[1]["mean_offset_iphicles"] for r in rows], "o-", color=ACCENT, lw=2, label="Iphicles (CR stream), mean model − DR4")
    a.plot(et, [r[1]["mean_offset_beret"] for r in rows], "s-", color=BLUE_RAMP[5], lw=2, label="Beret (OLR stream), mean model − DR4")
    a.axhline(0, color=INK, lw=1)
    a.set(xlabel=r"bar deceleration rate $\eta$ ($\Omega_b$ today 32.91, bar age fixed)", ylabel=r"mean peak offset [km s$^{-1}$]")
    a.legend(fontsize=10, loc="upper center", bbox_to_anchor=(0.5, -0.16), frameon=False)
    a.set_title("which deceleration matches?", fontsize=12)
    fig.colorbar(ims[0], ax=axf[:len(panels)].tolist(), location="bottom", shrink=0.6, aspect=40, pad=0.01,
                 label=r"$[n(v_R) - n(-v_R)]$ / column total, smoothed 10 km s$^{-1}$")
    fig.suptitle(r"Halo chevrons ($0 < L_z < 500$): adopted model ($v_c$ × 1.026, $\Omega_b$ 32.91) with different bar deceleration vs Gaia DR4", fontsize=14)
    savefig(fig, "halo_chevrons_deceleration_scan_adopted_model_vs_gaia_dr4")


if __name__ == "__main__":
    main()
