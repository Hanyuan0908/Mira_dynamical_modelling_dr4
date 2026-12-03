"""Is the Wesenheit W_KJK = Ks - 0.473 (J - Ks) really extinction free for the Miras? (User, 2026-12-03: test 1, the extinction
correction / circumstellar dust.)

W cancels extinction only if A_Ks / E(J - Ks) = 0.473 for the dust in front of (and around) each star. With a true ratio r, W keeps
(r - 0.473) E(J - Ks), and the distance is off by 10^(0.2 (r - 0.473) E). Toward the bulge r is quoted from about 0.43 (Alonso-Garcia+2017)
to 0.53 (Nishiyama+2009); circumstellar dust of long-period Miras need not follow the interstellar law at all.

Data: final catalogue (data/gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv; Galactic 6D sample; MW relation distances).
Colour excess E = (J - Ks)_obs - (J - Ks)_0(P), with (J - Ks)_0(P) the running median (0.05 dex) of the LMC O-rich Miras (Delta G >= 0.3,
Gaia-2MASS O-rich; calibrate_mira_pl_relation_lmc_dr4.load), clamped at the ends (the LMC is metal-poor: a constant intrinsic offset
for the MW does not matter for the tests below, which use trends in E).
1. E against period at fixed sky position (|l| < 10, 3 < |b| < 6 and 6 < |b| < 10): does E grow with period beyond the LMC intrinsic
   colour (circumstellar reddening)?
2. Parallax-free bulge test: KDE peak of d toward |l| < 4, 1 < |b| < 6 in E quartiles, for log P < 2.45 and >= 2.45.
3. Residual-coefficient scan: d' = d x 10^(-0.2 Delta E) for Delta = r - 0.473 in -0.10 ... +0.30; for each, the bulge-peak slope
   with E (ln peak per mag of E) and the v_R m = 2 near/far ratio (R 1-4 kpc, |z| < 1 kpc) for short, long and all periods.
4. The excess split into an interstellar part E_IS (median E of the log P < 2.4 Miras in the same HEALPix nside-16 cell; nside 8 if
   < 10 there) and a circumstellar remainder E_cs = E - E_IS; a separate coefficient Delta_cs scanned for E_cs only (0 ... 1.3), with the
   near/far ratios and the long-period bulge peak.
Figure: figures/gaia_dr4_lpv/mira_wesenheit_extinction_residual_colour_excess_bulge_peak_and_near_far.png
Run: python scripts/test_mira_extinction_residual_wesenheit.py
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import DATA_DIR, ACCENT, INK_2, BLUE_RAMP, set_style, savefig
from observe import to_galactocentric
from test_dr4_mira_vR_quadrupole_vs_osarg import m2
from dr4_lalpv_distance_error_model_for_pipeline import bulge_peak
from calibrate_mira_pl_relation_lmc_dr4 import load as load_lmc

DELTAS = [-0.10, -0.05, 0.0, 0.05, 0.10, 0.15, 0.20, 0.30]


def intrinsic_colour():
    lmc = load_lmc(0.3)
    jk = lmc["j_m"] - lmc["ks_m"]
    edges = np.arange(2.0, 2.901, 0.05)
    mid, med = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (lmc["logp"] >= lo) & (lmc["logp"] < hi)
        if m.sum() >= 15:
            mid.append(0.5 * (lo + hi))
            med.append(np.median(jk[m]))
    mid, med = np.array(mid), np.array(med)
    print("LMC O-rich intrinsic (J - Ks)_0 nodes: " + "; ".join(f"{a:.3f}: {b:.3f}" for a, b in zip(mid, med)))
    return lambda lp: np.interp(lp, mid, med)


def main():
    f = pd.read_csv(DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv", low_memory=False)
    s = f[f["in_galactic_6d_sample"]].copy()
    jk0 = intrinsic_colour()
    s["E"] = (s["j_m"] - s["ks_m"]) - jk0(s["logp"].to_numpy())
    s["L"] = ((s["l"] + 180) % 360) - 180
    s["absb"] = s["b"].abs()
    short, long_ = (s["logp"] < 2.45).to_numpy(), (s["logp"] >= 2.45).to_numpy()
    print(f"Galactic 6D Miras: {len(s):,}; E(J-Ks) percentiles 5/16/50/84/95: {np.percentile(s['E'], [5, 16, 50, 84, 95]).round(2)}")
    for lo, hi in [(0, 2), (2, 4), (4, 6), (6, 10), (10, 90)]:
        m = (s["absb"] >= lo) & (s["absb"] < hi)
        print(f"  |b| {lo}-{hi}: N {m.sum():,}; median E {np.median(s.loc[m, 'E']):.2f}")

    # 1. E vs period at fixed sky position
    print("\n1. median E by log P at fixed sky position (|l| < 10):")
    pe = [1.9, 2.2, 2.3, 2.4, 2.45, 2.5, 2.55, 2.6, 2.7, 3.1]
    erows = {}
    for lo, hi in [(3, 6), (6, 10)]:
        m = (s["L"].abs() < 10) & (s["absb"] >= lo) & (s["absb"] < hi)
        g = s[m]
        rows = []
        for b, q in g.groupby(pd.cut(g["logp"], pe), observed=True):
            if len(q) >= 30:
                rows.append((b.mid, np.median(q["E"]), 1.2533 * 1.4826 * np.median(np.abs(q["E"] - np.median(q["E"]))) / np.sqrt(len(q)), len(q)))
        erows[(lo, hi)] = np.array(rows)
        print(f"   {lo} < |b| < {hi}: " + "; ".join(f"{r[0]:.3f}: {r[1]:+.3f} +- {r[2]:.3f} [{int(r[3])}]" for r in rows))

    # 2 + 3. bulge peak vs E and the Delta scan
    blg = ((s["L"].abs() < 4) & (s["absb"] > 1) & (s["absb"] < 6)).to_numpy()
    res = []
    peak_tab = {}
    for D in DELTAS:
        d = s["d_kpc"].to_numpy() * 10 ** (-0.2 * D * s["E"].to_numpy())
        out = dict(D=D)
        for lab, pm in [("short", short), ("long", long_)]:
            m = blg & pm
            q = pd.DataFrame({"d": d[m], "E": s["E"].to_numpy()[m]})
            qe = np.percentile(q["E"], [0, 25, 50, 75, 100])
            pk = []
            for lo, hi in zip(qe[:-1], qe[1:]):
                mm = (q["E"] >= lo) & (q["E"] <= hi)
                p, e, n = bulge_peak(q.loc[mm, "d"])
                pk.append((np.median(q.loc[mm, "E"]), p, e, n))
            pk = np.array(pk)
            ok = np.isfinite(pk[:, 1])
            slope = np.polyfit(pk[ok, 0], np.log(pk[ok, 1]), 1, w=1 / np.maximum(pk[ok, 2] / pk[ok, 1], 1e-3))[0] if ok.sum() >= 3 else np.nan
            out[f"slope_{lab}"] = slope
            out[f"meanpeak_{lab}"] = np.nanmean(pk[:, 1])
            peak_tab[(D, lab)] = pk
        X, Y, Z, VX, VY, VZ = to_galactocentric(s["l"].to_numpy(), s["b"].to_numpy(), d, s["pml"].to_numpy(), s["pmb"].to_numpy(), s["v0"].to_numpy())
        g = pd.DataFrame({"x": X, "y": Y, "z": Z, "vx": VX, "vy": VY})
        for lab, pm in [("all", np.ones(len(s), bool)), ("short", short), ("long", long_)]:
            gg = g[pm]
            qn, qf = m2(gg[gg["x"] < 0], 1, 4, nboot=60), m2(gg[gg["x"] > 0], 1, 4, nboot=60)
            out[f"near_{lab}"], out[f"far_{lab}"], out[f"ratio_{lab}"] = qn["amp"], qf["amp"], qf["amp"] / qn["amp"]
            out[f"rerr_{lab}"] = out[f"ratio_{lab}"] * np.hypot(qn["amp_err"] / qn["amp"], qf["amp_err"] / qf["amp"])
        res.append(out)
        print(f"Delta {D:+.2f} (r = {0.473 + D:.3f}): bulge-peak slope d ln(peak)/dE short {out['slope_short']:+.3f}, long {out['slope_long']:+.3f}; "
              f"mean peak short {out['meanpeak_short']:.2f}, long {out['meanpeak_long']:.2f} kpc | far/near all {out['ratio_all']:.2f} +- {out['rerr_all']:.2f}, "
              f"short {out['ratio_short']:.2f} +- {out['rerr_short']:.2f}, long {out['ratio_long']:.2f} +- {out['rerr_long']:.2f}")
        if D == 0.0:
            for lab in ["short", "long"]:
                pk = peak_tab[(0.0, lab)]
                print(f"   Delta 0, {lab}: bulge peak by E quartile (median E: peak +- err [N]): " +
                      "; ".join(f"{r[0]:.2f}: {r[1]:.2f} +- {r[2]:.2f} [{int(r[3])}]" for r in pk))
    t = pd.DataFrame(res)

    # 4. split E into an interstellar part (median E of the log P < 2.4 Miras in the same HEALPix nside-16 cell, ~3.7 deg; nside 8 where
    #    the cell has < 10) and a circumstellar remainder E_cs = E - E_is; scan a separate coefficient for E_cs only.
    import healpy as hp
    eis = np.full(len(s), np.nan)
    for ns in (16, 8):
        pix = hp.ang2pix(ns, s["l"].to_numpy(), s["b"].to_numpy(), lonlat=True)
        ref = pd.Series(s["E"].to_numpy()[s["logp"].to_numpy() < 2.4]).groupby(pix[s["logp"].to_numpy() < 2.4])
        med, cnt = ref.median(), ref.size()
        ok_pix = cnt[cnt >= 10].index
        fill = np.isnan(eis) & np.isin(pix, ok_pix)
        eis[fill] = med.reindex(pix[fill]).to_numpy()
    s["E_is"], s["E_cs"] = eis, s["E"] - eis
    has = np.isfinite(s["E_cs"]).to_numpy()
    print(f"\n4. interstellar / circumstellar split: E_is defined for {has.sum():,} of {len(s):,}")
    for lab, pm in [("log P < 2.45", short), ("log P >= 2.45", long_)]:
        print(f"   {lab}: median E_cs {np.nanmedian(s.loc[pm, 'E_cs']):+.3f} (16-84% {np.nanpercentile(s.loc[pm, 'E_cs'], [16, 84]).round(2)}); median E_is {np.nanmedian(s.loc[pm, 'E_is']):.3f}")
    ecs_by_p = [(lo, hi, np.nanmedian(s.loc[(s['logp'] >= lo) & (s['logp'] < hi), 'E_cs'])) for lo, hi in zip(pe[:-1], pe[1:])]
    print("   median E_cs by log P: " + "; ".join(f"{lo}-{hi}: {v:+.3f}" for lo, hi, v in ecs_by_p))
    res_cs = []
    for Dc in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.3]:
        e_cs = np.where(has, s["E_cs"].to_numpy(), 0.0)
        d = s["d_kpc"].to_numpy() * 10 ** (-0.2 * Dc * e_cs)
        out = dict(Dc=Dc)
        X, Y, Z, VX, VY, VZ = to_galactocentric(s["l"].to_numpy(), s["b"].to_numpy(), d, s["pml"].to_numpy(), s["pmb"].to_numpy(), s["v0"].to_numpy())
        g = pd.DataFrame({"x": X, "y": Y, "z": Z, "vx": VX, "vy": VY})
        for lab, pm in [("all", np.ones(len(s), bool)), ("short", short), ("long", long_)]:
            gg = g[pm]
            qn, qf = m2(gg[gg["x"] < 0], 1, 4, nboot=60), m2(gg[gg["x"] > 0], 1, 4, nboot=60)
            out[f"ratio_{lab}"] = qf["amp"] / qn["amp"]
            out[f"rerr_{lab}"] = out[f"ratio_{lab}"] * np.hypot(qn["amp_err"] / qn["amp"], qf["amp_err"] / qf["amp"])
            out[f"near_{lab}"], out[f"far_{lab}"] = qn["amp"], qf["amp"]
        m = blg & long_ & has
        q = pd.DataFrame({"d": d[m], "E": s["E_cs"].to_numpy()[m]})
        qe = np.percentile(q["E"], [0, 25, 50, 75, 100])
        pk = np.array([(np.median(q.loc[(q["E"] >= lo) & (q["E"] <= hi), "E"]),) + tuple(bulge_peak(q.loc[(q["E"] >= lo) & (q["E"] <= hi), "d"])[:2])
                       for lo, hi in zip(qe[:-1], qe[1:])])
        okp = np.isfinite(pk[:, 1])
        out["slope_long_cs"] = np.polyfit(pk[okp, 0], np.log(pk[okp, 1]), 1)[0] if okp.sum() >= 3 else np.nan
        pkl = bulge_peak(d[blg & long_])[:2]
        pks = bulge_peak(d[blg & short])[:2]
        out["peak_long"], out["peak_short"] = pkl[0], pks[0]
        res_cs.append(out)
        print(f"   circumstellar coefficient Delta_cs {Dc:.1f} (A_K/E_cs = {0.473 + Dc:.2f}): far/near all {out['ratio_all']:.2f} +- {out['rerr_all']:.2f} "
              f"({out['near_all']:.1f}/{out['far_all']:.1f}), short {out['ratio_short']:.2f}, long {out['ratio_long']:.2f} +- {out['rerr_long']:.2f} "
              f"({out['near_long']:.1f}/{out['far_long']:.1f}); bulge peak long {out['peak_long']:.2f}, short {out['peak_short']:.2f} kpc; "
              f"long bulge-peak slope vs E_cs {out['slope_long_cs']:+.3f}; long peaks by E_cs quartile {np.round(pk[:, 1], 2)} at E_cs {np.round(pk[:, 0], 2)}")
    tc = pd.DataFrame(res_cs)

    set_style()
    fig, axs = plt.subplots(1, 5, figsize=(31, 5.8))
    ax = axs[0]
    for (lo, hi), col in zip(erows, [ACCENT, BLUE_RAMP[5]]):
        r = erows[(lo, hi)]
        ax.errorbar(r[:, 0], r[:, 1], yerr=r[:, 2], color=col, marker="o", capsize=2, label=f"|l| < 10°, {lo}° < |b| < {hi}°")
    ax.set_xlabel("log P (days)")
    ax.set_ylabel("median E(J−Ks) = (J−Ks) − (J−Ks)₀,LMC(P) (mag)")
    ax.set_title("(a) colour excess against period at fixed sky position", loc="left")
    ax.legend(fontsize=8)
    ax = axs[1]
    for lab, col in [("short", BLUE_RAMP[5]), ("long", ACCENT)]:
        pk = peak_tab[(0.0, lab)]
        ax.errorbar(pk[:, 0], pk[:, 1], yerr=pk[:, 2], color=col, marker="o", capsize=2, label=f"log P {'< 2.45' if lab == 'short' else '≥ 2.45'}")
    ax.axhspan(7.9, 8.0, color=INK_2, alpha=0.2, lw=0)
    ax.set_xlabel("median E(J−Ks) of the quartile (mag)")
    ax.set_ylabel("bulge peak, |l| < 4°, 1° < |b| < 6° (kpc)")
    ax.set_title("(b) bulge peak against colour excess (W with 0.473)", loc="left")
    ax.legend(fontsize=8)
    ax = axs[2]
    for lab, col in [("short", BLUE_RAMP[5]), ("long", ACCENT)]:
        ax.plot(0.473 + t["D"], t[f"slope_{lab}"], color=col, marker="o", label=f"log P {'< 2.45' if lab == 'short' else '≥ 2.45'}")
    ax.axhline(0, color=INK_2, lw=0.6)
    ax.axvspan(0.43, 0.53, color=INK_2, alpha=0.12, lw=0)
    ax.set_xlabel("assumed A_Ks / E(J−Ks) (0.473 = Wang & Chen 2019; grey: bulge literature range)")
    ax.set_ylabel("d ln(bulge peak) / dE (per mag)")
    ax.set_title("(c) bulge-peak trend with E, against the extinction ratio", loc="left")
    ax.legend(fontsize=8)
    ax = axs[3]
    for lab, col in [("all", "k"), ("short", BLUE_RAMP[5]), ("long", ACCENT)]:
        ax.errorbar(0.473 + t["D"], t[f"ratio_{lab}"], yerr=t[f"rerr_{lab}"], color=col, marker="o", capsize=2, label=lab)
    ax.axhline(1, color=INK_2, lw=0.6)
    ax.axvspan(0.43, 0.53, color=INK_2, alpha=0.12, lw=0)
    ax.set_xlabel("assumed A_Ks / E(J−Ks)")
    ax.set_ylabel("v_R m = 2 far / near, R 1–4 kpc, |z| < 1")
    ax.set_title("(d) near/far asymmetry against the extinction ratio", loc="left")
    ax.legend(fontsize=8)
    ax = axs[4]
    for lab, col in [("all", "k"), ("short", BLUE_RAMP[5]), ("long", ACCENT)]:
        ax.errorbar(0.473 + tc["Dc"], tc[f"ratio_{lab}"], yerr=tc[f"rerr_{lab}"], color=col, marker="o", capsize=2, label=lab)
    ax.axhline(1, color=INK_2, lw=0.6)
    ax.set_xlabel("A_K / E for the circumstellar excess only (interstellar part kept at 0.473)")
    ax.set_ylabel("v_R m = 2 far / near")
    ax.set_title("(e) near/far with a separate coefficient for the\ncircumstellar excess E_cs = E − E_IS(sky cell)", loc="left")
    ax.legend(fontsize=8)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/mira_wesenheit_extinction_residual_colour_excess_bulge_peak_and_near_far")


if __name__ == "__main__":
    main()
