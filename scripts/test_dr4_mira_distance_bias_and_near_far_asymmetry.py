"""Is the near/far asymmetry of the Mira v_R butterfly (far side 2.2x the near side, 2.6x at log P >= 2.45; PROGRESS 2026-12-03)
a distance bias? Sample: the 6D Mira table from the mira_lc RV release v1 (data/gaia_dr4_mira_6d_mira_lc_vlos_v1.csv), whose
distances are the ZS23 O-rich W_KJK relation (M_KJK = -7.53 - 4.05 (log P - 2.3) below log P 2.6, -8.75 - 6.99 (log P - 2.6)
above; W_KJK = Ks - 0.473 (J - Ks), single-epoch 2MASS, DR4 dominant period).

1. relation   Our distances against the DR3 Mira catalogue's own ZS23-pipeline distances (data/gaia_dr3_lpv_mira.csv:
              luminosity_distance), by log P; and with the DR3 period put into our relation, to separate period from relation.
2. parallax   DR4 parallax - tentative_parallax_bias against 1/d: median ln(d x parallax) (positive = distance too far) by log P,
              RUWE < 1.4, PREDICTED parallax_over_error (1/d)/sigma > 5, in PL-distance slices (the slicing itself biases the
              median, by about -5% at 2 kpc to +6% at 10 kpc in the LA-LPV injection test; compare periods at the SAME slice).
3. bulge      Parallax-free: KDE peak of d toward |l| < 4 deg, 3 < |b| < 8 deg (and 1 < |b| < 6) by log P bin. For an unbiased
              scale with ~15% errors the N-body bulge peaks at 7.9-8.0 kpc (LA-LPV entry, 2026-12-02).
4. rescale    Scale each log P bin's distances by the parallax factor exp(-median delta) or the bulge factor 8.0 / peak,
              recompute the 6D velocities, and the v_R m = 2 term on the near (x < 0) and far (x > 0) sides.

Figure: figures/gaia_dr4_lpv/dr4_mira_zs23_distance_bias_by_period_parallax_bulge_and_near_far_vR_quadrupole.png
Run: python scripts/test_dr4_mira_distance_bias_and_near_far_asymmetry.py
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import DATA_DIR, ACCENT, INK_2, BLUE_RAMP, set_style, savefig
from observe import to_galactocentric
from select_galactic_field_orich_miras_gaia_2mass import read_dr4_columns, m_kjk_zs23
from test_dr4_mira_vR_quadrupole_vs_osarg import m2
from dr4_lalpv_distance_error_model_for_pipeline import bulge_peak

SIX = DATA_DIR / "gaia_dr4_mira_6d_mira_lc_vlos_v1.csv"
LP_EDGES = [1.9, 2.2, 2.3, 2.4, 2.45, 2.5, 2.55, 2.6, 2.7, 3.1]
D_SLICES = [(2, 4), (4, 6), (6, 9), (9, 14)]
NB_PEAK = 8.0       # expected bulge peak for an unbiased scale (N-body with LA-LPV-like errors: 7.9-8.0)


def robust_sd(x):
    x = np.asarray(x, float)
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def lp_bins(s):
    return pd.cut(s["logp"], LP_EDGES)


def six_d(s, d):
    x, y, z, vx, vy, vz = to_galactocentric(s["l"].to_numpy(), s["b"].to_numpy(), d, s["pml"].to_numpy(), s["pmb"].to_numpy(),
                                            s["V0"].to_numpy())
    return pd.DataFrame({"x": x, "y": y, "z": z, "vx": vx, "vy": vy})


def main():
    s = pd.read_csv(SIX)
    s = s[np.isfinite(s["d_kpc"]) & (s["d_kpc"] < 30)].copy()
    s["source_id_dr4"] = s["source_id_dr4"].astype("Int64")
    print(f"6D Miras (v1, d < 30 kpc): {len(s):,}")

    # ---------- 1. relation ----------
    c = pd.read_csv(DATA_DIR / "gaia_dr3_lpv_mira.csv", usecols=["source_id", "period", "luminosity_distance", "luminosity_distance_err",
                                                                 "W_JKs"])
    c = c.rename(columns={"source_id": "dr3_source_id", "period": "period_dr3"})
    print(f"DR3 catalogue luminosity_distance percentiles 1/50/99: {np.nanpercentile(c['luminosity_distance'], [1, 50, 99]).round(2)}")
    k = s.merge(c, on="dr3_source_id", how="inner")
    k = k[np.isfinite(k["luminosity_distance"]) & (k["luminosity_distance"] > 0)]
    k["r_ours"] = np.log(k["d_kpc"] / k["luminosity_distance"])
    k["d_dr3p"] = 10 ** ((k["ks_m"] - 0.473 * (k["j_m"] - k["ks_m"]) - m_kjk_zs23(np.log10(k["period_dr3"]))) / 5 - 2)
    k["r_dr3p"] = np.log(k["d_dr3p"] / k["luminosity_distance"])
    k["dlogp"] = k["logp"] - np.log10(k["period_dr3"])
    print(f"\n1. ours vs DR3 catalogue luminosity_distance ({len(k):,} stars): ln(ours / catalogue) median {np.median(k['r_ours']):+.3f}, "
          f"robust sd {robust_sd(k['r_ours']):.3f}; with the DR3 period in our relation: median {np.median(k['r_dr3p']):+.3f}, robust sd "
          f"{robust_sd(k['r_dr3p']):.4f}; |log P_DR4 - log P_DR3| > 0.05: {np.mean(np.abs(k['dlogp']) > 0.05):.3f}")
    rel_rows = []
    for b, g in k.groupby(lp_bins(k), observed=True):
        rel_rows.append((b.mid, np.median(g["r_ours"]), np.median(g["r_dr3p"]), robust_sd(g["r_dr3p"]), len(g)))
        print(f"   log P {b}: N {len(g):5d}; ln(ours/cat) {np.median(g['r_ours']):+.3f}; same period ln(ours/cat) {np.median(g['r_dr3p']):+.4f} "
              f"(sd {robust_sd(g['r_dr3p']):.4f})")

    # ---------- 2. parallax ----------
    a = read_dr4_columns("gaiadr4_lpv_astrometry.fits", s["source_id_dr4"].dropna().astype(np.int64),
                         ["parallax", "parallax_error", "tentative_parallax_bias"]).rename(columns={"source_id": "source_id_dr4"})
    a["source_id_dr4"] = a["source_id_dr4"].astype("Int64")
    s = s.merge(a, on="source_id_dr4", how="left")
    s["plx"] = s["parallax"] - s["tentative_parallax_bias"]
    s["delta"] = np.log(np.clip(s["d_kpc"] * s["plx"], 1e-3, None))
    s["poe_pred"] = (1 / s["d_kpc"]) / s["parallax_error"]
    ok = (s["ruwe"] < 1.4) & np.isfinite(s["plx"]) & (s["poe_pred"] > 5)
    print(f"\n2. parallax test: RUWE < 1.4, predicted poe > 5: {ok.sum():,}; median tentative_parallax_bias {np.nanmedian(s['tentative_parallax_bias']):+.4f} mas")
    plx_rows = {}
    for lo, hi in D_SLICES:
        g0 = s[ok & (s["d_kpc"] >= lo) & (s["d_kpc"] < hi)]
        cells = []
        for b, g in g0.groupby(lp_bins(g0), observed=True):
            if len(g) >= 30:
                plx_rows.setdefault((lo, hi), []).append((b.mid, np.median(g["delta"]), 1.2533 * robust_sd(g["delta"]) / np.sqrt(len(g)), len(g)))
                cells.append(f"{b}: {np.median(g['delta']):+.3f} [{len(g)}]")
        print(f"   d {lo}-{hi} kpc (N {len(g0):,}): " + "; ".join(cells))
    # one factor per log P bin: median over d 2-14 (all slices pooled)
    pooled = s[ok & (s["d_kpc"] >= 2) & (s["d_kpc"] < 14)]
    fac_plx = {}
    for b, g in pooled.groupby(lp_bins(pooled), observed=True):
        if len(g) >= 30:
            fac_plx[b] = float(np.exp(-np.median(g["delta"])))
    print("   pooled d 2-14 kpc, factor exp(-median delta) per log P bin: " + "; ".join(f"{b}: {v:.3f}" for b, v in fac_plx.items()))

    # ---------- 3. bulge ----------
    L = ((s["l"] + 180) % 360) - 180
    blg = s[(L.abs() < 4) & (s["b"].abs() > 3) & (s["b"].abs() < 8)]
    blg2 = s[(L.abs() < 4) & (s["b"].abs() > 1) & (s["b"].abs() < 6)]
    fac_blg, blg_rows = {}, []
    print(f"\n3. bulge peak (KDE mode 4-13 kpc), |l| < 4: 3 < |b| < 8 N {len(blg):,}; 1 < |b| < 6 N {len(blg2):,}")
    for (b, g), (_, g2) in zip(blg.groupby(lp_bins(blg), observed=False), blg2.groupby(lp_bins(blg2), observed=False)):
        p, e, n = bulge_peak(g["d_kpc"])
        p2, e2, n2 = bulge_peak(g2["d_kpc"])
        blg_rows.append((b.mid, p, e, n, p2, e2, n2))
        if np.isfinite(p2):
            fac_blg[b] = NB_PEAK / p2
        print(f"   log P {b}: 3<|b|<8 peak {p:.2f} +- {e:.2f} (N {n}); 1<|b|<6 peak {p2:.2f} +- {e2:.2f} (N {n2})")

    # ---------- 4. rescale and the near/far quadrupole ----------
    print("\n4. v_R m = 2 at R 1-4 kpc, |z| < 1 kpc, near (x < 0) / far (x > 0):")
    cats = lp_bins(s)
    res = {}
    for lab, fac in [("ZS23 distances (as used)", None), ("rescaled per log P bin by DR4 parallaxes", fac_plx),
                     ("rescaled per log P bin by the bulge peak", fac_blg)]:
        if fac is None:
            d = s["d_kpc"].to_numpy()
        else:
            f = cats.map(lambda b: fac.get(b, 1.0)).astype(float).fillna(1.0).to_numpy()
            d = s["d_kpc"].to_numpy() * f
        g = six_d(s, d)
        out = {}
        for sub, msk in [("all", np.ones(len(s), bool)), ("log P < 2.45", (s["logp"] < 2.45).to_numpy()), ("log P >= 2.45", (s["logp"] >= 2.45).to_numpy())]:
            gg = g[msk]
            qa, qn, qf = m2(gg, 1, 4), m2(gg[gg["x"] < 0], 1, 4), m2(gg[gg["x"] > 0], 1, 4)
            out[sub] = (qa, qn, qf)
            print(f"   {lab}, {sub}: all {qa['amp']:.1f} +- {qa['amp_err']:.1f} @ {qa['node']:+.0f}; near {qn['amp']:.1f} +- {qn['amp_err']:.1f} @ "
                  f"{qn['node']:+.0f} (N {qn['N']:,}); far {qf['amp']:.1f} +- {qf['amp_err']:.1f} @ {qf['node']:+.0f} (N {qf['N']:,}); far/near "
                  f"{qf['amp'] / qn['amp']:.2f}")
        res[lab] = out

    # ---------- figure ----------
    set_style()
    fig, axs = plt.subplots(1, 4, figsize=(24, 5.8))
    ax = axs[0]
    rr = np.array(rel_rows)
    ax.plot(rr[:, 0], rr[:, 1], "o-", color=ACCENT, label="ours (DR4 period) / catalogue")
    ax.plot(rr[:, 0], rr[:, 2], "s--", color=BLUE_RAMP[5], label="ours with the DR3 period / catalogue")
    ax.axhline(0, color=INK_2, lw=0.6)
    ax.set_xlabel("log P")
    ax.set_ylabel("median ln(d / d_catalogue)")
    ax.set_title("(1) our relation vs the DR3 Mira catalogue's\nZS23 luminosity_distance", loc="left")
    ax.legend(fontsize=8)
    ax = axs[1]
    cols = [BLUE_RAMP[2], BLUE_RAMP[4], ACCENT, "k"]
    for (sl, rows), col in zip(plx_rows.items(), cols):
        r = np.array(rows)
        ax.errorbar(r[:, 0], r[:, 1], yerr=r[:, 2], color=col, marker="o", ms=5, capsize=2, label=f"d {sl[0]}–{sl[1]} kpc")
    ax.axhline(0, color=INK_2, lw=0.6)
    ax.set_xlabel("log P")
    ax.set_ylabel(r"median ln($d\,\varpi$) (positive: distance too far)")
    ax.set_title("(2) DR4 parallaxes, RUWE < 1.4, predicted ϖ/σ > 5", loc="left")
    ax.legend(fontsize=8)
    ax = axs[2]
    br = np.array(blg_rows, float)
    ax.errorbar(br[:, 0], br[:, 4], yerr=br[:, 5], color=ACCENT, marker="o", capsize=2, label="1° < |b| < 6°")
    ax.errorbar(br[:, 0] + 0.01, br[:, 1], yerr=br[:, 2], color=BLUE_RAMP[5], marker="s", capsize=2, label="3° < |b| < 8°")
    ax.axhspan(7.9, 8.0, color=INK_2, alpha=0.2, lw=0)
    ax.text(LP_EDGES[0] + 0.02, 8.02, "expected, unbiased scale (N-body)", fontsize=8, color=INK_2)
    ax.set_xlabel("log P")
    ax.set_ylabel("PL-distance peak toward the bulge, |l| < 4° (kpc)")
    ax.set_title("(3) bulge peak by period (no parallaxes)", loc="left")
    ax.legend(fontsize=8)
    ax = axs[3]
    labs = list(res)
    xs = np.arange(len(labs))
    for j, (sub, mk) in enumerate([("all", "o"), ("log P < 2.45", "s"), ("log P >= 2.45", "D")]):
        near = [res[l_][sub][1]["amp"] for l_ in labs]
        far = [res[l_][sub][2]["amp"] for l_ in labs]
        en = [res[l_][sub][1]["amp_err"] for l_ in labs]
        ef = [res[l_][sub][2]["amp_err"] for l_ in labs]
        ax.errorbar(xs + 0.12 * (j - 1), near, yerr=en, color=BLUE_RAMP[5], marker=mk, ls="none", capsize=2,
                    label=f"near (x < 0), {sub}")
        ax.errorbar(xs + 0.12 * (j - 1), far, yerr=ef, color=ACCENT, marker=mk, ls="none", capsize=2, label=f"far (x > 0), {sub}")
    ax.set_xticks(xs)
    ax.set_xticklabels(["ZS23 as used", "rescaled:\nparallaxes", "rescaled:\nbulge peak"])
    ax.set_ylabel(r"$\langle v_R\rangle$ m = 2 amplitude, R 1–4 kpc (km/s)")
    ax.set_title("(4) near vs far side after rescaling by period", loc="left")
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/dr4_mira_zs23_distance_bias_by_period_parallax_bulge_and_near_far_vR_quadrupole")


if __name__ == "__main__":
    main()
