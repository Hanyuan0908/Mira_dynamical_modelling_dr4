"""Is the remaining near/far asymmetry of the Mira v_R butterfly a height effect? Hypothesis (user, 2026-12-03): the far side of
the bar is observed mostly at larger |z| (extinction hides the plane there), and the v_R quadrupole amplitude is larger at
larger |z|, so the far-side amplitude comes out higher.

Data: the 6D Mira table with the adopted Sanders (2023) Milky Way PL relation (data/gaia_dr4_mira_6d_mira_lc_vlos_v1_sanders2023_mw_relation.csv),
R 1-4 kpc, |z| < 1 kpc, near side x < 0, far side x > 0.
1. |z| distributions of the near and far sides.
2. v_R m = 2 amplitude and node (fit of v_R against 1, cos 2phi, sin 2phi, cos 4phi, sin 4phi; node 45 deg behind the maximum,
   as test_dr4_mira_vR_quadrupole_vs_osarg.m2) in |z| bins, per side.
3. The far side reweighted to the near side's |z| distribution (0.1 kpc bins) and vice versa; weighted fits, 300 bootstraps.
4. Both sides restricted to the same |z| range.
Figure: figures/gaia_dr4_lpv/mira_vR_quadrupole_near_far_asymmetry_vs_height_sanders2023_mw_relation.png
Run: python scripts/test_mira_near_far_asymmetry_vs_height.py
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import DATA_DIR, ACCENT, INK_2, BLUE_RAMP, set_style, savefig

RNG = np.random.default_rng(31)
ZEDGES_W = np.arange(0, 1.0001, 0.1)


def quad(x, y, vx, vy, w=None):
    R = np.hypot(x, y)
    phi = np.arctan2(y, x)
    vR = (x * vx + y * vy) / R
    X = np.column_stack([np.ones_like(phi), np.cos(2 * phi), np.sin(2 * phi), np.cos(4 * phi), np.sin(4 * phi)])
    if w is not None:
        sw = np.sqrt(w)
        X, vR = X * sw[:, None], vR * sw
    a = np.linalg.lstsq(X, vR, rcond=None)[0]
    amp = np.hypot(a[1], a[2])
    node = (0.5 * np.degrees(np.arctan2(a[2], a[1])) - 45 + 90) % 180 - 90
    return amp, node


def fit(df, w=None, nboot=300):
    x, y, vx, vy = (df[c].to_numpy() for c in ["x", "y", "vx", "vy"])
    amp, node = quad(x, y, vx, vy, w)
    bs = []
    n = len(x)
    for _ in range(nboot):
        i = RNG.integers(0, n, n)
        bs.append(quad(x[i], y[i], vx[i], vy[i], None if w is None else w[i]))
    bs = np.array(bs)
    dn = (bs[:, 1] - node + 90) % 180 - 90
    return dict(N=n, amp=amp, amp_err=np.std(bs[:, 0]), node=node, node_err=np.std(dn))


def weights_to_match(z_from, z_to):
    """Per-star weights for sample z_from so its |z| histogram (0.1 kpc bins) matches z_to's."""
    h_from, _ = np.histogram(z_from, ZEDGES_W)
    h_to, _ = np.histogram(z_to, ZEDGES_W)
    ratio = np.where(h_from > 0, (h_to / h_to.sum()) / np.maximum(h_from / h_from.sum(), 1e-12), 0.0)
    k = np.clip(np.digitize(z_from, ZEDGES_W) - 1, 0, len(ratio) - 1)
    return ratio[k]


def main():
    s = pd.read_csv(DATA_DIR / "gaia_dr4_mira_6d_mira_lc_vlos_v1_sanders2023_mw_relation.csv")
    s = s[np.isfinite(s["d_kpc"]) & (s["d_kpc"] < 30)].copy()
    R = np.hypot(s["x"], s["y"])
    s = s[(R > 1) & (R < 4) & (s["z"].abs() < 1)].copy()
    s["az"] = s["z"].abs()
    near, far = s[s["x"] < 0], s[s["x"] > 0]
    print(f"R 1-4 kpc, |z| < 1 kpc: near {len(near):,}, far {len(far):,}")
    for lab, g in [("near", near), ("far", far)]:
        print(f"  {lab}: |z| percentiles 16/50/84 {np.percentile(g['az'], [16, 50, 84]).round(3)} kpc; fraction |z| < 0.25: {np.mean(g['az'] < 0.25):.3f}; "
              f"|b| median {np.median(np.abs(g['b'])):.2f} deg; heliocentric d median {np.median(g['d_kpc']):.2f} kpc")
    from scipy.stats import ks_2samp
    print(f"  KS test near vs far |z|: D {ks_2samp(near['az'], far['az']).statistic:.3f}, p {ks_2samp(near['az'], far['az']).pvalue:.2e}")

    zb = [(0, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 1.0)]
    rows = []
    print("\n2. v_R m = 2 per |z| bin (amplitude +- err @ node):")
    for lo, hi in zb:
        out = []
        for lab, g in [("all", s), ("near", near), ("far", far)]:
            gg = g[(g["az"] >= lo) & (g["az"] < hi)]
            q = fit(gg) if len(gg) >= 200 else dict(N=len(gg), amp=np.nan, amp_err=np.nan, node=np.nan, node_err=np.nan)
            rows.append((lo, hi, lab, q))
            out.append(f"{lab} {q['amp']:.1f} +- {q['amp_err']:.1f} @ {q['node']:+.0f} (N {q['N']:,})")
        print(f"   |z| {lo}-{hi}: " + "; ".join(out))

    print("\n3. |z|-matched comparison:")
    qn, qf = fit(near), fit(far)
    print(f"   as observed: near {qn['amp']:.1f} +- {qn['amp_err']:.1f} @ {qn['node']:+.0f}; far {qf['amp']:.1f} +- {qf['amp_err']:.1f} @ {qf['node']:+.0f}; "
          f"far/near {qf['amp'] / qn['amp']:.2f}")
    wf = weights_to_match(far["az"].to_numpy(), near["az"].to_numpy())
    qfw = fit(far, wf)
    print(f"   far reweighted to the near |z| distribution: far {qfw['amp']:.1f} +- {qfw['amp_err']:.1f} @ {qfw['node']:+.0f}; far/near {qfw['amp'] / qn['amp']:.2f} "
          f"(effective N {wf.sum() ** 2 / np.sum(wf ** 2):.0f})")
    wn = weights_to_match(near["az"].to_numpy(), far["az"].to_numpy())
    qnw = fit(near, wn)
    print(f"   near reweighted to the far |z| distribution: near {qnw['amp']:.1f} +- {qnw['amp_err']:.1f} @ {qnw['node']:+.0f}; far/near {qf['amp'] / qnw['amp']:.2f} "
          f"(effective N {wn.sum() ** 2 / np.sum(wn ** 2):.0f})")
    print("\n4. both sides in the same |z| range:")
    same = {}
    for lo, hi in [(0.25, 1.0), (0.4, 1.0), (0.0, 0.4)]:
        a_ = fit(near[(near["az"] >= lo) & (near["az"] < hi)])
        b_ = fit(far[(far["az"] >= lo) & (far["az"] < hi)])
        same[(lo, hi)] = (a_, b_)
        print(f"   |z| {lo}-{hi}: near {a_['amp']:.1f} +- {a_['amp_err']:.1f} @ {a_['node']:+.0f} (N {a_['N']:,}); far {b_['amp']:.1f} +- {b_['amp_err']:.1f} "
              f"@ {b_['node']:+.0f} (N {b_['N']:,}); far/near {b_['amp'] / a_['amp']:.2f}")

    # ---------- figure ----------
    set_style()
    fig, axs = plt.subplots(1, 3, figsize=(19, 5.8))
    ax = axs[0]
    bins = np.arange(0, 1.0001, 0.05)
    for lab, g, col in [("near side (x < 0)", near, BLUE_RAMP[5]), ("far side (x > 0)", far, ACCENT)]:
        ax.hist(g["az"], bins=bins, density=True, histtype="step", lw=2, color=col, label=f"{lab}: N {len(g):,}, median |z| {np.median(g['az']):.2f} kpc")
    ax.set_xlabel("|z| (kpc)")
    ax.set_ylabel("density")
    ax.set_title("(1) heights of the Miras at R 1–4 kpc", loc="left")
    ax.legend(fontsize=8)
    ax = axs[1]
    for lab, col, mk in [("all", "k", "s"), ("near", BLUE_RAMP[5], "v"), ("far", ACCENT, "^")]:
        r = [(0.5 * (lo + hi), q["amp"], q["amp_err"]) for lo, hi, l_, q in rows if l_ == lab]
        r = np.array(r)
        ax.errorbar(r[:, 0] + {"all": 0, "near": -0.015, "far": 0.015}[lab], r[:, 1], yerr=r[:, 2], color=col, marker=mk, ms=7, capsize=2, label=lab)
    ax.set_xlabel("|z| bin centre (kpc)")
    ax.set_ylabel(r"$\langle v_R\rangle$ m = 2 amplitude, R 1–4 kpc (km/s)")
    ax.set_title("(2) amplitude against height, per side", loc="left")
    ax.legend(fontsize=8)
    ax = axs[2]
    labs = ["as observed", "far → near |z|", "near → far |z|"] + [f"|z| {lo}–{hi}" for lo, hi in same]
    nv = [qn["amp"], qn["amp"], qnw["amp"]] + [same[k][0]["amp"] for k in same]
    ne = [qn["amp_err"], qn["amp_err"], qnw["amp_err"]] + [same[k][0]["amp_err"] for k in same]
    fv = [qf["amp"], qfw["amp"], qf["amp"]] + [same[k][1]["amp"] for k in same]
    fe = [qf["amp_err"], qfw["amp_err"], qf["amp_err"]] + [same[k][1]["amp_err"] for k in same]
    xs = np.arange(len(labs))
    ax.errorbar(xs - 0.08, nv, yerr=ne, color=BLUE_RAMP[5], marker="v", ms=8, ls="none", capsize=2, label="near (x < 0)")
    ax.errorbar(xs + 0.08, fv, yerr=fe, color=ACCENT, marker="^", ms=8, ls="none", capsize=2, label="far (x > 0)")
    for xx, a_, b_ in zip(xs, nv, fv):
        ax.text(xx, max(a_, b_) + 3, f"{b_ / a_:.2f}", ha="center", fontsize=8, color=INK_2)
    ax.set_xticks(xs)
    ax.set_xticklabels(labs, rotation=20, fontsize=8)
    ax.set_ylabel("m = 2 amplitude (km/s); numbers: far/near")
    ax.set_title("(3–4) near vs far at matched heights", loc="left")
    ax.legend(fontsize=8)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/mira_vR_quadrupole_near_far_asymmetry_vs_height_sanders2023_mw_relation")


if __name__ == "__main__":
    main()
