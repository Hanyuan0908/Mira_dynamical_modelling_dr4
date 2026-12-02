"""Is there a bar v_R quadrupole ("butterfly") in the DR4 O-rich Mira 6D sample, and are its radial velocities usable?

Samples:
  DR4 Miras  data/gaia_dr4_galactic_field_orich_mira_rv_6d.csv (dr4_orich_mira_rv_6d_phase_space.py 6d): 30,093 field
             O-rich candidates with a valid DR4 combined RV (minus the +7.0 km/s maser offset), ZS23 W_KJK distances.
             Split by external_apparent_grvs (< 11, 11-12, >= 12): the maser test found 76 / 33 / ~40 % good RVs.
  OSARGs     mock/osarg_zhang2024_observed_R8.hdf5 (make_osarg_data.py): the Zhang et al. 2024 LA-LPV sample with DR3
             RVs and PL distances, R < 8 kpc; its <v_R> quadrupole is what the dynamical fits use.
Tests:
  1. m = 2 term of <v_R>(phi), least squares with m = 0, 2, 4 (as make_animation_vR_quadrupole_correct_vs_wrong_potential
     .quadrupole), |z| < 1 kpc, in 1 < R < 4 kpc and in 1-kpc rings; amplitude and the node 45 deg behind the maximum
     (the bar major axis for a bar; the project's convention: about -26 deg for the MW-like bar, PROGRESS 2026-10-27);
     200 bootstrap resamples.
  1b. The same on matched footprints (DR4 Miras with G_RVS < 14): |b| >= 3 deg, |b| < 3 deg, near (x < 0) and far (x > 0)
     sides.
  1c. DR4 Miras (G_RVS < 14) by period (age proxy) and with every distance rescaled by 0.90-1.10 (PL zero point).
  2b. Coherent signal: bulge line-of-sight rotation slope (median v.n per 2-deg l bin, |l| < 10) per G_RVS bin vs OSARG.
     Random-replacement failures dilute it by (1 - failure fraction).
  2c. Rotation from proper motions only: far-minus-near-side median v.l in the bulge, DR4 Miras vs OSARG.
  2. Do the RVs carry large errors? In the bulge (R < 3 kpc, |z| < 1.5 kpc) the Galactocentric line-of-sight velocity
     v.n and the longitude velocity v.l (proper motion x distance) are compared per G_RVS bin, after subtracting the
     pooled median in 1-deg l bins (rotation). Proper motions do not depend on the RV: if the RVs of fainter stars are
     bad, only sigma(v.n) grows with G_RVS.
Figure: figures/gaia_dr4_lpv/dr4_mira_vR_quadrupole_test_vs_osarg_and_rv_error_by_grvs.png
Run: python scripts/test_dr4_mira_vR_quadrupole_vs_osarg.py
"""
import numpy as np
import pandas as pd
import h5py
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

from common import MOCK_DIR, DATA_DIR, ACCENT, INK_2, BLUE_RAMP, R0_KPC, set_style, savefig

CMAP_DIV = LinearSegmentedColormap.from_list("div", ["#1f5fbf", "#9ec5f4", "#f2f1ee", "#f4a582", "#b2182b"])
Z_CUT = 1.0
RINGS = [(1, 2), (2, 3), (3, 4), (4, 5)]
RNG = np.random.default_rng(20261202)


def robust_sd(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x))) if len(x) > 2 else np.nan


def load():
    m = pd.read_csv(DATA_DIR / "gaia_dr4_galactic_field_orich_mira_rv_6d.csv")
    m = m[m["d_kpc"] < 30].copy()
    with h5py.File(MOCK_DIR / "osarg_zhang2024_observed_R8.hdf5", "r") as f:
        o = pd.DataFrame({k: f[k][:].astype(np.float64) for k in ["x", "y", "z", "vx", "vy", "vz", "l", "b", "d"]})
    return m, o


def m2(df, rlo, rhi, nboot=200):
    R = np.hypot(df["x"], df["y"])
    s = df[(df["z"].abs() < Z_CUT) & (R > rlo) & (R < rhi)]
    x, y, vx, vy = (s[c].to_numpy() for c in ["x", "y", "vx", "vy"])
    R = np.hypot(x, y)
    phi = np.arctan2(y, x)
    vR = (x * vx + y * vy) / R
    X = np.column_stack([np.ones_like(phi), np.cos(2 * phi), np.sin(2 * phi), np.cos(4 * phi), np.sin(4 * phi)])

    def fit(idx):
        a = np.linalg.lstsq(X[idx], vR[idx], rcond=None)[0]
        amp = np.hypot(a[1], a[2])
        node = (0.5 * np.degrees(np.arctan2(a[2], a[1])) - 45 + 90) % 180 - 90
        return amp, node

    n = len(vR)
    if n < 50:
        return dict(N=n, amp=np.nan, amp_err=np.nan, node=np.nan, node_err=np.nan)
    amp, node = fit(np.arange(n))
    bs = np.array([fit(RNG.integers(0, n, n)) for _ in range(nboot)])
    dn = (bs[:, 1] - node + 90) % 180 - 90
    return dict(N=n, amp=amp, amp_err=np.std(bs[:, 0]), node=node, node_err=np.std(dn))


def los_and_l_velocity(df):
    l, b = np.radians(df["l"].to_numpy()), np.radians(df["b"].to_numpy())
    vx, vy, vz = (df[c].to_numpy() for c in ["vx", "vy", "vz"])
    v_n = vx * np.cos(b) * np.cos(l) + vy * np.cos(b) * np.sin(l) + vz * np.sin(b)
    v_l = -vx * np.sin(l) + vy * np.cos(l)
    return v_n, v_l


def main():
    m, o = load()
    g = m["external_apparent_grvs"]
    samples = {"OSARG (DR3 RVs, Zhang+24)": o, "DR4 Miras, all valid RV": m,
               "DR4 Miras, G_RVS < 11": m[g < 11], "DR4 Miras, G_RVS 11-12": m[(g >= 11) & (g < 12)],
               "DR4 Miras, G_RVS >= 12": m[g >= 12]}
    print(f"Test 1: m = 2 of <v_R>(phi), |z| < {Z_CUT} kpc, least squares (m = 0, 2, 4), 200 bootstraps; node = bar major axis "
          "for a bar (MW-like about -26 deg)")
    res = {}
    for name, df in samples.items():
        r14 = m2(df, 1, 4)
        rings = [m2(df, a, b, nboot=100) for a, b in RINGS]
        res[name] = (r14, rings)
        print(f"  {name}: R 1-4: N {r14['N']:,}, amplitude {r14['amp']:.1f} +- {r14['amp_err']:.1f} km/s, node {r14['node']:+.1f} "
              f"+- {r14['node_err']:.1f} deg | rings " + "; ".join(f"{a}-{b}: {q['amp']:.1f}+-{q['amp_err']:.1f} @ {q['node']:+.0f}"
                                                              for (a, b), q in zip(RINGS, rings)))

    print("\nTest 1b: matched footprints (DR4 Miras with G_RVS < 14): |b| >= 3 deg, |b| < 3 deg, near side x < 0, far side x > 0")
    m14 = m[g < 14]
    for lab, fo, fm in [("|b| >= 3", o["b"].abs() >= 3, m14["b"].abs() >= 3), ("|b| < 3", o["b"].abs() < 3, m14["b"].abs() < 3),
                        ("near side x < 0", o["x"] < 0, m14["x"] < 0), ("far side x > 0", o["x"] > 0, m14["x"] > 0),
                        ("all", o["x"] == o["x"], m14["x"] == m14["x"])]:
        qo, qm = m2(o[fo], 1, 4), m2(m14[fm], 1, 4)
        print(f"  {lab}: OSARG N {qo['N']:,} {qo['amp']:.1f} +- {qo['amp_err']:.1f} @ {qo['node']:+.0f} +- {qo['node_err']:.0f} | "
              f"DR4 Mira N {qm['N']:,} {qm['amp']:.1f} +- {qm['amp_err']:.1f} @ {qm['node']:+.0f} +- {qm['node_err']:.0f}")

    print("\nTest 1c: DR4 Miras (G_RVS < 14) split by period (age proxy), and with all distances rescaled (systematic PL zero point)")
    for lo, hi in [(1.9, 2.3), (2.3, 2.45), (2.45, 2.6), (2.6, 3.0)]:
        q = m2(m14[(m14["logp"] >= lo) & (m14["logp"] < hi)], 1, 4)
        print(f"  log P {lo}-{hi}: N {q['N']:,}; {q['amp']:.1f} +- {q['amp_err']:.1f} km/s @ {q['node']:+.0f} +- {q['node_err']:.0f} deg")
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from observe import to_galactocentric
    for f in [0.90, 0.95, 1.00, 1.05, 1.10]:
        x, y, z, vx, vy, vz = to_galactocentric(m14["l"].to_numpy(), m14["b"].to_numpy(), f * m14["d_kpc"].to_numpy(),
                                                m14["pml"].to_numpy(), m14["pmb"].to_numpy(), m14["v_los"].to_numpy())
        q = m2(pd.DataFrame({"x": x, "y": y, "z": z, "vx": vx, "vy": vy}), 1, 4)
        print(f"  distances x {f:.2f}: N {q['N']:,}; {q['amp']:.1f} +- {q['amp_err']:.1f} km/s @ {q['node']:+.0f} +- {q['node_err']:.0f} deg")

    print("\nTest 2: bulge R < 3 kpc, |z| < 1.5 kpc; robust sd of v.n (line of sight) and v.l (proper motion), after the "
          "pooled median per 1-deg l bin")
    Rm = np.hypot(m["x"], m["y"])
    bul = m[(Rm < 3) & (m["z"].abs() < 1.5)].copy()
    bul["v_n"], bul["v_l"] = los_and_l_velocity(bul)
    lb = np.floor(np.where(bul["l"] > 180, bul["l"] - 360, bul["l"]))
    for c in ["v_n", "v_l"]:
        bul[f"{c}_res"] = bul[c] - bul.groupby(lb)[c].transform("median")
    gb = bul["external_apparent_grvs"]
    t2 = []
    for lo, hi in [(-9, 10), (10, 11), (11, 11.5), (11.5, 12), (12, 12.5), (12.5, 13), (13, 14), (14, 99)]:
        s = bul[(gb >= lo) & (gb < hi)]
        if len(s) < 30:
            continue
        row = dict(grvs=f"{lo}-{hi}", mid=(max(lo, 9) + min(hi, 14.5)) / 2, N=len(s), sd_n=robust_sd(s["v_n_res"]),
                   sd_l=robust_sd(s["v_l_res"]), d_med=s["d_kpc"].median(), logp_med=s["logp"].median(),
                   frac_n_gt_300=np.mean(np.abs(s["v_n_res"]) > 300), frac_l_gt_300=np.mean(np.abs(s["v_l_res"]) > 300))
        t2.append(row)
        print(f"  G_RVS {row['grvs']}: N {row['N']:5,}; sd(v.n) {row['sd_n']:6.1f}, sd(v.l) {row['sd_l']:6.1f} km/s; "
              f"|res| > 300: v.n {100 * row['frac_n_gt_300']:.1f}%, v.l {100 * row['frac_l_gt_300']:.1f}%; d median {row['d_med']:.1f} kpc, "
              f"log P median {row['logp_med']:.2f}")
    t2 = pd.DataFrame(t2)
    ob = o[(np.hypot(o["x"], o["y"]) < 3) & (o["z"].abs() < 1.5)].copy()
    ob["v_n"], ob["v_l"] = los_and_l_velocity(ob)
    lbo = np.floor(np.where(ob["l"] > 180, ob["l"] - 360, ob["l"]))
    for c in ["v_n", "v_l"]:
        ob[f"{c}_res"] = ob[c] - ob.groupby(lbo)[c].transform("median")
    print(f"  OSARG same region: N {len(ob):,}; sd(v.n) {robust_sd(ob['v_n_res']):.1f}, sd(v.l) {robust_sd(ob['v_l_res']):.1f} km/s")

    # Test 2b: coherent signal. Random-replacement RV failures (benchmark: failed valid RVs uncorrelated with the maser,
    # spread ~90 km/s) leave the dispersion unchanged but dilute coherent signals by (1 - f). Bulge line-of-sight rotation:
    # slope of the median v.n per 2-deg l bin, |l| < 10 deg, R < 3 kpc, |z| < 1.5 kpc, 200 bootstraps.
    def los_slope(df, nboot=200):
        d = df[(np.hypot(df["x"], df["y"]) < 3) & (df["z"].abs() < 1.5)].copy()
        d["v_n"], _ = los_and_l_velocity(d)
        ll = np.where(d["l"] > 180, d["l"] - 360, d["l"])
        d = d[np.abs(ll) < 10]
        ll = ll[np.abs(ll) < 10]
        edges = np.arange(-10, 10.01, 2.0)

        def sl(idx):
            lv, vv = ll[idx], d["v_n"].to_numpy()[idx]
            k = np.digitize(lv, edges) - 1
            mids, meds = [], []
            for j in range(len(edges) - 1):
                if np.sum(k == j) >= 15:
                    mids.append(0.5 * (edges[j] + edges[j + 1])); meds.append(np.median(vv[k == j]))
            return np.polyfit(mids, meds, 1)[0] if len(mids) >= 4 else np.nan

        n = len(d)
        s0 = sl(np.arange(n))
        bs = [sl(RNG.integers(0, n, n)) for _ in range(nboot)]
        return n, s0, np.nanstd(bs)
    print("\nTest 2b: bulge line-of-sight rotation, slope of median v.n vs l (km/s per deg), |l| < 10, R < 3, |z| < 1.5")
    n0, s_o, e_o = los_slope(o)
    print(f"  OSARG: N {n0:,}; slope {s_o:.2f} +- {e_o:.2f}")
    for lab, msk in [("all < 14", g < 14), ("< 11", g < 11), ("11-12", (g >= 11) & (g < 12)), ("12-14", (g >= 12) & (g < 14)), (">= 14", g >= 14)]:
        n1, s1, e1 = los_slope(m[msk])
        print(f"  DR4 Miras G_RVS {lab}: N {n1:,}; slope {s1:.2f} +- {e1:.2f}; ratio to OSARG {s1 / s_o:.2f} +- {np.hypot(e1 / s_o, s1 * e_o / s_o ** 2):.2f}")

    # Test 2c: rotation from proper motions only (no RV): far minus near side median v.l, |l| < 5, R < 3, |z| < 1.5
    def pm_rotation(df, nboot=200):
        d = df[(np.hypot(df["x"], df["y"]) < 3) & (df["z"].abs() < 1.5)].copy()
        _, d["v_l"] = los_and_l_velocity(d)
        ll = np.where(d["l"] > 180, d["l"] - 360, d["l"])
        d = d[np.abs(ll) < 5]
        far, near = d.loc[d["x"] > 0.5, "v_l"].to_numpy(), d.loc[d["x"] < -0.5, "v_l"].to_numpy()
        s0 = np.median(far) - np.median(near)
        bs = [np.median(far[RNG.integers(0, len(far), len(far))]) - np.median(near[RNG.integers(0, len(near), len(near))]) for _ in range(nboot)]
        return len(far), len(near), s0, np.std(bs)
    print("\nTest 2c: rotation from proper motions only: median v.l (far side x > 0.5) - (near side x < -0.5), |l| < 5, R < 3, |z| < 1.5")
    nf, nn, r_o, e_o2 = pm_rotation(o)
    print(f"  OSARG: far {nf:,} / near {nn:,}; difference {r_o:.1f} +- {e_o2:.1f} km/s")
    for lab, msk in [("all < 14", g < 14), ("< 11", g < 11), ("11-12", (g >= 11) & (g < 12)), ("12-14", (g >= 12) & (g < 14))]:
        nf, nn, r1, e1 = pm_rotation(m[msk])
        print(f"  DR4 Miras G_RVS {lab}: far {nf:,} / near {nn:,}; difference {r1:.1f} +- {e1:.1f} km/s; ratio to OSARG {r1 / r_o:.2f} +- "
              f"{np.hypot(e1 / r_o, r1 * e_o2 / r_o ** 2):.2f}")

    # ---------------- figure ----------------
    set_style()
    fig, axs = plt.subplots(2, 3, figsize=(20.0, 12.5))
    e = np.arange(-6, 6.01, 0.5)
    for ax, name in zip([axs[0, 0], axs[0, 1], axs[0, 2]], ["OSARG (DR3 RVs, Zhang+24)", "DR4 Miras, G_RVS < 11", "DR4 Miras, G_RVS 11-12"]):
        df = samples[name]
        s = df[df["z"].abs() < Z_CUT]
        vR = (s["x"] * s["vx"] + s["y"] * s["vy"]) / np.hypot(s["x"], s["y"])
        ix, iy = np.digitize(s["x"], e) - 1, np.digitize(s["y"], e) - 1
        ok = (ix >= 0) & (ix < len(e) - 1) & (iy >= 0) & (iy < len(e) - 1)
        gg = pd.DataFrame({"i": ix[ok], "j": iy[ok], "v": vR.to_numpy()[ok]}).groupby(["i", "j"])["v"]
        mp = np.full((len(e) - 1, len(e) - 1), np.nan)
        for (i, j), v in gg:
            if len(v) >= 15:
                mp[i, j] = v.mean()
        im = ax.pcolormesh(e, e, mp.T, cmap=CMAP_DIV, vmin=-60, vmax=60, rasterized=True)
        t = np.radians(-26)
        ax.plot([-5 * np.cos(t), 5 * np.cos(t)], [-5 * np.sin(t), 5 * np.sin(t)], color="k", lw=0.8, ls="--", label="bar major axis, −26°")
        ax.plot([-6, 0], [0, 0], color=INK_2, lw=0.6, ls=":", label="Sun–GC line")
        ax.plot(0, 0, marker="+", ms=12, color="k", mew=1.5, ls="none")
        q = res[name][0]
        ax.set_title(f"{'abc'[[axs[0, 0], axs[0, 1], axs[0, 2]].index(ax)]}) {name}, |z| < 1 kpc\nmean v_R per 0.5 kpc (≥ 15 stars); "
                     f"m = 2 at R 1–4: {q['amp']:.1f} ± {q['amp_err']:.1f} km/s, node {q['node']:+.0f} ± {q['node_err']:.0f}°", loc="left")
        ax.set_xlim(e[0], e[-1]); ax.set_ylim(e[0], e[-1]); ax.set_aspect("equal")
        ax.set_xlabel("x (kpc)"); ax.set_ylabel("y (kpc)")
        ax.legend(loc="lower left", fontsize=8)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label=r"mean $v_R$ (km/s)")
    cols = {"OSARG (DR3 RVs, Zhang+24)": "k", "DR4 Miras, all valid RV": BLUE_RAMP[4], "DR4 Miras, G_RVS < 11": BLUE_RAMP[6],
            "DR4 Miras, G_RVS 11-12": ACCENT, "DR4 Miras, G_RVS >= 12": "#b9b8b3"}
    mids = [0.5 * (a + b) for a, b in RINGS]
    for k, (ax, key, lab) in enumerate([(axs[1, 0], "amp", "m = 2 amplitude of ⟨v_R⟩ (km/s)"), (axs[1, 1], "node", "node angle (deg)")]):
        for j, (name, (r14, rings)) in enumerate(res.items()):
            y = [q[key] for q in rings]
            ye = [q[f"{key}_err"] for q in rings]
            ax.errorbar(np.array(mids) + 0.06 * (j - 2), y, yerr=ye, fmt="o-", ms=5, capsize=3, color=cols[name], label=name)
        ax.set_xlabel("ring R (kpc), |z| < 1 kpc"); ax.set_ylabel(lab)
        if key == "node":
            ax.axhline(-26, color="k", lw=0.8, ls="--"); ax.axhline(0, color=INK_2, lw=0.6, ls=":")
            ax.set_ylim(-90, 90)
            ax.text(4.6, -24, "bar (−26°)", fontsize=8); ax.text(4.6, 2, "Sun–GC line", fontsize=8, color=INK_2)
        ax.legend(loc="upper left" if key == "amp" else "lower left", fontsize=8)
    axs[1, 0].set_title("(d) m = 2 amplitude per ring (bootstrap errors)", loc="left")
    axs[1, 1].set_title("(e) quadrupole node per ring", loc="left")
    ax = axs[1, 2]
    ax.plot(t2["mid"], t2["sd_n"], "o-", color=ACCENT, label="line of sight, v·n (uses the RV)")
    ax.plot(t2["mid"], t2["sd_l"], "s-", color=BLUE_RAMP[5], label="longitude, v·l (proper motion × distance)")
    ax.axhline(robust_sd(ob["v_n_res"]), color=ACCENT, lw=0.8, ls="--", label="OSARG v·n, same region")
    ax.axhline(robust_sd(ob["v_l_res"]), color=BLUE_RAMP[5], lw=0.8, ls="--", label="OSARG v·l, same region")
    for _, rw in t2.iterrows():
        ax.text(rw["mid"], 5, f"{rw['N']:,}", ha="center", fontsize=7, color=INK_2)
    ax.set_xlabel("G_RVS (external_apparent_grvs) bin centre"); ax.set_ylabel("robust σ after the l-bin median (km/s)")
    ax.set_ylim(0, max(250, np.nanmax(t2["sd_n"]) * 1.1))
    ax.set_title("(f) bulge (R < 3, |z| < 1.5 kpc): velocity dispersion by G_RVS", loc="left")
    ax.legend(loc="upper left", fontsize=8)
    fig.text(0.01, -0.01, "DR4: field O-rich Mira candidates with a valid DR4 combined RV (maser offset removed), ZS23 W_KJK distances. "
             "OSARG: Zhang et al. 2024 LA-LPVs, DR3 RVs, R < 8 kpc. Node = 45° behind the m = 2 maximum.", fontsize=8, color=INK_2)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/dr4_mira_vR_quadrupole_test_vs_osarg_and_rv_error_by_grvs")


if __name__ == "__main__":
    main()
