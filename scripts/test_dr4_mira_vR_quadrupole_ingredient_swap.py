"""Which ingredient changes the bar v_R quadrupole of the Miras between Gaia DR3 and DR4: RV, proper motion or distance?

Common sample: stars in BOTH the DR3 Mira catalogue (data/gaia_dr3_lpv_mira.csv: DR3 radial_velocity, pmra, pmdec,
luminosity_distance) and the DR4 6D table (data/gaia_dr4_galactic_field_orich_mira_rv_6d.csv: valid DR4 combined RV
minus the +7.0 km/s maser offset, DR4 proper motion, ZS23 W_KJK distance), matched by DR3 source_id, with a finite
DR3 RV.
Ingredient-by-ingredient comparison: DR4 - DR3 RV, proper motion and distance ratio.
Quadrupole: <v_R>(phi) m = 2 term (least squares, m = 0, 2, 4), 1 < R < 4 kpc, |z| < 1 kpc, as in
test_dr4_mira_vR_quadrupole_vs_osarg.py, for every combination of {RV, PM, distance} from {DR3, DR4} (8 variants),
with 200 bootstrap resamples. Positions: DR3 l, b for every variant (sub-arcsecond differences do not matter).
Frame: observe.to_galactocentric (R0 8.122 kpc, z_sun 20.8 pc, v_sun (12.9, 245.6, 7.78) km/s).
Figure: figures/gaia_dr4_lpv/dr3_vs_dr4_mira_vR_quadrupole_ingredient_swap.png
Run: python scripts/test_dr4_mira_vR_quadrupole_ingredient_swap.py
"""
import itertools

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from astropy.coordinates import SkyCoord
import astropy.units as u

from common import DATA_DIR, ACCENT, INK_2, BLUE_RAMP, set_style, savefig
from observe import to_galactocentric

CMAP_DIV = LinearSegmentedColormap.from_list("div", ["#1f5fbf", "#9ec5f4", "#f2f1ee", "#f4a582", "#b2182b"])
RNG = np.random.default_rng(20261202)


def robust_sd(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x))) if len(x) > 2 else np.nan


def galactic_pm(ra, dec, pmra, pmdec):
    c = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, pm_ra_cosdec=pmra * u.mas / u.yr, pm_dec=pmdec * u.mas / u.yr).galactic
    return c.pm_l_cosb.to_value(u.mas / u.yr), c.pm_b.to_value(u.mas / u.yr)


def m2(x, y, z, vx, vy, nboot=200, rlo=1.0, rhi=4.0, zcut=1.0):
    R = np.hypot(x, y)
    s = (np.abs(z) < zcut) & (R > rlo) & (R < rhi)
    phi = np.arctan2(y[s], x[s])
    vR = (x[s] * vx[s] + y[s] * vy[s]) / R[s]
    X = np.column_stack([np.ones_like(phi), np.cos(2 * phi), np.sin(2 * phi), np.cos(4 * phi), np.sin(4 * phi)])

    def fit(idx):
        a = np.linalg.lstsq(X[idx], vR[idx], rcond=None)[0]
        return np.hypot(a[1], a[2]), (0.5 * np.degrees(np.arctan2(a[2], a[1])) - 45 + 90) % 180 - 90

    n = s.sum()
    amp, node = fit(np.arange(n))
    bs = np.array([fit(RNG.integers(0, n, n)) for _ in range(nboot)])
    return dict(N=int(n), amp=amp, amp_err=np.std(bs[:, 0]), node=node, node_err=np.std((bs[:, 1] - node + 90) % 180 - 90))


def main():
    d3 = pd.read_csv(DATA_DIR / "gaia_dr3_lpv_mira.csv",
                     usecols=["source_id", "ra", "dec", "l", "b", "pmra", "pmdec", "radial_velocity", "radial_velocity_error",
                              "rv_method_used", "grvs_mag", "period", "luminosity_distance"])
    d4 = pd.read_csv(DATA_DIR / "gaia_dr4_galactic_field_orich_mira_rv_6d.csv")
    d4 = d4[d4["dr3_source_id"].notna()].copy()
    d4["dr3_source_id"] = d4["dr3_source_id"].astype(np.int64)
    c = d4.merge(d3.rename(columns={"source_id": "dr3_source_id"}), on="dr3_source_id", suffixes=("_4", "_3"))
    print(f"DR3 Mira catalogue: {len(d3):,} (finite DR3 RV {np.isfinite(d3['radial_velocity']).sum():,}); DR4 6D: {len(d4):,}; "
          f"in both: {len(c):,}")
    c = c[np.isfinite(c["radial_velocity"]) & np.isfinite(c["luminosity_distance"]) & np.isfinite(c["pmra_3"])].copy()
    print(f"  with DR3 RV, DR3 distance and DR3 PM: {len(c):,}")
    # unit check of the DR3 distance
    print(f"  DR3 luminosity_distance percentiles 16/50/84: {np.percentile(c['luminosity_distance'], [16, 50, 84]).round(2)}")

    # ingredient comparison
    c["v4"] = c["v_los"]                      # DR4 RV minus the maser offset
    c["v3"] = c["radial_velocity"] - 0.0      # DR3 RV as published
    dv = c["radial_velocity_single"] - c["radial_velocity"]
    print(f"\nRV, DR4 (as published) - DR3: median {np.median(dv):+.2f} km/s, robust sd {robust_sd(dv):.2f}; |diff| > 20 km/s: "
          f"{100 * np.mean(np.abs(dv) > 20):.1f}%; > 50: {100 * np.mean(np.abs(dv) > 50):.1f}%")
    for lo, hi in [(-9, 11), (11, 12), (12, 99)]:
        b = (c["external_apparent_grvs"] >= lo) & (c["external_apparent_grvs"] < hi)
        print(f"  G_RVS {lo}-{hi}: N {b.sum():,}; median {np.median(dv[b]):+.2f}, robust sd {robust_sd(dv[b]):.2f}, |diff| > 20: "
              f"{100 * np.mean(np.abs(dv[b]) > 20):.1f}%")
    for k in ["pmra", "pmdec"]:
        dp = c[f"{k}_4"] - c[f"{k}_3"]
        print(f"PM {k}, DR4 - DR3: median {np.median(dp):+.3f} mas/yr, robust sd {robust_sd(dp):.3f}; |diff| > 0.5: {100 * np.mean(np.abs(dp) > 0.5):.1f}%")
    rd = c["d_kpc"] / c["luminosity_distance"]
    lp = np.log10(c["period_4"] / c["period_3"])
    print(f"distance DR4 (ZS23 W_KJK) / DR3 catalogue: median {np.median(rd):.3f}, robust sd {robust_sd(rd):.3f}; "
          f"|ratio - 1| > 0.2: {100 * np.mean(np.abs(rd - 1) > 0.2):.1f}%")
    print(f"period, log10(DR4 / DR3): median {np.median(lp):+.4f}, |diff| > 0.05 dex: {100 * np.mean(np.abs(lp) > 0.05):.1f}%")

    # all 8 combinations
    l, b = c["l_3"].to_numpy(), c["b_3"].to_numpy()
    pm = {"3": galactic_pm(c["ra_3"].to_numpy(), c["dec_3"].to_numpy(), c["pmra_3"].to_numpy(), c["pmdec_3"].to_numpy()),
          "4": galactic_pm(c["ra_4"].to_numpy(), c["dec_4"].to_numpy(), c["pmra_4"].to_numpy(), c["pmdec_4"].to_numpy())}
    dist = {"3": c["luminosity_distance"].to_numpy(), "4": c["d_kpc"].to_numpy()}
    rv = {"3": c["v3"].to_numpy(), "4": c["v4"].to_numpy()}
    print("\nm = 2 of <v_R>, R 1-4 kpc, |z| < 1 kpc (node = bar major axis for a bar; MW-like about -26 deg):")
    res = {}
    for kr, kp, kd in itertools.product("34", "34", "34"):
        x, y, z, vx, vy, vz = to_galactocentric(l, b, dist[kd], pm[kp][0], pm[kp][1], rv[kr])
        q = m2(x, y, z, vx, vy)
        key = f"RV DR{kr}, PM DR{kp}, d DR{kd}"
        res[key] = (q, (x, y, z, vx, vy))
        print(f"  {key}: N {q['N']:,}; amplitude {q['amp']:.1f} +- {q['amp_err']:.1f} km/s; node {q['node']:+.1f} +- {q['node_err']:.1f} deg")

    # ---------------- figure ----------------
    set_style()
    fig, axs = plt.subplots(2, 3, figsize=(20.0, 12.5))
    e = np.arange(-6, 6.01, 0.5)
    show = ["RV DR3, PM DR3, d DR3", "RV DR4, PM DR3, d DR3", "RV DR3, PM DR3, d DR4", "RV DR4, PM DR4, d DR4"]
    for ax, key in zip([axs[0, 0], axs[0, 1], axs[0, 2], axs[1, 0]], show):
        q, (x, y, z, vx, vy) = res[key]
        s = np.abs(z) < 1
        vR = (x * vx + y * vy) / np.hypot(x, y)
        cnt, _, _ = np.histogram2d(x[s], y[s], bins=[e, e])
        sm, _, _ = np.histogram2d(x[s], y[s], bins=[e, e], weights=vR[s])
        with np.errstate(invalid="ignore", divide="ignore"):
            mp = np.where(cnt >= 15, sm / cnt, np.nan)
        im = ax.pcolormesh(e, e, mp.T, cmap=CMAP_DIV, vmin=-60, vmax=60, rasterized=True)
        t = np.radians(-26)
        ax.plot([-5 * np.cos(t), 5 * np.cos(t)], [-5 * np.sin(t), 5 * np.sin(t)], color="k", lw=0.8, ls="--", label="bar major axis, −26°")
        ax.plot(0, 0, marker="+", ms=12, color="k", mew=1.5, ls="none")
        ax.set_xlim(e[0], e[-1]); ax.set_ylim(e[0], e[-1]); ax.set_aspect("equal")
        ax.set_xlabel("x (kpc)"); ax.set_ylabel("y (kpc)"); ax.legend(loc="lower left", fontsize=8)
        ax.set_title(f"{key}\nm = 2 at R 1–4: {q['amp']:.1f} ± {q['amp_err']:.1f} km/s, node {q['node']:+.0f} ± {q['node_err']:.0f}°", loc="left")
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label=r"mean $v_R$, |z| < 1 kpc (km/s)")
    ax = axs[1, 1]
    keys = list(res)
    yy = np.arange(len(keys))
    ax.errorbar([res[k][0]["amp"] for k in keys], yy, xerr=[res[k][0]["amp_err"] for k in keys], fmt="o", color=BLUE_RAMP[5], capsize=3)
    ax.set_yticks(yy); ax.set_yticklabels(keys, fontsize=8); ax.invert_yaxis()
    ax.set_xlabel("m = 2 amplitude of ⟨v_R⟩, R 1–4 kpc (km/s)")
    ax.set_title("(e) amplitude for every DR3/DR4 combination", loc="left")
    ax = axs[1, 2]
    ax.errorbar([res[k][0]["node"] for k in keys], yy, xerr=[res[k][0]["node_err"] for k in keys], fmt="o", color=ACCENT, capsize=3)
    ax.axvline(-26, color="k", lw=0.8, ls="--"); ax.axvline(0, color=INK_2, lw=0.6, ls=":")
    ax.set_yticks(yy); ax.set_yticklabels(keys, fontsize=8); ax.invert_yaxis(); ax.set_xlim(-90, 90)
    ax.set_xlabel("node angle (deg); dashed: bar −26°, dotted: Sun–GC line")
    ax.set_title("(f) node angle for every combination", loc="left")
    fig.text(0.01, -0.01, f"Common sample: {len(c):,} stars in both the DR3 Mira catalogue (with a DR3 RV) and the DR4 O-rich 6D table "
             "(valid DR4 RV). DR3 distances: catalogue luminosity_distance; DR4: ZS23 W_KJK.", fontsize=8, color=INK_2)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/dr3_vs_dr4_mira_vR_quadrupole_ingredient_swap")


if __name__ == "__main__":
    main()
