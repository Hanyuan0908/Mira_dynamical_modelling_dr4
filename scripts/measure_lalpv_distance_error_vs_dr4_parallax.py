"""How large are the distance errors of the LA-LPV samples (Zhang et al. 2024 recipe, DR3 and DR4)? Measured against DR4
parallaxes with a likelihood in parallax space, then propagated through a barred N-body model to see whether they
explain the Sun-GC-aligned v_R pattern of the DR4 low-amplitude stars.

Error model, per sample: delta = ln(d_PL / d_true) (delta > 0: the PL distance is too far) is a two-Gaussian mixture,
  (1 - f) N(mu1, s1) [the PL relation's own error] + f N(mu2, s2) [stars on another sequence or with a wrong period],
  s2 > s1. Observed parallax (DR4 parallax - tentative_parallax_bias) ~ N(exp(delta) / d_PL, k sigma_plx), k = 1.1
  fixed (a free k trades with the core width in synthetic tests); k = 1.0 and 1.3 as sensitivity. delta is marginalised on a grid; maximum likelihood (L-BFGS-B, several starts).
  Stars: outside the MCs, RUWE < 1.4, predicted parallax_over_error (1 / d_PL) / sigma_plx > 5. The cut is on the PL
  distance and sigma_plx only, never on the observed parallax, so it does not truncate the parallax noise; the result
  is P(delta | d_PL) for nearby (bright, precise) stars. At most 30,000 stars per sample (random); stability from two
  random halves.
Samples: the paper's final stars (sigma_M < 0.4 in DR3) with their DR3 PL distance and with the DR4 one; DR4 recipe
  stars (sigma_M < 0.4, data/gaia_dr4_lalpv_zhang2024_selection.csv) by G semi-amplitude (>= 0.05, 0.02-0.05, < 0.02),
  OSARG + LSP and per sequence.
Forward model: mock/nbody_stars_mwframe.hdf5 (barred N-body, bar at 27 deg, 2M particles; 600,000 drawn by mass),
  observed from the Sun (observe.to_galactic), distances multiplied by exp(delta) drawn from each error model, back to
  Galactocentric; v_R m = 2 at R 1-4 kpc, |z| < 1 kpc, near (x < 0) and far (x > 0) sides
  (test_dr4_mira_vR_quadrupole_vs_osarg.m2). Data values for comparison: dr4_lalpv_new_stars_and_maps_vs_dr3.py output
  (PROGRESS 2026-12-02, "DR4 LA-LPVs: how many are new since DR3").
Figure: figures/gaia_dr4_lpv/lalpv_distance_error_from_dr4_parallaxes_and_nbody_vR_artefact_test.png
Run: python scripts/measure_lalpv_distance_error_vs_dr4_parallax.py
"""
import numpy as np
import pandas as pd
import h5py
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from scipy.optimize import minimize
from astropy.io import fits

from common import DATA_DIR, MOCK_DIR, ACCENT, INK_2, BLUE_RAMP, set_style, savefig
import observe
from select_galactic_field_orich_miras_gaia_2mass import read_dr4_columns
from zhang2024_lalpv_selection_dr3_vs_dr4 import DR3_FILE, SIG_MAX
from test_dr4_mira_vR_quadrupole_vs_osarg import m2

CMAP_DIV = LinearSegmentedColormap.from_list("div", ["#1f5fbf", "#9ec5f4", "#f2f1ee", "#f4a582", "#b2182b"])
RNG = np.random.default_rng(20261203)
GRID = np.linspace(-2.0, 2.0, 241)
DG = GRID[1] - GRID[0]
NMAX = 30000
POE_PRED_MIN = 5.0
# data, R 1-4 kpc, |z| < 1 kpc: (near amp, near node, far amp, far node), from dr4_lalpv_new_stars_and_maps_vs_dr3.py
DATA_NEAR_FAR = {"DR3 (paper)": (19.8, -13, 21.4, -7), "DR4 amp >= 0.05": (25.4, -11, 23.9, -11),
                 "DR4 amp 0.02-0.05": (14.0, -16, 38.6, -3), "DR4 amp < 0.02": (28.5, -85, 68.0, -1)}


K_PLX = 1.1          # parallax-error scale, fixed (DR4 classical-pulsator paper: formal errors x 1.1); a free k is degenerate
                     # with the core width in synthetic tests (true core 0.12 recovered as 0.103 with k running to 2)


def unpack(t, k=K_PLX):
    mu1, ls1, lf, mu2, lds2 = t
    s1 = np.exp(ls1)
    return mu1, s1, 1 / (1 + np.exp(-lf)), mu2, s1 + np.exp(lds2), k


def prior(mu1, s1, f, mu2, s2):
    p = (1 - f) * np.exp(-0.5 * ((GRID - mu1) / s1) ** 2) / s1 + f * np.exp(-0.5 * ((GRID - mu2) / s2) ** 2) / s2
    return p / p.sum()


def fit(plx, splx, dpl, k=K_PLX):
    pred = np.exp(GRID)[None, :] / dpl[:, None]          # mas, d in kpc
    r2 = ((plx[:, None] - pred) / splx[:, None]) ** 2

    def nll(t):
        mu1, s1, f, mu2, s2, _ = unpack(t, k)
        like = (np.exp(-0.5 * r2 / k ** 2) @ prior(mu1, s1, f, mu2, s2)) / (k * splx)
        return -np.sum(np.log(like + 1e-300))

    bounds = [(-1, 1), (np.log(0.01), np.log(1.0)), (-8, 4), (-1.5, 1.5), (np.log(0.02), np.log(3.0))]
    best = None
    for start in [(0, np.log(0.1), -1.5, 0.3, np.log(0.4)), (0, np.log(0.1), -1.5, -0.3, np.log(0.4)),
                  (0.1, np.log(0.2), 0.0, 0.5, np.log(0.6)), (0, np.log(0.15), -4, 0.0, np.log(1.0))]:
        r = minimize(nll, np.array(start, float), method="L-BFGS-B", bounds=bounds)
        if best is None or r.fun < best.fun:
            best = r
    return unpack(best.x, k), best.fun


def summary(p):
    mu1, s1, f, mu2, s2, k = p
    pr = prior(mu1, s1, f, mu2, s2)
    cdf = np.cumsum(pr)
    lo, med, hi = np.interp([0.16, 0.5, 0.84], cdf, GRID)
    return dict(core_bias_pct=100 * (np.exp(mu1) - 1), core_err_pct=100 * s1, f_out=f, mu2=mu2, s2=s2, k=k,
                half68_pct=100 * (hi - lo) / 2, median_pct=100 * (np.exp(med) - 1),
                p_gt20=pr[np.abs(GRID) > np.log(1.2)].sum(), p_gt50=pr[np.abs(GRID) > np.log(1.5)].sum())


def draw(p, n):
    mu1, s1, f, mu2, s2, k = p
    out = RNG.random(n) < f
    return np.where(out, RNG.normal(mu2, s2, n), RNG.normal(mu1, s1, n))


def main():
    c4 = pd.read_csv(DATA_DIR / "gaia_dr4_lalpv_zhang2024_selection.csv")
    c4 = c4[(c4["sig_M"] < SIG_MAX) & (c4["sep_lmc"] >= 12) & (c4["sep_smc"] >= 6)].copy()
    a = read_dr4_columns("gaiadr4_lpv_astrometry.fits", c4["source_id"].to_numpy(np.int64),
                         ["parallax", "parallax_error", "tentative_parallax_bias", "ruwe"])
    c4 = c4.merge(a, on="source_id", how="left")
    c4["plx"] = c4["parallax"] - c4["tentative_parallax_bias"]
    with fits.open(DR3_FILE, memmap=True) as h:
        x = h[1].data
        p3 = pd.DataFrame({"dr3_source_id": np.asarray(x["source_id"]).astype(np.int64), "sig_M3": np.asarray(x["M_JKs_sigma"]).astype(float),
                           "d_pl3": np.asarray(x["luminosity_dist"]).astype(float)})
    c4 = c4.merge(p3, on="dr3_source_id", how="left")
    ok = (c4["ruwe"] < 1.4) & np.isfinite(c4["plx"]) & (c4["parallax_error"] > 0)
    print(f"DR4 recipe stars outside the MCs: {len(c4):,}; RUWE < 1.4 with a parallax: {ok.sum():,}")
    paper = ok & (c4["sig_M3"] < SIG_MAX)
    amp = c4["amp"]
    samples = {"paper's stars, DR3 PL distance": (paper, "d_pl3"), "paper's stars, DR4 PL distance": (paper, "d_pl"),
               "DR4 amp >= 0.05": (ok & (amp >= 0.05), "d_pl"), "DR4 amp 0.02-0.05": (ok & (amp >= 0.02) & (amp < 0.05), "d_pl"),
               "DR4 amp < 0.02": (ok & (amp < 0.02), "d_pl")}
    for seq in ["OSARG", "LSP"]:
        for lab, m_ in [("amp >= 0.05", amp >= 0.05), ("amp 0.02-0.05", (amp >= 0.02) & (amp < 0.05)), ("amp < 0.02", amp < 0.02)]:
            samples[f"DR4 {seq} {lab}"] = (ok & m_ & (c4["seq"] == seq), "d_pl")
    print(f"\nfit: delta = ln(d_PL / d_true) ~ (1-f) N(mu1, s1) + f N(mu2, s2); parallax ~ N(exp(delta)/d_PL, k sigma); "
          f"predicted parallax_over_error > {POE_PRED_MIN:g}; <= {NMAX:,} stars per sample")
    res = {}
    for name, (msk, dcol) in samples.items():
        s = c4[msk & np.isfinite(c4[dcol])]
        s = s[(1 / s[dcol]) / s["parallax_error"] > POE_PRED_MIN]
        n_all = len(s)
        if n_all > NMAX:
            s = s.iloc[RNG.choice(n_all, NMAX, replace=False)]
        if len(s) < 200:
            print(f"  {name}: only {len(s)} stars, skipped"); continue
        plx, splx, dpl = (s[c].to_numpy(float) for c in ["plx", "parallax_error", dcol])
        p, _ = fit(plx, splx, dpl)
        sm = summary(p)
        do_halves = not (name.startswith("DR4 OSARG") or name.startswith("DR4 LSP"))
        if do_halves:
            half = RNG.permutation(len(s)) < len(s) // 2
            sa, sb = summary(fit(plx[half], splx[half], dpl[half])[0]), summary(fit(plx[~half], splx[~half], dpl[~half])[0])
        res[name] = (p, sm)
        print(f"  {name}: N {len(s):,} (of {n_all:,}); d_PL median {np.median(dpl):.2f} kpc | core: bias {sm['core_bias_pct']:+.1f}%, "
              f"error {sm['core_err_pct']:.1f}% | outliers: f {sm['f_out']:.3f}, mean delta {sm['mu2']:+.2f} (x{np.exp(sm['mu2']):.2f}), "
              f"width {sm['s2']:.2f} | mixture: median {sm['median_pct']:+.1f}%, 68% half-width {sm['half68_pct']:.1f}%, "
              f"P(>20% off) {sm['p_gt20']:.2f}, P(>50% off) {sm['p_gt50']:.2f}")
        if do_halves:
            print(f"      halves: core error {sa['core_err_pct']:.1f} / {sb['core_err_pct']:.1f}%, f {sa['f_out']:.3f} / {sb['f_out']:.3f}, "
                  f"bias {sa['core_bias_pct']:+.1f} / {sb['core_bias_pct']:+.1f}%, P(>20%) {sa['p_gt20']:.2f} / {sb['p_gt20']:.2f}")
    print("\nsensitivity to the parallax-error scale k (core error %, outlier fraction, P(>20% off)):")
    for name in ["paper's stars, DR4 PL distance", "DR4 amp >= 0.05", "DR4 amp < 0.02"]:
        msk, dcol = samples[name]
        s = c4[msk & np.isfinite(c4[dcol])]
        s = s[(1 / s[dcol]) / s["parallax_error"] > POE_PRED_MIN]
        if len(s) > NMAX:
            s = s.iloc[RNG.choice(len(s), NMAX, replace=False)]
        cells = []
        for kk in [1.0, 1.1, 1.3]:
            sm = summary(fit(*(s[c].to_numpy(float) for c in ["plx", "parallax_error", dcol]), k=kk)[0])
            cells.append(f"k {kk}: {sm['core_err_pct']:.1f}%, f {sm['f_out']:.3f}, P(>20%) {sm['p_gt20']:.2f}")
        print(f"  {name}: " + "; ".join(cells))

    # d_PL slices for two samples
    print("\nby PL distance (same model and cuts):")
    for name, (msk, dcol) in [("DR4 amp >= 0.05", samples["DR4 amp >= 0.05"]), ("DR4 amp < 0.02", samples["DR4 amp < 0.02"])]:
        for lo, hi in [(0, 2), (2, 3.5), (3.5, 6)]:
            s = c4[msk & (c4[dcol] >= lo) & (c4[dcol] < hi)]
            s = s[(1 / s[dcol]) / s["parallax_error"] > POE_PRED_MIN]
            if len(s) > NMAX:
                s = s.iloc[RNG.choice(len(s), NMAX, replace=False)]
            if len(s) < 200:
                print(f"  {name}, d_PL {lo}-{hi}: {len(s)} stars, skipped"); continue
            p, _ = fit(*(s[c].to_numpy(float) for c in ["plx", "parallax_error", dcol]))
            sm = summary(p)
            print(f"  {name}, d_PL {lo}-{hi} kpc: N {len(s):,}; core bias {sm['core_bias_pct']:+.1f}%, error {sm['core_err_pct']:.1f}%; "
                  f"f {sm['f_out']:.3f} (x{np.exp(sm['mu2']):.2f}, width {sm['s2']:.2f}); P(>20%) {sm['p_gt20']:.2f}")

    # ---------------- forward model on the barred N-body ----------------
    with h5py.File(MOCK_DIR / "nbody_stars_mwframe.hdf5", "r") as f:
        mass = f["mass"][:]
        idx = np.sort(RNG.choice(len(mass), 600000, replace=False, p=mass / mass.sum()))
        x, y, z, vx, vy, vz = (f[k][:][idx].astype(np.float64) for k in ["x", "y", "z", "vx", "vy", "vz"])
        bar_angle = float(f.attrs["bar_angle_deg"])
    obs = observe.to_galactic(x, y, z, vx, vy, vz)
    models = {"no error": None, "Gaussian 10%": ("gauss", 0.10), "Gaussian 20%": ("gauss", 0.20), "Gaussian 40%": ("gauss", 0.40)}
    for name in ["paper's stars, DR4 PL distance", "DR4 amp >= 0.05", "DR4 amp 0.02-0.05", "DR4 amp < 0.02"]:
        if name in res:
            models[f"fitted: {name}"] = ("mix", res[name][0])
    print(f"\nN-body (bar angle {bar_angle:g} deg in the snapshot's attrs), 600,000 particles; v_R m = 2 at R 1-4 kpc, |z| < 1 kpc:")
    mock = {}
    for name, mdl in models.items():
        if mdl is None:
            dlt = np.zeros(len(x))
        elif mdl[0] == "gauss":
            dlt = RNG.normal(0, mdl[1], len(x))
        else:
            dlt = draw(mdl[1], len(x))
        X, Y, Z, VX, VY, VZ = observe.to_galactocentric(obs["l"], obs["b"], obs["d"] * np.exp(dlt), obs["pml"], obs["pmb"], obs["vlos"])
        df = pd.DataFrame({"x": X, "y": Y, "z": Z, "vx": VX, "vy": VY})
        qa, qn, qf = m2(df, 1, 4, nboot=50), m2(df[df["x"] < 0], 1, 4, nboot=50), m2(df[df["x"] > 0], 1, 4, nboot=50)
        mock[name] = (df, qa, qn, qf)
        print(f"  {name}: all {qa['amp']:.1f} @ {qa['node']:+.0f} | near {qn['amp']:.1f} @ {qn['node']:+.0f} | far {qf['amp']:.1f} @ {qf['node']:+.0f} "
              f"| far/near amplitude {qf['amp'] / qn['amp']:.2f}")
    print("  data (from the maps script): " + "; ".join(f"{k}: near {v[0]} @ {v[1]}, far {v[2]} @ {v[3]} (far/near {v[2] / v[0]:.2f})"
                                                       for k, v in DATA_NEAR_FAR.items()))

    # ---------------- figure ----------------
    set_style()
    fig, axs = plt.subplots(2, 4, figsize=(26.0, 12.5))
    ax = axs[0, 0]
    bins = np.arange(-1.5, 1.51, 0.03)
    for (name, col) in [("paper's stars, DR4 PL distance", "k"), ("DR4 amp >= 0.05", BLUE_RAMP[6]), ("DR4 amp 0.02-0.05", BLUE_RAMP[4]),
                        ("DR4 amp < 0.02", BLUE_RAMP[2])]:
        msk, dcol = samples[name]
        s = c4[msk & np.isfinite(c4[dcol]) & ((1 / c4[dcol]) / c4["parallax_error"] > 20) & (c4["plx"] > 0)]
        dl = np.log(s[dcol] * s["plx"])
        ax.hist(dl, bins=bins, density=True, histtype="step", lw=1.5, color=col, label=f"{name}: data, predicted ϖ/σ > 20 (N {len(s):,})")
        if name in res:
            mu1, s1, f, mu2, s2, k = res[name][0]
            ax.plot(GRID, prior(mu1, s1, f, mu2, s2) / DG, color=col, lw=1.0, ls="--")
    ax.axvline(0, color=INK_2, lw=0.6)
    ax.set_xlim(-1.5, 1.5)
    ax.set_xlabel(r"$\ln(d_{PL}\,\varpi)$ = ln(d_PL / d_parallax); dashed: fitted δ distribution")
    ax.set_ylabel("density"); ax.legend(loc="upper left", fontsize=7)
    ax.set_title("(a) PL vs DR4 parallax distance (positive: PL too far)", loc="left")
    ax = axs[0, 1]
    names = [n for n in res]
    yy = np.arange(len(names))
    ax.barh(yy - 0.2, [res[n][1]["core_err_pct"] for n in names], height=0.4, color=BLUE_RAMP[5], label="core error (%)")
    ax.barh(yy + 0.2, [100 * res[n][1]["p_gt20"] for n in names], height=0.4, color=ACCENT, label="stars > 20% off (%)")
    ax.set_yticks(yy); ax.set_yticklabels(names, fontsize=8); ax.invert_yaxis()
    ax.set_xlabel("per cent"); ax.legend(loc="lower right", fontsize=8)
    ax.set_title("(b) fitted distance error per sample", loc="left")
    ax = axs[0, 2]
    mn = list(mock)
    yy = np.arange(len(mn))
    ax.barh(yy - 0.2, [mock[n][2]["amp"] for n in mn], height=0.4, color=BLUE_RAMP[5], label="near side (x < 0)")
    ax.barh(yy + 0.2, [mock[n][3]["amp"] for n in mn], height=0.4, color=ACCENT, label="far side (x > 0)")
    ax.set_yticks(yy); ax.set_yticklabels(mn, fontsize=8); ax.invert_yaxis()
    ax.set_xlabel("v_R m = 2 amplitude at R 1–4 kpc (km/s)"); ax.legend(loc="lower right", fontsize=8)
    ax.set_title("(c) N-body with each error model: near vs far side", loc="left")
    ax = axs[0, 3]
    ax.scatter([mock[n][2]["node"] for n in mn], yy, marker="o", color=BLUE_RAMP[5], label="near side")
    ax.scatter([mock[n][3]["node"] for n in mn], yy, marker="s", color=ACCENT, label="far side")
    ax.axvline(0, color=INK_2, lw=0.6, ls=":")
    ax.set_yticks(yy); ax.set_yticklabels(mn, fontsize=8); ax.invert_yaxis(); ax.set_xlim(-90, 90)
    ax.set_xlabel("node angle (deg); dotted: Sun–GC line"); ax.legend(loc="lower left", fontsize=8)
    ax.set_title(f"(d) N-body node angle (bar attribute {bar_angle:g}°)", loc="left")
    e = np.arange(-8, 8.01, 0.5)
    for ax, name in zip(axs[1], ["no error", "Gaussian 10%", "fitted: DR4 amp >= 0.05", "fitted: DR4 amp < 0.02"]):
        if name not in mock:
            ax.set_visible(False); continue
        df, qa, qn, qf = mock[name]
        s = df[df["z"].abs() < 1]
        vR = (s["x"] * s["vx"] + s["y"] * s["vy"]) / np.hypot(s["x"], s["y"])
        cnt, _, _ = np.histogram2d(s["x"], s["y"], bins=[e, e])
        sm, _, _ = np.histogram2d(s["x"], s["y"], bins=[e, e], weights=vR)
        with np.errstate(invalid="ignore", divide="ignore"):
            mp = np.where(cnt >= 15, sm / cnt, np.nan)
        im = ax.pcolormesh(e, e, mp.T, cmap=CMAP_DIV, vmin=-60, vmax=60, rasterized=True)
        ax.plot(0, 0, marker="+", ms=12, color="k", mew=1.5, ls="none")
        ax.set_xlim(e[0], e[-1]); ax.set_ylim(e[0], e[-1]); ax.set_aspect("equal")
        ax.set_xlabel("x (kpc)"); ax.set_ylabel("y (kpc)")
        ax.set_title(f"N-body, distance error: {name}\nnear {qn['amp']:.0f} km/s @ {qn['node']:+.0f}°, far {qf['amp']:.0f} km/s @ {qf['node']:+.0f}°", loc="left")
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label=r"mean $v_R$, |z| < 1 kpc (km/s)")
    fig.text(0.01, -0.01, "Distance error fitted against DR4 parallaxes (− tentative_parallax_bias), RUWE < 1.4, predicted parallax_over_error > 5, "
             "outside the MCs; two-Gaussian mixture in ln(d_PL/d_true), parallax errors × 1.1 (fixed). N-body: mock/nbody_stars_mwframe.hdf5, "
             "distances multiplied by exp(δ) drawn from each model.", fontsize=8, color=INK_2)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/lalpv_distance_error_from_dr4_parallaxes_and_nbody_vR_artefact_test")


if __name__ == "__main__":
    main()
