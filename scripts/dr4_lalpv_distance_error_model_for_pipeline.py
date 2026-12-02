"""A calibrated distance-error model for the DR4 LA-LPV sample (Tier 1 OSARG, Tier 2 LSP;
dr4_lalpv_improved_selection_and_pl_recalibration.py), for the dynamical-modelling pipeline.

delta = ln(d_PL / d_true). Reference: DR4 parallax - tentative_parallax_bias, sigma_plx x 1.1, RUWE < 1.4, outside the
MCs; samples defined by the PREDICTED parallax_over_error (never the observed parallax). Tuning half (source_id // 7
even) for every choice, held-out half for the validation.

Stage "diagnose" (tuning half): median of ln(d_PL x parallax) against candidate systematics, at PL distances 2-4 and
  4-8 kpc, predicted parallax_over_error > 5: J - Ks (reddening proxy), |b|, nu_eff_used_in_astrometry (the colour
  the parallax zero point depends on) at fixed log P, log P at fixed nu_eff, G magnitude.
Stage "syst": is the growth of the fitted core with d_PL real or a parallax systematic? Mixture fits with an additive
  parallax systematic sigma_sys (sigma_eff^2 = (1.1 sigma)^2 + sigma_sys^2): a global fit (core width independent of
  distance, sigma_sys free) over predicted poe > 3, then per d_PL slice with sigma_sys fixed at the global value.
Stage "bulge": parallax-independent test of the PL distances: the peak (KDE mode) of d_PL toward |l| < 4 deg should be
  near R0 = 8.12 kpc for every |b|, J - Ks, G, log P and nu_eff bin if the PL distances are unbiased in those.
  --relation zhang24 | dr4recal (PL slope from DR4 parallaxes) | plc (period-luminosity-colour relation fitted to DR4
  parallaxes with a free parallax offset, function plc) | plc_dwl (same with the RP-spectrum peak separation
  median_delta_wl_rp, a reddening-insensitive temperature index, instead of J - Ks) | plc2 (log P + median_delta_wl_rp
  + J - Ks; Tier 1 with a free parallax offset, Tier 2 with the offset fixed at Tier 1's).
Stage "evaluate": scores zhang24, dr4recal, dwl_shared (Tier 1: log P + median_delta_wl_rp + free parallax offset;
  Tier 2: same form, offset fixed at Tier 1's) and dwl_ered (dwl_shared + a reddening term E_est = J - Ks minus the
  intrinsic J - Ks predicted from log P and dwl, calibrated on |b| > 25 deg) on held-out parallaxes and on the bulge.
Stage "periods": do secondary DR4 periods flag mis-picked dominant periods and bad distances? (Negative result.)
Stage "counts": full-6D counts per tier and relation with the pipeline's radial cuts, against DR3.
Stage "final": the adopted relation (Tier 1: M = b + a (log P - 1.75) with a free parallax offset; Tier 2: the same form
  with the offset fixed at Tier 1's; two disjoint tuning subsets as a stability check), scored on held-out parallaxes
  and the bulge test; the error model (mixture fits on the held-out half per PL-distance slice and at 5-11 kpc); an
  injection-recovery of that estimator on N-body lines of sight (corrected and as-measured models); the parallax-free
  bulge-width comparison of the relations; the 6D table, counts and v_R check. Writes
  data/gaia_dr4_lalpv_final_distances_and_6d.csv, data/dr4_lalpv_pipeline_distance_error_model.json,
  data/dr4_lalpv_final_relation_distance_error_fits_and_injection.csv and
  figures/gaia_dr4_lpv/lalpv_dr4_final_distances_error_model_for_pipeline_bulge_test_and_6d_sample.png.
Run: python scripts/dr4_lalpv_distance_error_model_for_pipeline.py diagnose | syst | bulge [--relation ...] | evaluate | counts | final | periods
"""
import argparse

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from astropy.coordinates import SkyCoord
import astropy.units as u

from select_galactic_field_orich_miras_gaia_2mass import read_dr4_columns
from dr4_lalpv_improved_selection_and_pl_recalibration import load, tiers

GRID = np.linspace(-2.0, 2.0, 241)
K_PLX = 1.1
RNG = np.random.default_rng(77)


def prepare():
    d = load()
    t1, t2 = tiers(d)
    d["tier"] = np.where(t1, 1, np.where(t2, 2, 0))
    d = d[(d["tier"] > 0) & d["field"]].copy()
    a = read_dr4_columns("gaiadr4_lpv_astrometry.fits", d["source_id"].to_numpy(np.int64), ["nu_eff_used_in_astrometry", "pseudocolour"])
    d = d.merge(a, on="source_id", how="left")
    d["nu_eff"] = np.where(np.isfinite(d["nu_eff_used_in_astrometry"]), d["nu_eff_used_in_astrometry"], d["pseudocolour"])
    lp = read_dr4_columns("gaiadr4_vari_long_period_variable.fits", d["source_id"].to_numpy(np.int64), ["median_delta_wl_rp"])
    d = d.merge(lp, on="source_id", how="left")
    d["dwl"] = d["median_delta_wl_rp"]
    c = SkyCoord(ra=d["ra"].to_numpy() * u.deg, dec=d["dec"].to_numpy() * u.deg).galactic
    d["l"], d["b"] = c.l.deg, c.b.deg
    d["ok"] = (d["ruwe"] < 1.4) & np.isfinite(d["plx"]) & (d["parallax_error"] > 0)
    d["poe_pred"] = (1 / d["d_pl"]) / d["parallax_error"]
    return d


def prior(mu1, s1, f, mu2, s2):
    p = (1 - f) * np.exp(-0.5 * ((GRID - mu1) / s1) ** 2) / s1 + f * np.exp(-0.5 * ((GRID - mu2) / s2) ** 2) / s2
    return p / p.sum()


def fit_mix(plx, splx, dpl, sys=None, s1_fixed=None):
    """Mixture in delta; sys = None: sigma_sys free; a number: fixed. Returns dict."""
    pred = np.exp(GRID)[None, :] / dpl[:, None]
    dr2 = (plx[:, None] - pred) ** 2
    base_var = (K_PLX * splx) ** 2

    def unpack(t):
        mu1, ls1, lf, mu2, lds2, lsys = t
        s1 = np.exp(ls1) if s1_fixed is None else s1_fixed
        ss = np.exp(lsys) if sys is None else sys
        return mu1, s1, 1 / (1 + np.exp(-lf)), mu2, s1 + np.exp(lds2), ss

    def nll(t):
        mu1, s1, f, mu2, s2, ss = unpack(t)
        var = base_var + ss ** 2
        like = (np.exp(-0.5 * dr2 / var[:, None]) @ prior(mu1, s1, f, mu2, s2)) / np.sqrt(var)
        return -np.sum(np.log(like + 1e-300))

    bounds = [(-1, 1), (np.log(0.01), np.log(1.0)), (-8, 4), (-1.5, 1.5), (np.log(0.02), np.log(3.0)), (np.log(1e-4), np.log(0.05))]
    best = None
    for st in [(0, np.log(0.1), -1.5, 0.3, np.log(0.4), np.log(0.005)), (0, np.log(0.1), -1.5, -0.3, np.log(0.4), np.log(0.01)),
               (0, np.log(0.15), -3, 0.0, np.log(0.8), np.log(0.002))]:
        r = minimize(nll, np.array(st, float), method="L-BFGS-B", bounds=bounds)
        if best is None or r.fun < best.fun:
            best = r
    mu1, s1, f, mu2, s2, ss = unpack(best.x)
    pr = prior(mu1, s1, f, mu2, s2)
    cdf = np.cumsum(pr)
    lo, hi = np.interp([0.16, 0.84], cdf, GRID)
    return dict(mu1=mu1, s1=s1, f=f, mu2=mu2, s2=s2, sys=ss, half68=(hi - lo) / 2, p20=pr[np.abs(GRID) > np.log(1.2)].sum(),
                p50=pr[np.abs(GRID) > np.log(1.5)].sum(), nll=best.fun, N=len(plx))


def sample(d, m, nmax=20000):
    idx = np.flatnonzero(m)
    if len(idx) > nmax:
        idx = RNG.choice(idx, nmax, replace=False)
    return d.iloc[idx]


def diagnose(d):
    tune = ((d["source_id"] // 7) % 2 == 0).to_numpy()
    for tier in [1, 2]:
        for lo, hi in [(2, 4), (4, 8)]:
            base = (d["tier"] == tier).to_numpy() & tune & d["ok"].to_numpy() & (d["poe_pred"] > 5).to_numpy() & \
                   (d["d_pl"] >= lo).to_numpy() & (d["d_pl"] < hi).to_numpy()
            s = d[base]
            print(f"\nTier {tier}, d_PL {lo}-{hi} kpc, predicted poe > 5: N {len(s):,}; median ln(d_PL x plx) {np.median(s['delta']):+.3f}")

            def row(label, col, edges):
                cells = []
                for a_, b_ in zip(edges[:-1], edges[1:]):
                    q = s[(s[col] >= a_) & (s[col] < b_)]
                    if len(q) >= 50:
                        cells.append(f"{a_:g}-{b_:g}: {np.median(q['delta']):+.3f} [{len(q)}]")
                print(f"  vs {label}: " + "; ".join(cells))

            s = s.assign(absb=s["b"].abs(), G=s["model_g"])
            row("J-Ks", "jk", [0.9, 1.1, 1.2, 1.3, 1.4, 1.6, 1.8, 2.2, 4])
            row("|b| (deg)", "absb", [0, 2, 4, 6, 10, 20, 90])
            row("G (mag)", "G", [6, 9, 10, 11, 12, 13, 14, 16])
            row("RUWE", "ruwe", [0, 0.9, 1.0, 1.1, 1.2, 1.4])
            pmid = np.median(s["logp"])
            for lab, mm in [("short log P", s["logp"] < pmid), ("long log P", s["logp"] >= pmid)]:
                q = s[mm]
                ed = np.nanpercentile(q["nu_eff"], [0, 20, 40, 60, 80, 100])
                cells = [f"{a_:.3f}-{b_:.3f}: {np.median(q.loc[(q['nu_eff'] >= a_) & (q['nu_eff'] <= b_), 'delta']):+.3f}"
                         for a_, b_ in zip(ed[:-1], ed[1:])]
                print(f"  vs nu_eff, {lab} (log P {'<' if lab.startswith('short') else '>='} {pmid:.2f}): " + "; ".join(cells))
            nmid = np.median(s["nu_eff"])
            for lab, mm in [("red (nu_eff < median)", s["nu_eff"] < nmid), ("blue", s["nu_eff"] >= nmid)]:
                q = s[mm]
                ed = np.nanpercentile(q["logp"], [0, 25, 50, 75, 100])
                cells = [f"{a_:.2f}-{b_:.2f}: {np.median(q.loc[(q['logp'] >= a_) & (q['logp'] <= b_), 'delta']):+.3f}" for a_, b_ in zip(ed[:-1], ed[1:])]
                print(f"  vs log P at fixed colour, {lab}: " + "; ".join(cells))


def syst(d):
    tune = ((d["source_id"] // 7) % 2 == 0).to_numpy()
    for tier in [1, 2]:
        m = (d["tier"] == tier).to_numpy() & tune & d["ok"].to_numpy() & (d["poe_pred"] > 3).to_numpy()
        s = sample(d, m, 25000)
        g = fit_mix(s["plx"].to_numpy(), s["parallax_error"].to_numpy(), s["d_pl"].to_numpy(), sys=None)
        g0 = fit_mix(s["plx"].to_numpy(), s["parallax_error"].to_numpy(), s["d_pl"].to_numpy(), sys=0.0)
        print(f"\nTier {tier}, predicted poe > 3, global fit (core independent of distance): N {g['N']:,}; sigma_sys {1000 * g['sys']:.1f} uas; "
              f"core {100 * g['s1']:.1f}%, bias {100 * g['mu1']:+.1f}%, f {g['f']:.3f} (x{np.exp(g['mu2']):.2f}, width {g['s2']:.2f}); "
              f"-lnL {g['nll']:.1f} vs {g0['nll']:.1f} with sigma_sys = 0 (core {100 * g0['s1']:.1f}%)")
        for lo, hi in [(1, 2.5), (2.5, 4), (4, 6), (6, 9), (9, 14)]:
            mm = m & (d["d_pl"] >= lo).to_numpy() & (d["d_pl"] < hi).to_numpy()
            ss = sample(d, mm, 15000)
            if len(ss) < 300:
                continue
            a = fit_mix(ss["plx"].to_numpy(), ss["parallax_error"].to_numpy(), ss["d_pl"].to_numpy(), sys=0.0)
            b = fit_mix(ss["plx"].to_numpy(), ss["parallax_error"].to_numpy(), ss["d_pl"].to_numpy(), sys=g["sys"])
            print(f"  d_PL {lo}-{hi}: N {len(ss):,}; median sigma_plx {1000 * np.median(ss['parallax_error']):.0f} uas, median parallax "
                  f"{1000 / np.median(ss['d_pl']):.0f} uas | sigma_sys 0: core {100 * a['s1']:.1f}%, f {a['f']:.3f}, 68% {100 * a['half68']:.1f}% | "
                  f"sigma_sys {1000 * g['sys']:.1f}: core {100 * b['s1']:.1f}%, f {b['f']:.3f}, 68% {100 * b['half68']:.1f}%, > 20% {100 * b['p20']:.0f}%")


def periods(d):
    """Does a mis-picked dominant period (another DR4 period at a sequence-like ratio) flag bad distances? Tuning half,
    RUWE < 1.4, predicted poe > 5, d_PL > 2 kpc: median ln(d_PL x plx) and f20 by log10(P_other / P_dom) of the strongest
    other period, and by the number of periods."""
    P = d[["p0", "p1", "p2"]].to_numpy(float)
    A = d[["a0", "a1", "a2"]].to_numpy(float)
    idom = d["idom"].to_numpy(int)
    Pd = 10 ** d["logp"].to_numpy()
    best_r, best_ar = np.full(len(d), np.nan), np.full(len(d), np.nan)
    for k in range(3):
        r = P[:, k] / Pd
        ar = A[:, k] / A[np.arange(len(d)), idom]
        upd = (k != idom) & np.isfinite(r) & (np.abs(np.log10(r)) > 0.02) & (~np.isfinite(best_ar) | (ar > best_ar))
        best_r[upd], best_ar[upd] = r[upd], ar[upd]
    d = d.assign(r_other=best_r, ar_other=best_ar)
    tune = ((d["source_id"] // 7) % 2 == 0).to_numpy()
    f20 = lambda x: np.mean(np.abs(x) > np.log(1.2))
    for tier in [1, 2]:
        s = d[(d["tier"] == tier).to_numpy() & tune & d["ok"].to_numpy() & (d["poe_pred"] > 5).to_numpy() & (d["d_pl"] > 2).to_numpy()]
        lr = np.log10(s["r_other"])
        print(f"\nTier {tier}: N {len(s):,}, median delta {np.median(s['delta']):+.3f}, f20 {f20(s['delta']):.3f}; with a second period "
              f"{np.isfinite(s['r_other']).mean():.3f}")
        for lo, hi in [(-1, -0.3), (-0.3, -0.18), (-0.18, -0.08), (-0.08, -0.02), (0.02, 0.08), (0.08, 0.18), (0.18, 0.3), (0.3, 0.6), (0.6, 2)]:
            q = s[(lr >= lo) & (lr < hi)]
            if len(q) > 50:
                print(f"   log10(P_other/P_dom) {lo:+.2f}..{hi:+.2f}: median delta {np.median(q['delta']):+.3f}, f20 {f20(q['delta']):.3f}, "
                      f"N {len(q):,}, amplitude ratio {np.median(q['ar_other']):.2f}")
        q = s[~np.isfinite(lr)]
        print(f"   single period: {np.median(q['delta']):+.3f}, f20 {f20(q['delta']):.3f}, N {len(q):,}")


def bulge_peak(x, lo=4.0, hi=13.0):
    """Peak (mode) of the PL-distance distribution between lo and hi kpc: Gaussian KDE (bandwidth 0.35 kpc) maximum,
    with 200 bootstraps."""
    x = np.asarray(x, float)
    x = x[(x > lo) & (x < hi)]
    grid = np.linspace(lo, hi, 451)

    def mode(v):
        k = np.exp(-0.5 * ((grid[:, None] - v[None, :]) / 0.35) ** 2).sum(axis=1)
        return grid[np.argmax(k)]

    if len(x) < 100:
        return np.nan, np.nan, len(x)
    m0 = mode(x)
    bs = [mode(x[RNG.integers(0, len(x), len(x))]) for _ in range(200)]
    return m0, np.std(bs), len(x)


# DR4-parallax recalibration, tuning half (dr4_lalpv_improved_selection_and_pl_recalibration.py final --relation dr4recal):
# M = a (log P - p0) + b
RECAL = {1: dict(a=-2.079, b=-7.162, p0=1.75), 2: dict(a=-2.122, b=-7.151, p0=2.7)}


def apply_relation(d, which):
    if which == "zhang24":
        return d
    d = d.copy()
    for tier, q in RECAL.items():
        m = (d["tier"] == tier).to_numpy()
        Mnew = q["a"] * (d.loc[m, "logp"] - q["p0"]) + q["b"]
        d.loc[m, "d_pl"] = 10 ** ((d.loc[m, "W"] - Mnew) / 5 - 2)
    d["delta"] = np.log(np.clip(d["d_pl"] * d["plx"], 1e-3, None))
    return d


def fit_plc(W, logp, jk, plx, splx, p0, c0, a0, b0, with_colour=True, with_zp=True):
    """Parallax-space fit of M = b + a (log P - p0) + c (J-Ks - c0) with a parallax offset dzp (mas, added to the model
    parallax) and the delta mixture (core N(0, s1) + outliers N(mu2, s2)); parallax errors x 1.1."""
    eg = np.exp(GRID)[None, :]

    def unpack(t):
        a, b, c, dzp, ls1, lf, mu2, lds2 = t
        s1 = np.exp(ls1)
        return a, b, (c if with_colour else 0.0), (dzp if with_zp else 0.0), s1, 1 / (1 + np.exp(-lf)), mu2, s1 + np.exp(lds2)

    sig = K_PLX * splx

    def nll(t):
        a, b, c, dzp, s1, f, mu2, s2 = unpack(t)
        dp = 10 ** ((W - (b + a * (logp - p0) + c * (jk - c0))) / 5 - 2)
        r2 = ((plx[:, None] - (eg / dp[:, None] + dzp)) / sig[:, None]) ** 2
        like = (np.exp(-0.5 * r2) @ prior(0.0, s1, f, mu2, s2)) / sig
        return -np.sum(np.log(like + 1e-300))

    best = None
    for st in [(a0, b0, 0.0, 0.0, np.log(0.12), -1.5, 0.3, np.log(0.3)), (a0, b0, 0.5, 0.0, np.log(0.12), -1.5, -0.3, np.log(0.3))]:
        r = minimize(nll, np.array(st, float), method="L-BFGS-B",
                     bounds=[(a0 - 4, a0 + 4), (b0 - 1.5, b0 + 1.5), (-3, 3), (-0.05, 0.05), (np.log(0.02), np.log(0.6)), (-8, 4),
                             (-1.5, 1.5), (np.log(0.02), np.log(3))])
        if best is None or r.fun < best.fun:
            best = r
    return unpack(best.x), best.fun


def fit_general(W, logp, X, plx, splx, p0, a0, b0, dzp_fixed=None, polish=False, b_fixed=None):
    """M = b + a (log P - p0) + X @ c, model parallax = e^delta / d + dzp; dzp free unless dzp_fixed is given.
    delta mixture as fit_plc. Returns (dict, -lnL)."""
    eg = np.exp(GRID)[None, :]
    sig = K_PLX * splx
    k = X.shape[1]

    def unpack(t):
        a, b = t[0], (t[1] if b_fixed is None else b_fixed)
        c = np.asarray(t[2:2 + k])
        dzp = t[2 + k] if dzp_fixed is None else dzp_fixed
        ls1, lf, mu2, lds2 = t[-4:]
        s1 = np.exp(ls1)
        return a, b, c, dzp, s1, 1 / (1 + np.exp(-lf)), mu2, s1 + np.exp(lds2)

    def nll(t):
        a, b, c, dzp, s1, f, mu2, s2 = unpack(t)
        dp = 10 ** ((W - (b + a * (logp - p0) + X @ c)) / 5 - 2)
        r2 = ((plx[:, None] - (eg / dp[:, None] + dzp)) / sig[:, None]) ** 2
        like = (np.exp(-0.5 * r2) @ prior(0.0, s1, f, mu2, s2)) / sig
        return -np.sum(np.log(like + 1e-300))

    bnds = [(a0 - 4, a0 + 4), (b0 - 1.5, b0 + 1.5) if b_fixed is None else (b_fixed, b_fixed)] + [(-3, 3)] * k + ([(-0.05, 0.05)] if dzp_fixed is None else []) + \
           [(np.log(0.02), np.log(0.6)), (-8, 4), (-1.5, 1.5), (np.log(0.02), np.log(3))]
    best = None
    for mu2_0 in [0.3, -0.3]:
        st = [a0, b0 if b_fixed is None else b_fixed] + [0.0] * k + ([0.0] if dzp_fixed is None else []) + [np.log(0.12), -1.5, mu2_0, np.log(0.3)]
        r = minimize(nll, np.array(st, float), method="L-BFGS-B", bounds=bnds)
        if best is None or r.fun < best.fun:
            best = r
    if polish:
        r = minimize(nll, best.x, method="Powell", bounds=bnds, options=dict(xtol=1e-5, ftol=1e-9, maxfev=20000))
        if r.fun < best.fun:
            best = r
    a, b, c, dzp, s1, f, mu2, s2 = unpack(best.x)
    return dict(a=a, b=b, c=c, dzp=dzp, s1=s1, f=f, mu2=mu2, s2=s2), best.fun


COLS = ["dwl", "jk"]
CREF = {"dwl": 6.13, "jk": 1.5}


def plc2(d):
    """Tier 1: PL + dwl + J-Ks + free parallax offset; Tier 2: same terms with the parallax offset fixed at Tier 1's."""
    tune = ((d["source_id"] // 7) % 2 == 0).to_numpy()
    out = {}
    dzp1 = None
    for tier in [1, 2]:
        m = (d["tier"] == tier).to_numpy() & tune & d["ok"].to_numpy() & (d["poe_pred"] > 5).to_numpy() & np.isfinite(d["dwl"]).to_numpy()
        s = sample(d, m, 20000)
        X = np.column_stack([s[c].to_numpy(float) - CREF[c] for c in COLS])
        a0, b0 = (-3.96, -3.96 * 1.75 - 0.3219) if tier == 1 else (-4.40, -4.40 * 2.7 + 4.6291)
        q, nll = fit_general(s["W"].to_numpy(float), s["logp"].to_numpy(float), X, s["plx"].to_numpy(float), s["parallax_error"].to_numpy(float),
                             P0[tier], a0, b0, dzp_fixed=dzp1)
        if tier == 1:
            dzp1 = q["dzp"]
        out[tier] = q
        print(f"Tier {tier}, PL + dwl + J-Ks{' + parallax offset' if tier == 1 else ' (parallax offset fixed at Tier 1)'}: N {len(s):,}; "
              f"M = {q['b']:+.3f} {q['a']:+.3f} (log P - {P0[tier]}) {q['c'][0]:+.4f} (dwl - 6.13) {q['c'][1]:+.3f} (J-Ks - 1.5); "
              f"parallax offset {1000 * q['dzp']:+.1f} uas; core {100 * q['s1']:.1f}% ({q['s1'] / 0.4605:.3f} mag); f {q['f']:.3f} "
              f"(x{np.exp(q['mu2']):.2f}, width {q['s2']:.2f}); -lnL {nll:.1f}")
    return out


def fit_dwl_shared(d):
    """Tier 1: M = b + a (log P - p0) + c (dwl - 6.13), free parallax offset; Tier 2: same form, offset fixed at Tier 1's."""
    tune = ((d["source_id"] // 7) % 2 == 0).to_numpy()
    out, dzp1 = {}, None
    for tier in [1, 2]:
        m = (d["tier"] == tier).to_numpy() & tune & d["ok"].to_numpy() & (d["poe_pred"] > 5).to_numpy() & np.isfinite(d["dwl"]).to_numpy()
        s = sample(d, m, 20000)
        X = (s["dwl"].to_numpy(float) - 6.13)[:, None]
        a0, b0 = (-3.96, -3.96 * 1.75 - 0.3219) if tier == 1 else (-4.40, -4.40 * 2.7 + 4.6291)
        q, nll = fit_general(s["W"].to_numpy(float), s["logp"].to_numpy(float), X, s["plx"].to_numpy(float), s["parallax_error"].to_numpy(float),
                             P0[tier], a0, b0, dzp_fixed=dzp1)
        if tier == 1:
            dzp1 = q["dzp"]
        q["cols"] = ["dwl"]
        out[tier] = q
        print(f"Tier {tier}, PL + dwl{' + parallax offset' if tier == 1 else ' (offset fixed at Tier 1)'}: N {len(s):,}; M = {q['b']:+.3f} "
              f"{q['a']:+.3f} (log P - {P0[tier]}) {q['c'][0]:+.4f} (dwl - 6.13); offset {1000 * q['dzp']:+.1f} uas; core {100 * q['s1']:.1f}%; "
              f"f {q['f']:.3f} (x{np.exp(q['mu2']):.2f}, width {q['s2']:.2f}); -lnL {nll:.1f}")
    return out


def add_reddening(d):
    """E_est = (J - Ks) - intrinsic (J - Ks) predicted from log P and median_delta_wl_rp, the prediction fitted per tier on
    |b| > 25 deg stars (3-sigma-clipped least squares). Stars without dwl get E_est from log P alone."""
    d = d.copy()
    d["E_est"] = np.nan
    for tier in [1, 2]:
        m = (d["tier"] == tier).to_numpy()
        hi = m & (d["b"].abs() > 25).to_numpy() & np.isfinite(d["dwl"]).to_numpy() & np.isfinite(d["jk"]).to_numpy()
        A = np.column_stack([np.ones(hi.sum()), d.loc[hi, "logp"] - P0[tier], d.loc[hi, "dwl"] - 6.13])
        y = d.loc[hi, "jk"].to_numpy()
        k = np.ones(len(y), bool)
        for _ in range(10):
            coef = np.linalg.lstsq(A[k], y[k], rcond=None)[0]
            r = y - A @ coef
            sd = 1.4826 * np.median(np.abs(r[k] - np.median(r[k])))
            k = np.abs(r) < 3 * sd
        A1 = np.column_stack([np.ones(hi.sum()), d.loc[hi, "logp"] - P0[tier]])
        coef1 = np.linalg.lstsq(A1[k], y[k], rcond=None)[0]
        has = m & np.isfinite(d["dwl"]).to_numpy()
        no = m & ~np.isfinite(d["dwl"]).to_numpy()
        d.loc[has, "E_est"] = d.loc[has, "jk"] - (coef[0] + coef[1] * (d.loc[has, "logp"] - P0[tier]) + coef[2] * (d.loc[has, "dwl"] - 6.13))
        d.loc[no, "E_est"] = d.loc[no, "jk"] - (coef1[0] + coef1[1] * (d.loc[no, "logp"] - P0[tier]))
        print(f"Tier {tier}: intrinsic J-Ks = {coef[0]:.3f} {coef[1]:+.3f} (log P - {P0[tier]}) {coef[2]:+.4f} (dwl - 6.13); |b| > 25 deg N {hi.sum():,}, "
              f"clipped sd {sd:.3f}; E_est percentiles 5/50/95 all {np.nanpercentile(d.loc[m, 'E_est'], [5, 50, 95]).round(2)}, "
              f"|b| < 3 {np.nanpercentile(d.loc[m & (d['b'].abs() < 3).to_numpy(), 'E_est'], [5, 50, 95]).round(2)}")
    return d


def fit_shared(d, cols):
    """Tier 1 with a free parallax offset, Tier 2 with the offset fixed at Tier 1's; M = b + a (log P - p0) + sum c_i x_i."""
    tune = ((d["source_id"] // 7) % 2 == 0).to_numpy()
    out, dzp1 = {}, None
    for tier in [1, 2]:
        m = (d["tier"] == tier).to_numpy() & tune & d["ok"].to_numpy() & (d["poe_pred"] > 5).to_numpy() & np.isfinite(d["dwl"]).to_numpy()
        s = sample(d, m, 20000)
        X = np.column_stack([s[c].to_numpy(float) - CREF.get(c, 0.0) for c in cols])
        a0, b0 = (-3.96, -3.96 * 1.75 - 0.3219) if tier == 1 else (-4.40, -4.40 * 2.7 + 4.6291)
        q, nll = fit_general(s["W"].to_numpy(float), s["logp"].to_numpy(float), X, s["plx"].to_numpy(float), s["parallax_error"].to_numpy(float),
                             P0[tier], a0, b0, dzp_fixed=dzp1)
        if tier == 1:
            dzp1 = q["dzp"]
        q["cols"] = list(cols)
        out[tier] = q
        terms = " ".join(f"{cc:+.4f} ({c}{' - ' + str(CREF[c]) if c in CREF else ''})" for c, cc in zip(cols, q["c"]))
        print(f"Tier {tier}, PL + {' + '.join(cols)}: N {len(s):,}; M = {q['b']:+.3f} {q['a']:+.3f} (log P - {P0[tier]}) {terms}; offset "
              f"{1000 * q['dzp']:+.1f} uas; core {100 * q['s1']:.1f}%; f {q['f']:.3f} (x{np.exp(q['mu2']):.2f}, width {q['s2']:.2f}); -lnL {nll:.1f}")
    return out


def distances(d, which, pars=None):
    """PL distances of every tier star under a named relation (pars from the fit for the fitted ones)."""
    d = d.copy()
    if which == "zhang24":
        return d, None
    if which == "dr4recal":
        return apply_relation(d, "dr4recal"), None
    if pars is None:
        pars = fit_dwl_shared(d) if which == "dwl_shared" else fit_shared(d, ["dwl", "E_est"])
    for tier, q in pars.items():
        m = (d["tier"] == tier).to_numpy()
        X = np.column_stack([d.loc[m, c].fillna(CREF.get(c, 0.0)).to_numpy(float) - CREF.get(c, 0.0) for c in q["cols"]])
        M = q["b"] + q["a"] * (d.loc[m, "logp"].to_numpy() - P0[tier]) + X @ q["c"]
        d.loc[m, "d_pl"] = 10 ** ((d.loc[m, "W"].to_numpy() - M) / 5 - 2)
    d["delta"] = np.log(np.clip(d["d_pl"] * d["plx"], 1e-3, None))
    d["poe_pred"] = (1 / d["d_pl"]) / d["parallax_error"]
    return d, pars


def evaluate(d, only_new=False):
    """Score the candidate relations on (1) held-out DR4 parallaxes (predicted poe > 10 from the Zhang+24 distance, so the
    stars are the same for every relation; f20, f50, robust sd of ln(d_PL x plx)) and (2) the bulge (|l| < 4 deg): mean
    peak at |b| 1-6 deg and the max-min range of the peaks across |b| 1-6, log P quartiles, J - Ks bins and nu_eff
    quartiles at 3 < |b| < 8."""
    from dr4_lalpv_feature_scan_for_distance_quality import mw_metrics, fmt_mw
    hold = ((d["source_id"] // 7) % 2 == 1).to_numpy()
    sel10 = d["ok"].to_numpy() & (d["poe_pred"] > 10).to_numpy() & hold
    res = {}
    d = add_reddening(d)
    for which in (["dwl_shared", "dwl_ered"] if only_new else ["zhang24", "dr4recal", "dwl_shared", "dwl_ered"]):
        dd, pars = distances(d, which)
        print(f"\n=== relation {which}")
        for tier in [1, 2]:
            m = sel10 & (dd["tier"] == tier).to_numpy()
            mm = mw_metrics(dd.loc[m, "delta"])
            s = dd[(dd["tier"] == tier) & (np.abs(((dd["l"] + 180) % 360) - 180) < 4)].copy()
            s["absb"] = s["b"].abs()
            pk_b = [bulge_peak(s.loc[(s["absb"] >= lo) & (s["absb"] < hi), "d_pl"])[0] for lo, hi in [(1, 2), (2, 3), (3, 4), (4, 6)]]
            mid = s[(s["absb"] >= 3) & (s["absb"] < 8)]
            rng_ = {}
            for col in ["logp", "jk", "nu_eff"]:
                ed = np.nanpercentile(mid[col], [0, 25, 50, 75, 100])
                pk = [bulge_peak(mid.loc[(mid[col] >= lo) & (mid[col] <= hi), "d_pl"])[0] for lo, hi in zip(ed[:-1], ed[1:])]
                rng_[col] = (np.round(pk, 2), np.nanmax(pk) - np.nanmin(pk))
            print(f"  Tier {tier}: held-out parallaxes {fmt_mw(mm)}")
            print(f"     bulge peaks |b| 1-2/2-3/3-4/4-6: {np.round(pk_b, 2)} (mean {np.nanmean(pk_b):.2f}, range {np.nanmax(pk_b) - np.nanmin(pk_b):.2f}); "
                  + "; ".join(f"{c} quartiles {v[0]} (range {v[1]:.2f})" for c, v in rng_.items()))
            res[(which, tier)] = dict(par=mm, bulge_mean=np.nanmean(pk_b), bulge_b_range=np.nanmax(pk_b) - np.nanmin(pk_b),
                                      **{f"range_{c}": v[1] for c, v in rng_.items()})
    return res


def apply_plc2(d, pars):
    d = d.copy()
    for tier, q in pars.items():
        m = (d["tier"] == tier).to_numpy()
        X = np.column_stack([d.loc[m, c].fillna(CREF[c]).to_numpy(float) - CREF[c] for c in COLS])
        M = q["b"] + q["a"] * (d.loc[m, "logp"].to_numpy() - P0[tier]) + X @ q["c"]
        d.loc[m, "d_pl"] = 10 ** ((d.loc[m, "W"].to_numpy() - M) / 5 - 2)
    d["delta"] = np.log(np.clip(d["d_pl"] * d["plx"], 1e-3, None))
    return d


P0 = {1: 1.75, 2: 2.7}
C0 = 1.5


def plc(d, colour="jk", c0=None):
    """Calibrate per tier on the TUNING half (predicted poe > 5 from the Zhang+24 distance, RUWE < 1.4, <= 20,000 stars):
    (i) PL only, (ii) PL + parallax offset, (iii) PL + colour term + parallax offset. Then the bulge test with (iii)."""
    tune = ((d["source_id"] // 7) % 2 == 0).to_numpy()
    out = {}
    for tier in [1, 2]:
        m = (d["tier"] == tier).to_numpy() & tune & d["ok"].to_numpy() & (d["poe_pred"] > 5).to_numpy()
        s = sample(d, m, 20000)
        s = s[np.isfinite(s[colour])]
        cref = np.nanmedian(d[colour]) if c0 is None else c0
        args = [s[c].to_numpy(float) for c in ["W", "logp", colour, "plx", "parallax_error"]]
        a0, b0 = (-3.96, -3.96 * 1.75 - 0.3219) if tier == 1 else (-4.40, -4.40 * 2.7 + 4.6291)
        for lab, wc, wz in [("PL", False, False), ("PL + parallax offset", False, True), ("PL + colour + parallax offset", True, True)]:
            (a, b, c, dzp, s1, f, mu2, s2), nll = fit_plc(*args, P0[tier], cref, a0, b0, with_colour=wc, with_zp=wz)
            print(f"Tier {tier}, {lab}: N {len(s):,}; M = {b:+.3f} {a:+.3f} (log P - {P0[tier]}) {c:+.4f} ({colour} - {cref:.2f}); parallax offset "
                  f"{1000 * dzp:+.1f} uas; core {100 * s1:.1f}% ({s1 / 0.4605:.3f} mag); f {f:.3f} (x{np.exp(mu2):.2f}, width {s2:.2f}); -lnL {nll:.1f}")
        out[tier] = dict(a=a, b=b, c=c, dzp=dzp, s1=s1, f=f, mu2=mu2, s2=s2, colour=colour, c0=cref)
    return out


def apply_plc(d, pars):
    d = d.copy()
    for tier, q in pars.items():
        m = (d["tier"] == tier).to_numpy()
        M = q["b"] + q["a"] * (d.loc[m, "logp"] - P0[tier]) + q["c"] * (d.loc[m, q["colour"]].fillna(q["c0"]) - q["c0"])
        d.loc[m, "d_pl"] = 10 ** ((d.loc[m, "W"] - M) / 5 - 2)
    d["delta"] = np.log(np.clip(d["d_pl"] * d["plx"], 1e-3, None))
    return d


def bulge(d, which="zhang24"):
    if which == "plc":
        d = apply_plc(d, plc(d))
    elif which == "plc2":
        d = apply_plc2(d, plc2(d))
    elif which == "plc_dwl":
        print("median_delta_wl_rp: " + ", ".join(f"Tier {t} finite {np.isfinite(d.loc[d['tier'] == t, 'dwl']).mean():.3f}, "
                                                  f"percentiles 5/50/95 {np.nanpercentile(d.loc[d['tier'] == t, 'dwl'], [5, 50, 95]).round(1)}" for t in [1, 2]))
        d = apply_plc(d, plc(d, colour="dwl"))
    else:
        d = apply_relation(d, which)
    print(f"relation: {which}")
    """Parallax-independent test: the PL-distance peak of stars toward the bulge (|l| < 4 deg) should sit near R0 = 8.12 kpc
    for every latitude, colour and magnitude if the PL distances carry no such bias."""
    for tier in [1, 2]:
        s = d[(d["tier"] == tier) & (np.abs(((d["l"] + 180) % 360) - 180) < 4)].copy()
        s["absb"] = s["b"].abs()
        print(f"\nTier {tier}, |l| < 4 deg: N {len(s):,}; PL-distance peak (KDE mode, 4-13 kpc) by |b|, then by J-Ks and by G at 3 < |b| < 8")
        for lo, hi in [(1, 2), (2, 3), (3, 4), (4, 6), (6, 8), (8, 12)]:
            m0, e, n = bulge_peak(s.loc[(s["absb"] >= lo) & (s["absb"] < hi), "d_pl"])
            print(f"  |b| {lo}-{hi}: peak {m0:.2f} +- {e:.2f} kpc (N {n:,})")
        mid = s[(s["absb"] >= 3) & (s["absb"] < 8)]
        for col, edges in [("jk", [1.0, 1.3, 1.5, 1.7, 2.0, 4.0]), ("model_g", [10, 13, 14, 15, 16, 20]), ("logp", None), ("nu_eff", None)]:
            if edges is None:
                edges = list(np.nanpercentile(mid[col], [0, 25, 50, 75, 100]))
            cells = []
            for lo, hi in zip(edges[:-1], edges[1:]):
                m0, e, n = bulge_peak(mid.loc[(mid[col] >= lo) & (mid[col] <= hi), "d_pl"])
                cells.append(f"{lo:.2f}-{hi:.2f}: {m0:.2f} +- {e:.2f} [{n}]")
            print(f"  3 < |b| < 8, by {col}: " + "; ".join(cells))


def counts():
    """Full-6D counts for the pipeline (valid DR4 RV, DR4 proper motion, outside the MCs), per tier and relation, with the
    observed-R cuts the pipeline uses (R < 8 kpc for the data file, R < 6 kpc rings, |z| < 2 kpc), against the DR3 sample
    (make_osarg_data.final_sample)."""
    import h5py
    from common import DATA_DIR, MOCK_DIR
    from make_osarg_data import final_sample
    fs = final_sample()
    R3, z3 = np.hypot(fs["x"], fs["y"]), fs["z"]
    print(f"DR3 (Zhang+24 final, 6D): all {len(R3):,}; R < 8 {np.sum(R3 < 8):,}; R < 6 {np.sum(R3 < 6):,}; R < 6 & |z| < 2 "
          f"{np.sum((R3 < 6) & (np.abs(z3) < 2)):,}; R < 5 {np.sum(R3 < 5):,}")
    for rel in ["zhang24", "dr4recal"]:
        g = pd.read_csv(DATA_DIR / f"gaia_dr4_lalpv_improved_selection_{rel}_relation.csv")
        v = g[g["rv_valid"] & np.isfinite(g["pmra"])]
        dd = v["d_pl_new"].to_numpy()
        l, b = np.radians(v["l"].to_numpy()), np.radians(v["b"].to_numpy())
        x = -8.122 + dd * np.cos(b) * np.cos(l)
        y = dd * np.cos(b) * np.sin(l)
        z = 0.0208 + dd * np.sin(b)
        R = np.hypot(x, y)
        for lab, m in [("Tier 1", v["tier"] == 1), ("Tier 2", v["tier"] == 2), ("Tier 1 + 2", v["tier"] > 0)]:
            m = m.to_numpy()
            print(f"DR4 {rel}, {lab} (6D): all {m.sum():,}; R < 8 {np.sum(m & (R < 8)):,}; R < 6 {np.sum(m & (R < 6)):,}; "
                  f"R < 6 & |z| < 2 {np.sum(m & (R < 6) & (np.abs(z) < 2)):,}; R < 5 {np.sum(m & (R < 5)):,}")


# ------------------------------------------------------------------ final: relation, error model, 6D table
SLICES = [(1, 2.5), (2.5, 4), (4, 6), (6, 9), (9, 14)]
MODEL_SLICE = (5, 11)          # PL-distance range the pipeline's error model is read from (bulge / bar distances)
LN_PER_MAG = np.log(10) / 5    # delta (ln d) per magnitude of distance modulus


# Zhang+24 relations at the pivot periods (LMC-calibrated; the LMC Tier 2 sequence gives M(2.7) = -7.258 with DR4 periods)
B_LMC = {1: -3.96 * 1.75 - 0.3219, 2: -4.40 * 2.7 + 4.6291}


def fit_final_relation(d, anchor="lmc"):
    """M = b + a (log P - p0) per tier. anchor = "lmc": b fixed at Zhang+24's value at the pivot (LMC-calibrated), slope a
    and a parallax offset free for each tier. anchor = "free" (first attempt, NOT adopted: the Tier 1 zero point is
    degenerate with the offset): b free, offset free for Tier 1 and fixed at Tier 1's for Tier 2.
    Two disjoint random subsets (<= 20,000 each) of the tuning half (RUWE < 1.4, predicted poe > 5 from the Zhang+24
    distance) are fitted separately; the adopted values are their mean and the difference is the stability check."""
    rng = np.random.default_rng(2024)
    tune = ((d["source_id"] // 7) % 2 == 0).to_numpy()
    out, dzp = {}, None
    for tier in [1, 2]:
        idx = np.flatnonzero((d["tier"] == tier).to_numpy() & tune & d["ok"].to_numpy() & (d["poe_pred"] > 5).to_numpy())
        rng.shuffle(idx)
        n = min(20000, len(idx) // 2)
        a0, b0 = (-3.96, -3.96 * 1.75 - 0.3219) if tier == 1 else (-4.40, -4.40 * 2.7 + 4.6291)
        fits = []
        for k, part in enumerate((idx[:n], idx[n:2 * n])):
            s = d.iloc[part]
            q, nll = fit_general(s["W"].to_numpy(float), s["logp"].to_numpy(float), np.zeros((len(s), 0)), s["plx"].to_numpy(float),
                                 s["parallax_error"].to_numpy(float), P0[tier], a0, b0, dzp_fixed=dzp if anchor == "free" else None,
                                 polish=True, b_fixed=B_LMC[tier] if anchor == "lmc" else None)
            fits.append(q)
            print(f"Tier {tier}, subset {k + 1}: N {len(s):,}; M = {q['b']:+.3f} {q['a']:+.3f} (log P - {P0[tier]}); parallax offset "
                  f"{1000 * q['dzp']:+.1f} uas{' (fixed)' if (dzp is not None and anchor == 'free') else ''}{' (zero point fixed, LMC)' if anchor == 'lmc' else ''}; core {100 * q['s1']:.1f}%; f {q['f']:.3f} "
                  f"(x{np.exp(q['mu2']):.2f}, width {q['s2']:.2f}); -lnL {nll:.1f}")
        mean = {k_: float(np.mean([f_[k_] for f_ in fits])) for k_ in ["a", "b", "dzp", "s1", "f", "mu2", "s2"]}
        mean.update(da=float(abs(fits[0]["a"] - fits[1]["a"])), db=float(abs(fits[0]["b"] - fits[1]["b"])),
                    ddzp=float(abs(fits[0]["dzp"] - fits[1]["dzp"])), N=2 * n, p0=P0[tier], anchor=anchor)
        if tier == 1:
            dzp = mean["dzp"]
        out[tier] = mean
        print(f"  mean Tier {tier}: M = {mean['b']:+.3f} {mean['a']:+.3f} (log P - {P0[tier]}), offset {1000 * mean['dzp']:+.1f} uas; subset difference: "
              f"slope {mean['da']:.3f}, zero point {mean['db']:.3f} mag, offset {1000 * mean['ddzp']:.1f} uas")
    return out


def apply_final(d, pars):
    d = d.copy()
    d["d_pl_zhang24"] = d["d_pl"]
    for tier, q in pars.items():
        m = (d["tier"] == tier).to_numpy()
        M = q["b"] + q["a"] * (d.loc[m, "logp"].to_numpy() - q["p0"])
        d.loc[m, "d_pl"] = 10 ** ((d.loc[m, "W"].to_numpy() - M) / 5 - 2)
    d["delta"] = np.log(np.clip(d["d_pl"] * d["plx"], 1e-3, None))
    d["poe_pred"] = (1 / d["d_pl"]) / d["parallax_error"]
    return d


def bulge_table(d):
    """Bulge-peak test (|l| < 4 deg): peaks by |b| (1-2, 2-3, 3-4, 4-6) and, at 3 < |b| < 8, by log P / J-Ks / nu_eff quartile."""
    res = {}
    for tier in [1, 2]:
        s = d[(d["tier"] == tier) & (np.abs(((d["l"] + 180) % 360) - 180) < 4)].copy()
        s["absb"] = s["b"].abs()
        r = {"b": [bulge_peak(s.loc[(s["absb"] >= lo) & (s["absb"] < hi), "d_pl"])[:2] for lo, hi in [(1, 2), (2, 3), (3, 4), (4, 6)]]}
        mid = s[(s["absb"] >= 3) & (s["absb"] < 8)]
        for col in ["logp", "jk", "nu_eff"]:
            ed = np.nanpercentile(mid[col], [0, 25, 50, 75, 100])
            r[col] = [(np.nanmedian(mid.loc[(mid[col] >= lo) & (mid[col] <= hi), col]),) +
                      tuple(bulge_peak(mid.loc[(mid[col] >= lo) & (mid[col] <= hi), "d_pl"])[:2]) for lo, hi in zip(ed[:-1], ed[1:])]
        res[tier] = r
    return res


def fmt_bulge(r):
    out = []
    for tier in [1, 2]:
        pb = np.array([p for p, _ in r[tier]["b"]])
        txt = f"Tier {tier}: |b| 1-2/2-3/3-4/4-6 peaks {np.round(pb, 2)} (mean {pb.mean():.2f}, range {np.ptp(pb):.2f})"
        for col in ["logp", "jk", "nu_eff"]:
            pk = np.array([p for _, p, _ in r[tier][col]])
            txt += f"; {col} quartiles {np.round(pk, 2)} (range {np.ptp(pk):.2f})"
        out.append(txt)
    return "\n    ".join(out)


def draw_mixture(q, n, rng):
    out = rng.normal(q.get("mu1", 0.0), q["s1"], n)
    o = rng.random(n) < q["f"]
    out[o] = rng.normal(q["mu2"], q["s2"], o.sum())
    return out


def nbody_los_sampler():
    """Heliocentric distances of N-body particles (mock/nbody_stars_mwframe.hdf5, 600,000 drawn by mass), grouped by
    HEALPix nside 8 (fallback nside 4) cell, for drawing a true distance along a star's line of sight."""
    import h5py
    import healpy as hp
    from common import MOCK_DIR
    rng = np.random.default_rng(5)
    with h5py.File(MOCK_DIR / "nbody_stars_mwframe.hdf5", "r") as f:
        mass = f["mass"][:]
        idx = np.sort(rng.choice(len(mass), 600000, replace=False, p=mass / mass.sum()))
        x, y, z = (f[k][:][idx].astype(np.float64) for k in ["x", "y", "z"])
    hx, hy, hz = x + 8.122, y, z - 0.0208
    dist = np.sqrt(hx ** 2 + hy ** 2 + hz ** 2)
    l, b = np.degrees(np.arctan2(hy, hx)) % 360, np.degrees(np.arcsin(hz / dist))
    tabs = {}
    for ns in (8, 4):
        pix = hp.ang2pix(ns, l, b, lonlat=True)
        o = np.argsort(pix)
        cnt = np.bincount(pix, minlength=hp.nside2npix(ns))
        tabs[ns] = (dist[o], cnt, np.concatenate([[0], np.cumsum(cnt)[:-1]]))

    def sample(ls, bs, rng_):
        out = np.full(len(ls), np.nan)
        todo = np.ones(len(ls), bool)
        for ns in (8, 4):
            dd, cnt, st = tabs[ns]
            pix = hp.ang2pix(ns, ls, bs, lonlat=True)
            ok = todo & (cnt[pix] >= 30)
            out[ok] = dd[st[pix[ok]] + (rng_.random(ok.sum()) * cnt[pix[ok]]).astype(int)]
            todo &= ~ok
        return out
    return sample


def error_fits(d, sel, label, slices=None):
    """Mixture fits (sigma_sys = 0) in the PL-distance slices and in MODEL_SLICE; sel = stars eligible (predicted poe > 5)."""
    rows = []
    for lo, hi in (SLICES + [MODEL_SLICE] if slices is None else slices):
        m = sel & (d["d_pl"] >= lo).to_numpy() & (d["d_pl"] < hi).to_numpy()
        s = sample(d, m, 15000)
        if len(s) < 300:
            continue
        q = fit_mix(s["plx"].to_numpy(float), s["parallax_error"].to_numpy(float), s["d_pl"].to_numpy(float), sys=0.0)
        q.update(label=label, lo=lo, hi=hi, model_slice=(lo, hi) == MODEL_SLICE, med_d=float(np.median(s["d_pl"])))
        rows.append(q)
        print(f"  {label}, d_PL {lo}-{hi} kpc: N {q['N']:,} (median d_PL {q['med_d']:.1f}); core bias {100 * q['mu1']:+.1f}%, core {100 * q['s1']:.1f}%; "
              f"f {q['f']:.3f} (x{np.exp(q['mu2']):.2f}, width {q['s2']:.2f}); 68% half-width {100 * q['half68']:.1f}%; > 20% off "
              f"{100 * q['p20']:.0f}%; > 50% off {100 * q['p50']:.0f}%")
    return rows


def injection(d, tier, model, sampler, hold, slices=None):
    """Injection-recovery of the estimator: held-out stars of the tier keep their sky position; the true distance is drawn
    from the N-body density along that line of sight; delta ~ model (bias 0); parallax error scaled to the new
    distance (sigma x d_true / d_PL, photon-limited); parallax = 1/d_true + N(0, 1.1 sigma). Then the same selection
    (predicted poe > 5) and the same mixture fits, slice by slice."""
    rng = np.random.default_rng(99 + tier)
    s = d[(d["tier"] == tier).to_numpy() & d["ok"].to_numpy() & hold].copy()
    dt = sampler(s["l"].to_numpy(), s["b"].to_numpy(), rng)
    s = s[np.isfinite(dt)].copy()
    dt = dt[np.isfinite(dt)]
    sig = s["parallax_error"].to_numpy() * dt / s["d_pl"].to_numpy()
    s["d_pl"] = dt * np.exp(draw_mixture(model, len(s), rng))
    s["parallax_error"] = sig
    s["plx"] = 1 / dt + rng.normal(0, K_PLX * sig)
    s["poe_pred"] = (1 / s["d_pl"]) / sig
    return error_fits(s, (s["poe_pred"] > 5).to_numpy(), f"injection Tier {tier}", slices=slices)


def nbody_bulge_expectation(models):
    """Expected PL-distance peak toward the bulge (|l| < 4 deg; |b| 1-2, 2-3, 3-4, 4-6) for an UNBIASED distance scale: N-body
    particles (bar at 27 deg, R0 8.122) with no error and with each error model applied; same KDE-mode estimator."""
    import h5py
    from common import MOCK_DIR
    rng = np.random.default_rng(6)
    with h5py.File(MOCK_DIR / "nbody_stars_mwframe.hdf5", "r") as f:
        mass = f["mass"][:]
        idx = np.sort(rng.choice(len(mass), 600000, replace=False, p=mass / mass.sum()))
        x, y, z = (f[k][:][idx].astype(np.float64) for k in ["x", "y", "z"])
    hx, hy, hz = x + 8.122, y, z - 0.0208
    dist = np.sqrt(hx ** 2 + hy ** 2 + hz ** 2)
    l, b = np.degrees(np.arctan2(hy, hx)), np.degrees(np.arcsin(hz / dist))
    m = np.abs(l) < 4
    out = {}
    for name, q in [("no error", None)] + list(models.items()):
        dd = dist[m] * (np.exp(draw_mixture(q, m.sum(), rng)) if q is not None else 1.0)
        out[name] = [bulge_peak(dd[(np.abs(b[m]) >= lo) & (np.abs(b[m]) < hi)])[:2] for lo, hi in [(1, 2), (2, 3), (3, 4), (4, 6), (3, 8)]]
        pk = np.array([p for p, _ in out[name][:4]])
        print(f"  N-body, {name}: |b| 1-2/2-3/3-4/4-6 peaks {np.round(pk, 2)} (mean {pk.mean():.2f}); 3 < |b| < 8: {out[name][4][0]:.2f}; N {[int(np.sum((np.abs(b[m]) >= lo) & (np.abs(b[m]) < hi))) for lo, hi in [(1, 2), (2, 3), (3, 4), (4, 6)]]}")
    return out


def deconvolve_error_model(df, tier, data_fit, sampler, hold, n_iter=3):
    """The mixture fit under-recovers the input at 5-11 kpc (injection). Iterate the input (core width and outlier fraction;
    outlier mean and width kept at the data's values) until the injection's RECOVERED fit matches the DATA fit:
    s1 <- s1 * s1_data / s1_rec, f <- f * f_data / f_rec. Returns the final input and the recovered fit per iteration."""
    model = dict(mu1=0.0, s1=data_fit["s1"], f=data_fit["f"], mu2=data_fit["mu2"], s2=data_fit["s2"])
    hist = []
    for it in range(n_iter + 1):
        rec = [r for r in injection(df, tier, model, sampler, hold, slices=[MODEL_SLICE]) if r["model_slice"]][0]
        hist.append((dict(model), rec))
        print(f"    iteration {it}: input core {100 * model['s1']:.1f}%, f {model['f']:.3f} -> recovered core {100 * rec['s1']:.1f}%, f {rec['f']:.3f}, "
              f"68% {100 * rec['half68']:.1f}%, > 20% {100 * rec['p20']:.0f}%, > 50% {100 * rec['p50']:.1f}% | data: core {100 * data_fit['s1']:.1f}%, "
              f"f {data_fit['f']:.3f}, 68% {100 * data_fit['half68']:.1f}%, > 20% {100 * data_fit['p20']:.0f}%, > 50% {100 * data_fit['p50']:.1f}%")
        if it == n_iter:
            break
        model["s1"] = float(np.clip(model["s1"] * data_fit["s1"] / rec["s1"], 0.03, 0.5))
        model["f"] = float(np.clip(model["f"] * data_fit["f"] / max(rec["f"], 1e-3), 0.0, 0.5))
    return model, hist


def model_summary(model):
    pr = prior(0.0, model["s1"], model["f"], model["mu2"], model["s2"])
    cdf = np.cumsum(pr)
    lo_, hi_ = np.interp([0.16, 0.84], cdf, GRID)
    return dict(model, half68=(hi_ - lo_) / 2, p20=pr[np.abs(GRID) > np.log(1.2)].sum(), p50=pr[np.abs(GRID) > np.log(1.5)].sum())


BULGE_WIDTH_RELATIONS = {
    "Zhang+24 (LMC slope and zero point)": {1: (-3.96, -3.96 * 1.75 - 0.3219), 2: (-4.40, -4.40 * 2.7 + 4.6291)},
    "DR4-parallax slope and zero point (no offset)": {1: (-2.079, -7.162), 2: (-2.122, -7.151)},
    "DR4 slope, free zero point and offset (first attempt)": {1: (-1.905, -7.223), 2: (-2.090, -7.213)}}


def bulge_widths(d, pars):
    """Parallax-free error comparison: toward the bulge (|l| < 4 deg) the true depth is the same whatever the relation, so
    the relation with the smaller distance errors gives the narrower PL-distance distribution. Half-width of the 16-84%
    range of ln d within 4-13 kpc, 200 bootstraps."""
    rels = dict(BULGE_WIDTH_RELATIONS)
    rels["final: DR4 slope, LMC zero point"] = {t: (pars[t]["a"], pars[t]["b"]) for t in [1, 2]}
    rng = np.random.default_rng(3)
    L = ((d["l"] + 180) % 360) - 180
    out = {}
    for tier in [1, 2]:
        for blo, bhi in [(1, 3), (3, 6), (1, 6)]:
            s = d[(d["tier"] == tier) & (L.abs() < 4) & (d["b"].abs() >= blo) & (d["b"].abs() < bhi)]
            cells = []
            for name, r in rels.items():
                a, b = r[tier]
                lnd = np.log(10 ** ((s["W"].to_numpy() - (b + a * (s["logp"].to_numpy() - P0[tier]))) / 5 - 2))
                x = lnd[(lnd > np.log(4)) & (lnd < np.log(13))]
                q = np.percentile(x, [16, 50, 84])
                e = np.std([np.subtract(*np.percentile(x[rng.integers(0, len(x), len(x))], [84, 16])) / 2 for _ in range(200)])
                out[(tier, blo, bhi, name)] = ((q[2] - q[0]) / 2, e, np.exp(q[1]), len(x))
                cells.append(f"{name}: {100 * (q[2] - q[0]) / 2:.1f} +- {100 * e:.1f}% (median {np.exp(q[1]):.2f} kpc)")
            print(f"  Tier {tier}, {blo} <= |b| < {bhi} (N ~{len(x):,}): " + "; ".join(cells))
    return out


def final(d):
    import json
    from common import DATA_DIR
    from dr4_lalpv_feature_scan_for_distance_quality import mw_metrics, fmt_mw
    hold = ((d["source_id"] // 7) % 2 == 1).to_numpy()
    fixed10 = d["ok"].to_numpy() & (d["poe_pred"] > 10).to_numpy() & hold     # same stars for every relation
    print("=== relation fit (tuning half): zero point fixed at the LMC-calibrated Zhang+24 value at the pivot; slope and parallax offset free")
    pars = fit_final_relation(d, anchor="lmc")
    rel = {"zhang24": d, "dr4recal": apply_relation(d, "dr4recal"), "final": apply_final(d, pars)}
    print("\n=== held-out parallaxes (fixed star set: predicted poe > 10 from the Zhang+24 distance) and the bulge test")
    bul, quick = {}, {}
    for name, dd in rel.items():
        bul[name] = bulge_table(dd)
        for tier in [1, 2]:
            quick[(name, tier)] = mw_metrics(dd.loc[fixed10 & (dd["tier"] == tier).to_numpy(), "delta"])
        print(f"  {name}: Tier 1 {fmt_mw(quick[(name, 1)])} | Tier 2 {fmt_mw(quick[(name, 2)])}\n    {fmt_bulge(bul[name])}")
    print("\n=== bulge width test (no parallaxes): half-width of ln d toward |l| < 4 deg, 4-13 kpc")
    bulge_widths(d, pars)
    df = rel["final"]
    print("\n=== error model, held-out half, final relation (predicted poe > 5 from the final distance)")
    rows = []
    for tier in [1, 2]:
        sel = (df["tier"] == tier).to_numpy() & df["ok"].to_numpy() & hold & (df["poe_pred"] > 5).to_numpy()
        rows += error_fits(df, sel, f"data Tier {tier}")
    print("\n=== error model corrected for the estimator (injection on N-body lines of sight, iterated until recovered = data at "
          f"{MODEL_SLICE[0]}-{MODEL_SLICE[1]} kpc), then injection of the corrected model in every slice")
    sampler = nbody_los_sampler()
    inputs, measured, deconv_hist = {}, {}, {}
    for tier in [1, 2]:
        q = [r for r in rows if r["label"] == f"data Tier {tier}" and r["model_slice"]][0]
        measured[tier] = model_summary(dict(mu1=0.0, s1=q["s1"], f=q["f"], mu2=q["mu2"], s2=q["s2"]))
        print(f"  Tier {tier}:")
        model, deconv_hist[tier] = deconvolve_error_model(df, tier, q, sampler, hold)
        inputs[tier] = model_summary(model)
        print(f"  corrected Tier {tier}: core {100 * model['s1']:.1f}%, f {model['f']:.3f} (x{np.exp(model['mu2']):.2f}, width {model['s2']:.2f}); 68% "
              f"half-width {100 * inputs[tier]['half68']:.1f}%, > 20% off {100 * inputs[tier]['p20']:.0f}%, > 50% off {100 * inputs[tier]['p50']:.1f}%")
        rows += injection(df, tier, model, sampler, hold)
        print(f"  as-measured Tier {tier} model injected in every slice (lower bracket of the outlier fraction):")
        for r in injection(df, tier, measured[tier], sampler, hold):
            r["label"] = f"injection as-measured Tier {tier}"
            rows.append(r)
    print("\n=== expected bulge peaks for an unbiased distance scale (N-body), against the data with the final relation")
    nb = nbody_bulge_expectation({f"Tier {t} corrected error model": inputs[t] for t in [1, 2]})
    fits = pd.DataFrame([{k: v for k, v in r.items()} for r in rows])
    fits.to_csv(DATA_DIR / "dr4_lalpv_final_relation_distance_error_fits_and_injection.csv", index=False)

    # ---- 6D table with the final distances ----
    from observe import to_galactocentric
    from test_dr4_mira_vR_quadrupole_vs_osarg import m2
    g = pd.read_csv(DATA_DIR / "gaia_dr4_lalpv_improved_selection_zhang24_relation.csv")
    g = g.merge(df[["source_id", "d_pl"]].rename(columns={"d_pl": "d_final"}), on="source_id", how="left")
    g = g.rename(columns={"d_pl_new": "d_zhang24"}).drop(columns=["d_pl"])
    v = g["rv_valid"] & np.isfinite(g["pmra"]) & np.isfinite(g["d_final"])
    cc = SkyCoord(ra=g.loc[v, "ra"].to_numpy() * u.deg, dec=g.loc[v, "dec"].to_numpy() * u.deg,
                  pm_ra_cosdec=g.loc[v, "pmra"].to_numpy() * u.mas / u.yr, pm_dec=g.loc[v, "pmdec"].to_numpy() * u.mas / u.yr).galactic
    X, Y, Z, VX, VY, VZ = to_galactocentric(g.loc[v, "l"].to_numpy(), g.loc[v, "b"].to_numpy(), g.loc[v, "d_final"].to_numpy(),
                                            cc.pm_l_cosb.to_value(u.mas / u.yr), cc.pm_b.to_value(u.mas / u.yr),
                                            g.loc[v, "radial_velocity_single"].to_numpy())
    for c_, val in zip(["x", "y", "z", "vx", "vy", "vz"], [X, Y, Z, VX, VY, VZ]):
        g[c_] = np.nan
        g.loc[v, c_] = val
    g["R"] = np.hypot(g["x"], g["y"])
    g["has_6d"] = v
    g.to_csv(DATA_DIR / "gaia_dr4_lalpv_final_distances_and_6d.csv", index=False)
    print(f"\nwrote data/gaia_dr4_lalpv_final_distances_and_6d.csv ({len(g):,} rows, {v.sum():,} with 6D)")
    print("\n=== full-6D counts (final distances) and the v_R m = 2 check (R 1-4 kpc, |z| < 1 kpc)")
    kin, cnt = {}, {}
    w = g[g["has_6d"]]
    for lab, m_ in [("Tier 1", w["tier"] == 1), ("Tier 2", w["tier"] == 2), ("Tier 1 + 2", w["tier"] > 0)]:
        s_ = w[m_]
        cnt[lab] = dict(all=len(s_), R8=int((s_["R"] < 8).sum()), R6=int((s_["R"] < 6).sum()), R6z2=int(((s_["R"] < 6) & (s_["z"].abs() < 2)).sum()),
                        R5=int((s_["R"] < 5).sum()))
        qa, qn, qf = m2(s_, 1, 4), m2(s_[s_["x"] < 0], 1, 4), m2(s_[s_["x"] > 0], 1, 4)
        kin[lab] = (qa, qn, qf)
        print(f"  {lab}: 6D {cnt[lab]['all']:,}; R < 8 {cnt[lab]['R8']:,}; R < 6 {cnt[lab]['R6']:,}; R < 6 & |z| < 2 {cnt[lab]['R6z2']:,}; R < 5 "
              f"{cnt[lab]['R5']:,} | v_R m=2 all {qa['amp']:.1f} +- {qa['amp_err']:.1f} @ {qa['node']:+.1f}; near {qn['amp']:.1f} +- {qn['amp_err']:.1f} "
              f"@ {qn['node']:+.0f}; far {qf['amp']:.1f} +- {qf['amp_err']:.1f} @ {qf['node']:+.0f}")

    # ---- the pipeline's error model ----
    model = {"relation": {f"tier{t}": dict(form=f"M_WJKs = b + a (log P - {pars[t]['p0']})", a=round(pars[t]["a"], 4), b=round(pars[t]["b"], 4),
                                           zero_point="fixed at Zhang+24 (LMC-calibrated) at the pivot period",
                                           parallax_offset_mas=round(pars[t]["dzp"], 5), subset_diff_slope=round(pars[t]["da"], 4),
                                           subset_diff_offset_mas=round(pars[t]["ddzp"], 5)) for t in [1, 2]},
             "error_model_definition": "delta = ln(d_obs / d_true) ~ (1 - f) N(0, s1) + f N(mu2, s2); in distance modulus divide by ln(10)/5 = 0.4605",
             "fitted_on": f"held-out half, RUWE < 1.4, predicted parallax_over_error > 5, PL distance {MODEL_SLICE[0]}-{MODEL_SLICE[1]} kpc"}
    model["recommended"] = ("core width: robust (as-measured and corrected agree to 0.2-1 point). Outlier fraction: bracketed by tierN_as_measured "
                            "(lower; reproduces the near-distance slices better) and tierN (corrected so that the injection recovers the data at "
                            "5-11 kpc; upper; over-predicts the near slices). Run the pipeline's mock with both.")
    for t in [1, 2]:
        q = measured[t]
        model[f"tier{t}_as_measured"] = dict(s1=round(q["s1"], 4), f=round(q["f"], 4), mu2=round(q["mu2"], 4), s2=round(q["s2"], 4),
                                             half68=round(q["half68"], 4), frac_gt20=round(q["p20"], 4), frac_gt50=round(q["p50"], 4))
        q = inputs[t]
        model[f"tier{t}"] = dict(s1=round(q["s1"], 4), f=round(q["f"], 4), mu2=round(q["mu2"], 4), s2=round(q["s2"], 4),
                                 s1_mag=round(q["s1"] / LN_PER_MAG, 4), mu2_mag=round(q["mu2"] / LN_PER_MAG, 4), s2_mag=round(q["s2"] / LN_PER_MAG, 4),
                                 half68=round(q["half68"], 4), frac_gt20=round(q["p20"], 4), frac_gt50=round(q["p50"], 4),
                                 single_gaussian_sigma_dm_matching_68pct=round(q["half68"] / LN_PER_MAG, 4))
    with open(DATA_DIR / "dr4_lalpv_pipeline_distance_error_model.json", "w") as fo:
        json.dump(model, fo, indent=1)
    print("\nwrote data/dr4_lalpv_pipeline_distance_error_model.json:\n" + json.dumps(model, indent=1))
    plot_final(rel, bul, fits, inputs, g, kin, cnt, pars, nb, measured)


def plot_final(rel, bul, fits, inputs, g, kin, cnt, pars, nb, measured):
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    from common import set_style, savefig, ACCENT, INK_2, BLUE_RAMP
    from make_osarg_data import final_sample
    set_style()
    fig, axs = plt.subplots(2, 3, figsize=(21.0, 12.5))
    tc = {1: ACCENT, 2: BLUE_RAMP[5]}
    # (a) bulge peak vs log P quartile
    ax = axs[0, 0]
    for name, ls, mk in [("zhang24", ":", "o"), ("dr4recal", "--", "s"), ("final", "-", "D")]:
        for tier in [1, 2]:
            r = np.array(bul[name][tier]["logp"])
            ax.errorbar(r[:, 0], r[:, 1], yerr=r[:, 2], color=tc[tier], ls=ls, marker=mk, ms=6, lw=1.6, capsize=2,
                        label=f"Tier {tier}, {'Zhang+24 relation' if name == 'zhang24' else 'DR4-parallax slope and zero point' if name == 'dr4recal' else 'final relation'}")
    ax.axhline(8.122, color=INK_2, lw=0.8)
    ax.text(2.0, 8.16, "R0 = 8.122 kpc", fontsize=8, color=INK_2)
    for tier in [1, 2]:
        pk, e = nb[f"Tier {tier} corrected error model"][4]
        ax.axhspan(pk - e, pk + e, color=tc[tier], alpha=0.15, lw=0)
    ax.text(2.0, 7.0, "shaded: peak expected for an unbiased scale\n(N-body bulge with each tier's error model)", fontsize=7, color=INK_2)
    ax.set_xlabel("log P (quartile median)")
    ax.set_ylabel("peak of PL distance toward the bulge (kpc)")
    ax.set_title("(a) bulge test, |l| < 4°, 3° < |b| < 8°: no parallaxes used", loc="left")
    ax.legend(fontsize=7, loc="upper left", ncol=2)
    # (b) held-out ln(d_PL plx), final vs Zhang+24
    ax = axs[0, 1]
    bins = np.arange(-1.5, 1.51, 0.03)
    from dr4_lalpv_feature_scan_for_distance_quality import mw_metrics
    d0 = rel["zhang24"]
    hold = ((d0["source_id"] // 7) % 2 == 1).to_numpy()
    fixed10 = d0["ok"].to_numpy() & (d0["poe_pred"] > 10).to_numpy() & hold
    for name, ls in [("zhang24", ":"), ("final", "-")]:
        dd = rel[name]
        for tier in [1, 2]:
            vals = dd.loc[fixed10 & (dd["tier"] == tier).to_numpy(), "delta"]
            mm = mw_metrics(vals)
            ax.hist(np.clip(vals, -1.5, 1.5), bins=bins, density=True, histtype="step", lw=1.5, ls=ls, color=tc[tier],
                    label=f"Tier {tier}, {'Zhang+24' if name == 'zhang24' else 'final'}: N {mm['N']:,}, rsd {mm['rsd']:.3f}, > 20% off "
                          f"{100 * mm['f20']:.1f}%, > 50% {100 * mm['f50']:.1f}%")
    ax.axvline(0, color=INK_2, lw=0.6)
    ax.set_xlabel(r"ln($d_{PL}\,\varpi$), DR4 parallax − tentative_parallax_bias")
    ax.set_ylabel("density")
    ax.set_title("(b) held-out half, predicted parallax_over_error > 10 (same stars for both)", loc="left")
    ax.legend(fontsize=7, loc="upper left")
    # (c) error vs PL distance: data vs injection-recovery
    ax = axs[0, 2]
    for tier in [1, 2]:
        for lab, mk, fill, ls, txt in [(f"data Tier {tier}", "o", True, "-", f"measured, data Tier {tier}"),
                                       (f"injection Tier {tier}", "o", False, "--", f"recovered, corrected model injected, Tier {tier}"),
                                       (f"injection as-measured Tier {tier}", "s", False, ":", f"recovered, as-measured model injected, Tier {tier}")]:
            r = fits[(fits["label"] == lab) & ~fits["model_slice"]]
            ax.plot(r["med_d"], 100 * r["half68"], marker=mk, ms=7, lw=1.4, color=tc[tier], mfc=tc[tier] if fill else "white",
                    ls=ls, label=txt)
        ax.axhline(100 * inputs[tier]["half68"], color=tc[tier], lw=0.8, ls=":")
    ax.set_xlabel("median PL distance of the slice (kpc)")
    ax.set_ylabel("68% half-width of ln(d_PL / d_true) (%)")
    ax.set_title("(c) measured error vs distance; open: models injected (N-body lines of sight) and re-measured\n(thin dotted lines: the corrected model's true 68% half-width, distance-independent)", loc="left")
    ax.legend(fontsize=7)
    # (d) pipeline error model in distance modulus
    ax = axs[1, 0]
    x = np.linspace(-2.0, 2.0, 801)
    for tier in [1, 2]:
        q = inputs[tier]
        s1, s2, mu2 = q["s1"] / LN_PER_MAG, q["s2"] / LN_PER_MAG, q["mu2"] / LN_PER_MAG
        pdf = (1 - q["f"]) * np.exp(-0.5 * (x / s1) ** 2) / (s1 * np.sqrt(2 * np.pi)) + q["f"] * np.exp(-0.5 * ((x - mu2) / s2) ** 2) / (s2 * np.sqrt(2 * np.pi))
        ax.plot(x, pdf, color=tc[tier], lw=2, label=f"Tier {tier}, corrected (recommended): core {s1:.3f} mag, f {q['f']:.2f} (shift {mu2:+.2f}, width {s2:.2f} mag)")
        qm = measured[tier]
        s1m, s2m, mu2m = qm["s1"] / LN_PER_MAG, qm["s2"] / LN_PER_MAG, qm["mu2"] / LN_PER_MAG
        pdfm = (1 - qm["f"]) * np.exp(-0.5 * (x / s1m) ** 2) / (s1m * np.sqrt(2 * np.pi)) + qm["f"] * np.exp(-0.5 * ((x - mu2m) / s2m) ** 2) / (s2m * np.sqrt(2 * np.pi))
        ax.plot(x, pdfm, color=tc[tier], lw=1, ls="--", label=f"Tier {tier}, as measured: core {s1m:.3f} mag, f {qm['f']:.2f}")
    for sd, ls in [(0.208, "--"), (0.271, ":")]:
        ax.plot(x, np.exp(-0.5 * (x / sd) ** 2) / (sd * np.sqrt(2 * np.pi)), color=INK_2, ls=ls, lw=1.3, label=f"Gaussian σ_DM {sd} mag")
    ax.set_yscale("log")
    ax.set_ylim(1e-3, 5)
    ax.set_xlabel("distance-modulus error (mag); positive: star placed too far")
    ax.set_ylabel("probability density")
    ax.set_title(f"(d) error model for the pipeline (PL distance {MODEL_SLICE[0]}–{MODEL_SLICE[1]} kpc)", loc="left")
    ax.legend(fontsize=7, loc="upper left")
    # (e) mean v_R, Tier 1 with the final distances
    ax = axs[1, 1]
    cdiv = LinearSegmentedColormap.from_list("div", ["#1f5fbf", "#9ec5f4", "#f2f1ee", "#f4a582", "#b2182b"])
    w = g[g["has_6d"] & (g["tier"] == 1) & (g["z"].abs() < 1)]
    vR = (w["x"] * w["vx"] + w["y"] * w["vy"]) / np.hypot(w["x"], w["y"])
    e = np.arange(-8, 8.01, 0.4)
    H, _, _ = np.histogram2d(w["x"], w["y"], bins=[e, e])
    S, _, _ = np.histogram2d(w["x"], w["y"], bins=[e, e], weights=vR)
    M = np.where(H >= 10, S / np.maximum(H, 1), np.nan)
    im = ax.pcolormesh(e, e, M.T, cmap=cdiv, vmin=-60, vmax=60)
    plt.colorbar(im, ax=ax, label="mean v_R (km/s)")
    ax.plot([-5 * np.cos(np.radians(26)), 5 * np.cos(np.radians(26))], [5 * np.sin(np.radians(26)), -5 * np.sin(np.radians(26))], "k--", lw=0.8)
    ax.set_aspect("equal")
    ax.set_xlabel("x (kpc)")
    ax.set_ylabel("y (kpc)")
    qa, qn, qf = kin["Tier 1"]
    ax.set_title(f"(e) Tier 1, final distances, |z| < 1: m=2 {qa['amp']:.1f} ± {qa['amp_err']:.1f} km/s at {qa['node']:+.0f}°;\n"
                 f"near {qn['amp']:.1f} at {qn['node']:+.0f}°, far {qf['amp']:.1f} at {qf['node']:+.0f}°", loc="left")
    # (f) radial distribution of the 6D stars
    ax = axs[1, 2]
    fs = final_sample()
    rb = np.arange(0, 12.01, 0.25)
    ax.hist(np.hypot(fs["x"], fs["y"]), bins=rb, histtype="step", color="k", lw=1.6, label=f"DR3 paper sample: {len(fs['x']):,} (R < 6, |z| < 2: "
            f"{np.sum((np.hypot(fs['x'], fs['y']) < 6) & (np.abs(fs['z']) < 2)):,})")
    for lab, col in [("Tier 1", ACCENT), ("Tier 1 + 2", BLUE_RAMP[5])]:
        w = g[g["has_6d"] & ((g["tier"] == 1) if lab == "Tier 1" else (g["tier"] > 0))]
        ax.hist(w["R"], bins=rb, histtype="step", color=col, lw=1.6, label=f"DR4 {lab}, final distances: {cnt[lab]['all']:,} (R < 6, |z| < 2: {cnt[lab]['R6z2']:,})")
    ax.set_xlabel("Galactocentric R (kpc)")
    ax.set_ylabel("stars with full 6D per 0.25 kpc")
    ax.set_title("(f) full-6D stars: valid DR4 RV + proper motion + PL distance", loc="left")
    ax.legend(fontsize=7)
    t1, t2 = pars[1], pars[2]
    fig.text(0.01, 0.005, f"Final relation (W_JKs): Tier 1 M = {t1['b']:.3f} {t1['a']:+.3f} (log P − 1.75); Tier 2 M = {t2['b']:.3f} {t2['a']:+.3f} (log P − 2.7); "
             f"zero points fixed at Zhang+24 (LMC) at the pivot; slopes and parallax offsets ({1000 * t1['dzp']:+.1f} / {1000 * t2['dzp']:+.1f} µas) "
             f"fitted to DR4 parallaxes, tuning half. All numbers on the held-out half.",
             fontsize=8, color=INK_2)
    fig.tight_layout(rect=(0, 0.015, 1, 1))
    savefig(fig, "gaia_dr4_lpv/lalpv_dr4_final_distances_error_model_for_pipeline_bulge_test_and_6d_sample")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["diagnose", "syst", "bulge", "evaluate", "counts", "final", "periods"])
    ap.add_argument("--only-new", action="store_true", help="evaluate: only dwl_shared and dwl_ered")
    ap.add_argument("--relation", choices=["zhang24", "dr4recal", "plc", "plc_dwl", "plc2"], default="zhang24")
    a = ap.parse_args()
    if a.stage == "counts":
        return counts()
    d = prepare()
    if a.stage == "bulge":
        bulge(d, a.relation)
    elif a.stage == "evaluate":
        evaluate(d, only_new=a.only_new)
    elif a.stage == "final":
        final(d)
    else:
        {"diagnose": diagnose, "syst": syst, "periods": periods}[a.stage](d)


if __name__ == "__main__":
    main()
