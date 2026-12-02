"""Step 2 of making the DR4 LA-LPV distances at least as good as DR3's: cumulative cuts chosen on the TUNING half of the
parallax-validation stars (dr4_lalpv_feature_scan_for_distance_quality.py), then judged on the HELD-OUT half and the LMC.

Stage "steps": cumulative cut sequences for the OSARG and LSP windows; for every step the MW metric on the tuning half
  (delta_obs = ln(d_PL x parallax), parallax = DR4 parallax - tentative_parallax_bias, clipped at 1e-3 so negative
  parallaxes count as bad; outside the MCs, RUWE < 1.4, predicted parallax_over_error > 10; f20 = |delta_obs| > ln 1.2,
  f50 = > ln 1.5), the LMC residual metric (r < 8 deg), the number of field stars and of field stars with
  4 < d_PL < 12 kpc (bar distances). Reference: the paper's final stars with their DR3 PL distance (both halves).
Stage "variants": extinction-independent variants (no J-Ks / Delta W cuts, which are reddened in the plane).
Stage "final": the adopted selection (chosen on the tuning half, from "variants"):
  Tier 1 (OSARG): recipe (dominant period 1.6 < log P < 1.9, G semi-amplitude < 0.15, sigma_M < 0.4, 2MASS AAA) and
          trimmed_range_mag_g_fov >= 0.15 mag (DR3's catalogue condition QR5 > 0.1, tightened);
  Tier 2 (LSP):   recipe in the 2.4-2.9 window, log P >= 2.5, chemical_type not C, trimmed range 0.1-0.3 mag.
  PL recalibration with DR4 parallaxes on the tuning half: M = a (log P - p0) + b, delta = ln(d_PL/d_true) a mixture
  (core N(0, s1) + outliers N(mu2, s2)), parallax ~ N(e^delta / d_PL, 1.1 sigma) (as measure_lalpv_distance_error_vs_
  dr4_parallax.fit), predicted parallax_over_error > 5 from the paper's relation (fixed, so the sample does not depend
  on the fit).
  Held-out half: the quick metric with the paper's and the recalibrated relation; the mixture distance-error fit overall
  and in d_PL slices, against the paper's final stars with their DR3 distance (held-out half of them).
  Kinematics: tiers with a valid DR4 RV (DR4 astrometry), v_R m = 2 at R 1-4 kpc, near and far sides.
    --relation zhang24 (default) keeps the Zhang+24 relations for the distances; --relation dr4recal uses the recalibration
  (its slopes, -2.1, are NOT confirmed by the LMC: see stage slopecheck).
  Outputs: data/gaia_dr4_lalpv_improved_selection_<relation>_relation.csv;
  figures/gaia_dr4_lpv/lalpv_dr4_improved_selection_distance_error_vs_dr3_and_vR_map_<relation>_relation.png
Stage "slopecheck": is the flat slope of the DR4-parallax recalibration real? (LMC slopes, residual trend with log P,
  the fit under different parallax-precision selections.)
Run: python scripts/dr4_lalpv_improved_selection_and_pl_recalibration.py steps | variants | final | slopecheck
"""
import argparse

import numpy as np
import pandas as pd

from common import DATA_DIR
from dr4_lalpv_feature_scan_for_distance_quality import FEATURES, derive, mw_metrics, lmc_metrics, fmt_mw, fmt_lmc
from zhang2024_lalpv_selection_dr3_vs_dr4 import SIG_MAX, AMP_MAX, DM_LMC


def load():
    d = pd.read_parquet(FEATURES)
    r = derive(d, "dominant")
    d = pd.concat([d, r], axis=1)
    d["plx"] = d["parallax"] - d["tentative_parallax_bias"]
    d["delta"] = np.log(np.clip(d["d_pl"] * d["plx"], 1e-3, None))
    d["field"] = (d["sep_lmc"] >= 12) & (d["sep_smc"] >= 6)
    d["tune"] = (d["source_id"] // 7) % 2 == 0
    d["val"] = d["field"] & (d["ruwe"] < 1.4) & np.isfinite(d["plx"]) & ((1 / d["d_pl"]) / d["parallax_error"] > 10)
    d["lmc"] = d["sep_lmc"] < 8
    d["res_lmc"] = d["W"] - (d["M"] + DM_LMC)
    d["jk"] = d["j_m"] - d["ks_m"]
    d["dW"] = (d["model_rp"] - 1.3 * (d["model_bp"] - d["model_rp"])) - d["W"]
    A = d[["a0", "a1", "a2"]].to_numpy()
    Am = np.where(np.isfinite(A), A, -np.inf)
    i2 = np.argsort(-Am, axis=1)[:, 1]
    rr = np.arange(len(d))
    d["a2_over_dom"] = np.where(d["n_per"] >= 2, A[rr, i2] / d["amp"], np.nan)
    d["base"] = (d["seq"] != "") & (d["amp"] < AMP_MAX) & (d["sig_M"] < SIG_MAX)
    return d


def report(d, m, label, half="tune"):
    v = d["val"] & m & (d[half] if half == "tune" else ~d["tune"])
    f = d["field"] & m
    nb = np.sum(f & (d["d_pl"] > 4) & (d["d_pl"] < 12))
    print(f"  {label:<44} MW {fmt_mw(mw_metrics(d.loc[v, 'delta']))} | LMC {fmt_lmc(lmc_metrics(d.loc[d['lmc'] & m, 'res_lmc']))} "
          f"| field {f.sum():7,}, 4<d<12 {nb:7,}")


def steps(d):
    pv = (d["sig_M3"] < SIG_MAX) & d["field"] & (d["ruwe"] < 1.4) & np.isfinite(d["plx"]) & ((1 / d["d_pl3"]) / d["parallax_error"] > 10)
    ref = mw_metrics(np.log(np.clip(d.loc[pv, "d_pl3"] * d.loc[pv, "plx"], 1e-3, None)))
    print(f"REFERENCE, paper's final stars with their DR3 PL distance: {fmt_mw(ref)}")
    o = d["base"] & (d["seq"] == "OSARG")
    seqO = [("recipe, OSARG window", o),
            ("+ amplitude >= 0.03", d["amp"] >= 0.03), ("+ amplitude >= 0.05", d["amp"] >= 0.05),
            ("+ trimmed G range >= 0.1 (DR3 QR5)", d["trimmed_range_mag_g_fov"] >= 0.1),
            ("+ J-Ks >= 1.2", d["jk"] >= 1.2), ("+ chemical_type O", d["chemical_type"].str.strip() == "O"),
            ("+ Delta W < 0", d["dW"] < 0), ("+ no weak 2nd period (ratio >= 0.25 or one)", ~(d["a2_over_dom"] < 0.25)),
            ("+ log P < 1.8", d["logp"] < 1.8)]
    print("\nOSARG window, cumulative cuts (tuning half):")
    m = np.ones(len(d), bool)
    for lab, c in seqO:
        m = m & c.to_numpy(bool)
        report(d, m, lab)
    print("  alternatives from 'recipe, OSARG window':")
    for lab, c in [("amplitude >= 0.05 only", d["amp"] >= 0.05), ("trimmed range >= 0.15 only", d["trimmed_range_mag_g_fov"] >= 0.15),
                   ("Delta W < 0 only", d["dW"] < 0), ("DR3 best_class_score > 0.8 only", d["dr3_best_class_score"] > 0.8),
                   ("amplitude >= 0.05 & Delta W < 0", (d["amp"] >= 0.05) & (d["dW"] < 0)),
                   ("amplitude >= 0.04 & J-Ks >= 1.2 & Delta W < 0", (d["amp"] >= 0.04) & (d["jk"] >= 1.2) & (d["dW"] < 0)),
                   ("amplitude >= 0.05 & J-Ks >= 1.2 & Delta W < 0 & O", (d["amp"] >= 0.05) & (d["jk"] >= 1.2) & (d["dW"] < 0) & (d["chemical_type"].str.strip() == "O"))]:
        report(d, o & c.to_numpy(bool), lab)
    l = d["base"] & (d["seq"] == "LSP")
    seqL = [("recipe, LSP window", l), ("+ log P >= 2.5", d["logp"] >= 2.5),
            ("+ not C (chemical_type != C)", d["chemical_type"].str.strip() != "C"), ("+ J-Ks < 1.4", d["jk"] < 1.4),
            ("+ Delta W >= -0.4", d["dW"] >= -0.4), ("+ trimmed G range 0.1-0.3", (d["trimmed_range_mag_g_fov"] >= 0.1) & (d["trimmed_range_mag_g_fov"] < 0.3)),
            ("+ 2nd period ratio < 0.3 (B-like companion)", (d["n_per"] >= 2) & ~(d["a2_over_dom"] < 0) & (d[["p0", "p1", "p2"]].min(axis=1) / (10 ** d["logp"]) < 0.3))]
    print("\nLSP window, cumulative cuts (tuning half):")
    m = np.ones(len(d), bool)
    for lab, c in seqL:
        m = m & c.to_numpy(bool)
        report(d, m, lab)


def variants(d):
    """Extinction-independent variants only (no J-Ks / Delta W: J-Ks is reddened in the plane, which would make the
    selection position-dependent)."""
    o = d["base"] & (d["seq"] == "OSARG")
    tr = d["trimmed_range_mag_g_fov"]
    print("OSARG window, extinction-independent variants (tuning half):")
    for lab, c in [("amp >= 0.05", d["amp"] >= 0.05), ("amp >= 0.04", d["amp"] >= 0.04), ("amp 0.05-0.12", (d["amp"] >= 0.05) & (d["amp"] < 0.12)),
                   ("trimmed range >= 0.15", tr >= 0.15), ("trimmed range >= 0.2", tr >= 0.2), ("trimmed range 0.15-0.4", (tr >= 0.15) & (tr < 0.4)),
                   ("amp >= 0.05 OR trimmed range >= 0.15", (d["amp"] >= 0.05) | (tr >= 0.15)),
                   ("amp >= 0.04 AND trimmed range >= 0.15", (d["amp"] >= 0.04) & (tr >= 0.15)),
                   ("amp >= 0.05 AND not C", (d["amp"] >= 0.05) & (d["chemical_type"].str.strip() != "C"))]:
        report(d, o & c.to_numpy(bool), lab)
    l = d["base"] & (d["seq"] == "LSP")
    print("LSP window, extinction-independent variants (tuning half):")
    for lab, c in [("log P >= 2.5 & not C", (d["logp"] >= 2.5) & (d["chemical_type"].str.strip() != "C")),
                   ("log P >= 2.5 & not C & trimmed range 0.1-0.3", (d["logp"] >= 2.5) & (d["chemical_type"].str.strip() != "C") & (tr >= 0.1) & (tr < 0.3)),
                   ("log P >= 2.55 & O & trimmed range 0.1-0.3", (d["logp"] >= 2.55) & (d["chemical_type"].str.strip() == "O") & (tr >= 0.1) & (tr < 0.3)),
                   ("log P >= 2.5 & not C & trimmed range 0.1-0.25 & amp 0.02-0.07", (d["logp"] >= 2.5) & (d["chemical_type"].str.strip() != "C") & (tr >= 0.1) & (tr < 0.25) & (d["amp"] >= 0.02) & (d["amp"] < 0.07))]:
        report(d, l & c.to_numpy(bool), lab)


def tiers(d):
    tr = d["trimmed_range_mag_g_fov"]
    t1 = d["base"] & (d["seq"] == "OSARG") & (tr >= 0.15)
    t2 = d["base"] & (d["seq"] == "LSP") & (d["logp"] >= 2.5) & (d["chemical_type"].str.strip() != "C") & (tr >= 0.1) & (tr < 0.3)
    return t1.to_numpy(bool), t2.to_numpy(bool)


def pl_fit(W, logp, plx, splx, p0, a0, b0, k=1.1):
    from scipy.optimize import minimize
    from measure_lalpv_distance_error_vs_dr4_parallax import GRID, prior

    def unpack(t):
        a, b, ls1, lf, mu2, lds2 = t
        s1 = np.exp(ls1)
        return a, b, s1, 1 / (1 + np.exp(-lf)), mu2, s1 + np.exp(lds2)

    eg = np.exp(GRID)[None, :]

    def nll(t):
        a, b, s1, f, mu2, s2 = unpack(t)
        dp = 10 ** ((W - (a * (logp - p0) + b)) / 5 - 2)
        r2 = ((plx[:, None] - eg / dp[:, None]) / (k * splx[:, None])) ** 2
        like = (np.exp(-0.5 * r2) @ prior(0.0, s1, f, mu2, s2)) / (k * splx)
        return -np.sum(np.log(like + 1e-300))

    best = None
    for st in [(a0, b0, np.log(0.12), -1.5, 0.3, np.log(0.3)), (a0, b0, np.log(0.12), -1.5, -0.3, np.log(0.3))]:
        r = minimize(nll, np.array(st, float), method="L-BFGS-B",
                     bounds=[(a0 - 3, a0 + 3), (b0 - 1, b0 + 1), (np.log(0.02), np.log(0.6)), (-8, 4), (-1.5, 1.5), (np.log(0.02), np.log(3))])
        if best is None or r.fun < best.fun:
            best = r
    return unpack(best.x)


def final(d, relation="zhang24"):
    from measure_lalpv_distance_error_vs_dr4_parallax import fit, summary
    from zhang2024_lalpv_selection_dr3_vs_dr4 import SEQ
    rng = np.random.default_rng(31)
    t1, t2 = tiers(d)
    hold = ~d["tune"].to_numpy(bool)
    tune = ~hold
    field = d["field"].to_numpy(bool)
    pv = (d["ruwe"] < 1.4).to_numpy() & np.isfinite(d["plx"]).to_numpy() & (d["parallax_error"] > 0).to_numpy()
    poe_pred = ((1 / d["d_pl"]) / d["parallax_error"]).to_numpy()
    print(f"Tier 1 (OSARG, trimmed range >= 0.15): {t1.sum():,} ({np.sum(t1 & field):,} outside the MCs); "
          f"Tier 2 (LSP): {t2.sum():,} ({np.sum(t2 & field):,})")
    # ---- PL recalibration on the tuning half ----
    newM = d["M"].to_numpy().copy()
    recal = {}
    for name, t, p0 in [("OSARG", t1, 1.75), ("LSP", t2, 2.7)]:
        m_ = t & tune & field & pv & (poe_pred > 5)
        idx = np.flatnonzero(m_)
        if len(idx) > 30000:
            idx = rng.choice(idx, 30000, replace=False)
        q = SEQ[name]
        a0, b0 = q["a"], q["a"] * p0 + q["b"]
        a, b, s1, f, mu2, s2 = pl_fit(d["W"].to_numpy()[idx], d["logp"].to_numpy()[idx], d["plx"].to_numpy()[idx],
                                      d["parallax_error"].to_numpy()[idx], p0, a0, b0)
        recal[name] = (a, b, p0)
        print(f"  PL {name} (tuning half, N {len(idx):,}): paper M = {a0:.3f} (log P - {p0}) {b0:+.3f} -> DR4 {a:.3f} (log P - {p0}) {b:+.3f}; "
              f"core {100 * s1:.1f}% in distance ({s1 / 0.4605:.3f} mag), outliers f {f:.3f} (x{np.exp(mu2):.2f}, width {s2:.2f})")
        if relation == "dr4recal":
            newM[t] = a * (d["logp"].to_numpy()[t] - p0) + b
    d["d_pl_new"] = 10 ** ((d["W"] - newM) / 5 - 2)
    d["delta_new"] = np.log(np.clip(d["d_pl_new"] * d["plx"], 1e-3, None))
    # ---- held-out half: quick metric ----
    val = d["val"].to_numpy(bool)
    refm = (d["sig_M3"] < SIG_MAX).to_numpy() & field & pv & (((1 / d["d_pl3"]) / d["parallax_error"]).to_numpy() > 10)
    print("\nHELD-OUT half, quick metric (predicted poe > 10 from the paper's relation):")
    print(f"  {'paper final stars, DR3 PL (all)':<40} {fmt_mw(mw_metrics(np.log(np.clip(d.loc[refm, 'd_pl3'] * d.loc[refm, 'plx'], 1e-3, None))))}")
    print(f"  {'paper final stars, DR3 PL (held-out)':<40} {fmt_mw(mw_metrics(np.log(np.clip(d.loc[refm & hold, 'd_pl3'] * d.loc[refm & hold, 'plx'], 1e-3, None))))}")
    for lab, t in [("DR4 recipe", d["base"].to_numpy(bool)), ("Tier 1 (OSARG)", t1), ("Tier 2 (LSP)", t2), ("Tier 1 + 2", t1 | t2)]:
        m_ = val & hold & t
        print(f"  {lab + ', paper relation':<40} {fmt_mw(mw_metrics(d.loc[m_, 'delta']))}")
        if lab != "DR4 recipe":
            if relation == "dr4recal":
                print(f"  {lab + ', DR4-recalibrated':<40} {fmt_mw(mw_metrics(d.loc[m_, 'delta_new']))}")
    # ---- held-out half: mixture error fit, overall and by d_PL ----
    print("\nHELD-OUT half, mixture distance-error fit (predicted poe > 5, RUWE < 1.4, <= 30,000 stars):")
    rows = []

    def mix(lab, m_, dcol, sl=None):
        idx = np.flatnonzero(m_)
        if len(idx) < 300:
            print(f"  {lab}: {len(idx)} stars, skipped"); return
        if len(idx) > 30000:
            idx = rng.choice(idx, 30000, replace=False)
        p, _ = fit(d["plx"].to_numpy()[idx], d["parallax_error"].to_numpy()[idx], d[dcol].to_numpy()[idx])
        sm = summary(p)
        rows.append(dict(sample=lab, slice=sl, N=len(idx), **sm))
        print(f"  {lab}: N {len(idx):,}; core bias {sm['core_bias_pct']:+.1f}%, core {sm['core_err_pct']:.1f}%; f {sm['f_out']:.3f} "
              f"(x{np.exp(sm['mu2']):.2f}, width {sm['s2']:.2f}); 68% half-width {sm['half68_pct']:.1f}%; > 20% off {100 * sm['p_gt20']:.0f}%, "
              f"> 50% off {100 * sm['p_gt50']:.0f}%")

    pred3 = ((1 / d["d_pl3"]) / d["parallax_error"]).to_numpy()
    prednew = ((1 / d["d_pl_new"]) / d["parallax_error"]).to_numpy()
    ref_all = (d["sig_M3"] < SIG_MAX).to_numpy() & field & pv & hold
    mix("paper final stars, DR3 PL", ref_all & (pred3 > 5), "d_pl3")
    mix(f"Tier 1, {relation} relation", t1 & field & pv & hold & (prednew > 5), "d_pl_new")
    mix(f"Tier 2, {relation} relation", t2 & field & pv & hold & (prednew > 5), "d_pl_new")
    mix(f"Tier 1 + 2, {relation} relation", (t1 | t2) & field & pv & hold & (prednew > 5), "d_pl_new")
    for lo, hi in [(0, 2), (2, 3.5), (3.5, 6), (6, 10)]:
        r3 = (d["d_pl3"] >= lo).to_numpy() & (d["d_pl3"] < hi).to_numpy()
        rn = (d["d_pl_new"] >= lo).to_numpy() & (d["d_pl_new"] < hi).to_numpy()
        mix(f"  d_PL {lo}-{hi} kpc, paper final stars, DR3 PL", ref_all & (pred3 > 5) & r3, "d_pl3", f"{lo}-{hi}")
        mix(f"  d_PL {lo}-{hi} kpc, Tier 1", t1 & field & pv & hold & (prednew > 5) & rn, "d_pl_new", f"{lo}-{hi}")
        mix(f"  d_PL {lo}-{hi} kpc, Tier 2", t2 & field & pv & hold & (prednew > 5) & rn, "d_pl_new", f"{lo}-{hi}")
    pd.DataFrame(rows).to_csv(DATA_DIR / f"dr4_lalpv_improved_selection_distance_error_fits_{relation}_relation.csv", index=False)
    # ---- LMC check with the recalibrated relation ----
    print(f"\nLMC (r < 8 deg), residual about the relation + 18.48 (Zhang+24 | {relation}):")
    for lab, t in [("Tier 1", t1), ("Tier 2", t2)]:
        m_ = d["lmc"].to_numpy() & t
        r_old = d.loc[m_, "res_lmc"]
        r_new = d.loc[m_, "W"] - (newM[m_] + DM_LMC)
        print(f"  {lab}: {fmt_lmc(lmc_metrics(r_old))} | median {np.median(r_new):+.2f}")
    # ---- counts, kinematics ----
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from observe import to_galactocentric
    from select_galactic_field_orich_miras_gaia_2mass import read_dr4_columns
    from test_dr4_mira_vR_quadrupole_vs_osarg import m2
    keep = (t1 | t2) & field
    g = d.loc[keep, ["source_id", "dr3_source_id", "ra", "dec", "seq", "logp", "amp", "trimmed_range_mag_g_fov", "chemical_type", "W",
                     "d_pl", "d_pl_new", "sig_M3"]].copy()
    g["tier"] = np.where(g["seq"] == "OSARG", 1, 2)
    ids = g["source_id"].to_numpy(np.int64)
    g = g.merge(read_dr4_columns("gaiadr4_lpv_astrometry.fits", ids, ["pmra", "pmdec"]), on="source_id", how="left")
    g = g.merge(read_dr4_columns("gaiadr4_lpv_rvs.fits", ids, ["radial_velocity_single", "radial_velocity_single_is_valid"]), on="source_id", how="left")
    g["rv_valid"] = g["radial_velocity_single_is_valid"].astype(str).str.strip().str.lower().isin(["true", "1", "t"])
    c = SkyCoord(ra=g["ra"].to_numpy() * u.deg, dec=g["dec"].to_numpy() * u.deg)
    g["l"], g["b"] = c.galactic.l.deg, c.galactic.b.deg
    x = -8.122 + g["d_pl_new"] * np.cos(np.radians(g["b"])) * np.cos(np.radians(g["l"]))
    y = g["d_pl_new"] * np.cos(np.radians(g["b"])) * np.sin(np.radians(g["l"]))
    g["R_approx"] = np.hypot(x, y)
    g["in_paper_final"] = g["sig_M3"] < SIG_MAX
    for lab, m_ in [("Tier 1", g["tier"] == 1), ("Tier 2", g["tier"] == 2), ("Tier 1 + 2", g["tier"] > 0)]:
        print(f"  {lab}: field {m_.sum():,}; with a valid DR4 RV {np.sum(m_ & g['rv_valid']):,}; R < 5 kpc {np.sum(m_ & (g['R_approx'] < 5)):,} "
              f"(valid RV {np.sum(m_ & (g['R_approx'] < 5) & g['rv_valid']):,}); in the paper's final sample {np.sum(m_ & g['in_paper_final']):,}")
    v = g[g["rv_valid"] & np.isfinite(g["pmra"])].copy()
    cc = SkyCoord(ra=v["ra"].to_numpy() * u.deg, dec=v["dec"].to_numpy() * u.deg, pm_ra_cosdec=v["pmra"].to_numpy() * u.mas / u.yr,
                  pm_dec=v["pmdec"].to_numpy() * u.mas / u.yr).galactic
    X, Y, Z, VX, VY, VZ = to_galactocentric(v["l"].to_numpy(), v["b"].to_numpy(), v["d_pl_new"].to_numpy(), cc.pm_l_cosb.to_value(u.mas / u.yr),
                                            cc.pm_b.to_value(u.mas / u.yr), v["radial_velocity_single"].to_numpy())
    v["x"], v["y"], v["z"], v["vx"], v["vy"], v["vz"] = X, Y, Z, VX, VY, VZ
    print("\nv_R m = 2 at R 1-4 kpc, |z| < 1 kpc (DR3 paper sample: all 20.1 at -11, near 19.8 at -13, far 21.4 at -7):")
    kin = {}
    for lab, m_ in [("Tier 1", v["tier"] == 1), ("Tier 2", v["tier"] == 2), ("Tier 1 + 2", v["tier"] > 0)]:
        s_ = v[m_]
        qa, qn, qf = m2(s_, 1, 4), m2(s_[s_["x"] < 0], 1, 4), m2(s_[s_["x"] > 0], 1, 4)
        kin[lab] = (s_, qa, qn, qf)
        print(f"  {lab}: N {len(s_):,}; all {qa['amp']:.1f} +- {qa['amp_err']:.1f} @ {qa['node']:+.1f} +- {qa['node_err']:.1f}; near {qn['amp']:.1f} +- "
              f"{qn['amp_err']:.1f} @ {qn['node']:+.0f}; far {qf['amp']:.1f} +- {qf['amp_err']:.1f} @ {qf['node']:+.0f}")
    out = DATA_DIR / f"gaia_dr4_lalpv_improved_selection_{relation}_relation.csv"
    g.drop(columns=["R_approx"]).to_csv(out, index=False)
    print(f"wrote {out} ({len(g):,} rows: tier, d_pl_new = distance with the {relation} relation, d_pl = Zhang+24 relation)")
    # ---------------- figure ----------------
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm, LinearSegmentedColormap
    from common import set_style, savefig, CMAP_SEQ, ACCENT, INK_2, BLUE_RAMP
    cdiv = LinearSegmentedColormap.from_list("div", ["#1f5fbf", "#9ec5f4", "#f2f1ee", "#f4a582", "#b2182b"])
    set_style()
    fig, axs = plt.subplots(2, 3, figsize=(21.0, 12.5))
    ax = axs[0, 0]
    bins = np.arange(-1.5, 1.51, 0.03)
    hv = val & hold
    for lab, vals, col, ls in [("paper final stars, DR3 PL", np.log(np.clip(d.loc[refm & hold, "d_pl3"] * d.loc[refm & hold, "plx"], 1e-3, None)), "k", "-"),
                               ("DR4 recipe (Zhang+24 cuts)", d.loc[hv & d["base"].to_numpy(bool), "delta"], "#b9b8b3", "-"),
                               (f"Tier 1 (OSARG), {relation} relation", d.loc[hv & t1, "delta_new"], ACCENT, "-"),
                               (f"Tier 2 (LSP), {relation} relation", d.loc[hv & t2, "delta_new"], BLUE_RAMP[5], "--")]:
        mm = mw_metrics(vals)
        ax.hist(np.clip(vals, -1.5, 1.5), bins=bins, density=True, histtype="step", lw=1.6, color=col, ls=ls,
                label=f"{lab}: N {mm['N']:,}, > 20% off {100 * mm['f20']:.0f}%, > 50% {100 * mm['f50']:.0f}%")
    ax.axvline(0, color=INK_2, lw=0.6)
    ax.set_xlabel(r"ln($d_{PL}\,\varpi$) (positive: PL too far); DR4 parallax − tentative_parallax_bias")
    ax.set_ylabel("density"); ax.legend(loc="upper left", fontsize=7)
    ax.set_title("(a) held-out half, predicted parallax_over_error > 10", loc="left")
    rt = pd.DataFrame(rows)
    sl = rt[rt["slice"].notna()].copy()
    sl["kind"] = np.where(sl["sample"].str.contains("paper"), "paper final stars, DR3 PL",
                          np.where(sl["sample"].str.contains("Tier 1"), "Tier 1 (OSARG)", "Tier 2 (LSP)"))
    mids = {"0-2": 1.0, "2-3.5": 2.75, "3.5-6": 4.75, "6-10": 8.0}
    for ax, key, lab in [(axs[0, 1], "p_gt20", "fraction more than 20% off"), (axs[0, 2], "half68_pct", "68% half-width of ln(d_PL/d_true) (%)")]:
        for kind, col, mk in [("paper final stars, DR3 PL", "k", "o"), ("Tier 1 (OSARG)", ACCENT, "s"), ("Tier 2 (LSP)", BLUE_RAMP[5], "^")]:
            q = sl[sl["kind"] == kind]
            ax.plot([mids[x] for x in q["slice"]], q[key], marker=mk, color=col, label=kind)
        ax.set_xlabel("PL distance (kpc)"); ax.set_ylabel(lab); ax.legend(loc="upper left", fontsize=8)
    axs[0, 1].set_title("(b) mixture fit vs DR4 parallaxes, held-out half, by PL distance", loc="left")
    axs[0, 2].set_title("(c) width of the distance-error distribution", loc="left")
    ax = axs[1, 0]
    m_ = d["lmc"].to_numpy() & (t1 | t2)
    ax.scatter(d.loc[m_, "logp"], d.loc[m_, "W"], s=2, lw=0, color=BLUE_RAMP[5], alpha=0.5, rasterized=True, label=f"Tier 1 + 2 in the LMC ({m_.sum():,})")
    for name, (a_, b_, p0) in recal.items():
        q = SEQ[name]
        xl = np.linspace(q["lo"], q["hi"], 10)
        ax.plot(xl, a_ * (xl - p0) + b_ + DM_LMC, color=ACCENT, lw=1.6)
        ax.plot(xl, q["a"] * xl + q["b"] + DM_LMC, color="k", lw=1.0, ls="--")
    ax.set_xlim(1.5, 3.0); ax.set_ylim(14.0, 9.5)
    ax.set_xlabel("log P (DR4 dominant period)"); ax.set_ylabel(r"$W_{JK_s}$ (mag)")
    ax.set_title("(d) LMC; orange: DR4-recalibrated relations + 18.48, dashed: Zhang+24", loc="left")
    ax.legend(loc="upper left", fontsize=8, markerscale=4)
    s_, qa, qn, qf = kin["Tier 1 + 2"]
    e = np.arange(-8, 8.01, 0.5)
    sz = s_[s_["z"].abs() < 1]
    vR = (sz["x"] * sz["vx"] + sz["y"] * sz["vy"]) / np.hypot(sz["x"], sz["y"])
    cnt, _, _ = np.histogram2d(sz["x"], sz["y"], bins=[e, e])
    sm_, _, _ = np.histogram2d(sz["x"], sz["y"], bins=[e, e], weights=vR)
    with np.errstate(invalid="ignore", divide="ignore"):
        mp = np.where(cnt >= 15, sm_ / cnt, np.nan)
    ax = axs[1, 1]
    im = ax.pcolormesh(e, e, mp.T, cmap=cdiv, vmin=-60, vmax=60, rasterized=True)
    t_ = np.radians(-26)
    ax.plot([-5 * np.cos(t_), 5 * np.cos(t_)], [-5 * np.sin(t_), 5 * np.sin(t_)], color="k", lw=0.8, ls="--", label="bar major axis, −26°")
    ax.plot(0, 0, marker="+", ms=12, color="k", mew=1.5, ls="none")
    ax.set_xlim(e[0], e[-1]); ax.set_ylim(e[0], e[-1]); ax.set_aspect("equal"); ax.legend(loc="lower left", fontsize=8)
    ax.set_xlabel("x (kpc)"); ax.set_ylabel("y (kpc)")
    ax.set_title(f"(e) Tier 1 + 2 with a valid DR4 RV, N {len(s_):,}: mean v_R, |z| < 1 kpc\nm = 2 at R 1–4: {qa['amp']:.1f} ± {qa['amp_err']:.1f} km/s at "
                 f"{qa['node']:+.0f}°; near {qn['amp']:.0f} at {qn['node']:+.0f}°, far {qf['amp']:.0f} at {qf['node']:+.0f}°", loc="left")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label=r"mean $v_R$ (km/s)")
    ax = axs[1, 2]
    ef = np.arange(-20, 20.01, 0.25)
    h, _, _ = np.histogram2d(s_["x"], s_["y"], bins=[ef, ef])
    im = ax.pcolormesh(ef, ef, np.ma.masked_equal(h.T, 0), cmap=CMAP_SEQ, norm=LogNorm(vmin=1, vmax=max(h.max(), 2)), rasterized=True)
    ax.plot(-8.122, 0, marker="*", ms=12, color=ACCENT, mec="k", mew=0.5, ls="none")
    ax.plot(0, 0, marker="+", ms=12, color="k", mew=1.5, ls="none")
    ax.set_xlim(ef[0], ef[-1]); ax.set_ylim(ef[0], ef[-1]); ax.set_aspect("equal")
    ax.set_xlabel("x (kpc)"); ax.set_ylabel("y (kpc)")
    ax.set_title(f"(f) face-on density, Tier 1 + 2 with a valid DR4 RV", loc="left")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02, label="stars per 0.25 × 0.25 kpc")
    fig.text(0.01, -0.01, "Tier 1: Zhang+24 recipe, OSARG window, 5–95% G range ≥ 0.15 mag. Tier 2: LSP window, log P ≥ 2.5, not C, range 0.1–0.3 mag. "
             "Cuts chosen on the tuning half (source_id // 7 even); all numbers here on the held-out half. Outside the MCs.", fontsize=8, color=INK_2)
    fig.tight_layout()
    savefig(fig, f"gaia_dr4_lpv/lalpv_dr4_improved_selection_distance_error_vs_dr3_and_vR_map_{relation}_relation")
    return d, rows, kin, t1, t2


def slopecheck(d):
    """Is the flat DR4-parallax slope real? (1) LMC slope of each tier (3-sigma-clipped least squares, 200 bootstraps);
    (2) median ln(d_PL x parallax) with the PAPER relation per 0.05 dex in log P (held-out half, predicted poe > 10);
    (3) the parallax-space PL fit with predicted poe > 5 / 10 / 20 and in d_PL slices (tuning half, <= 15,000 stars)."""
    from zhang2024_lalpv_selection_dr3_vs_dr4 import SEQ
    rng = np.random.default_rng(5)
    t1, t2 = tiers(d)
    hold = ~d["tune"].to_numpy(bool)
    field = d["field"].to_numpy(bool)
    pv = (d["ruwe"] < 1.4).to_numpy() & np.isfinite(d["plx"]).to_numpy() & (d["parallax_error"] > 0).to_numpy()
    poe_pred = ((1 / d["d_pl"]) / d["parallax_error"]).to_numpy()

    def clipped(x, y):
        k = np.ones(len(x), bool)
        for _ in range(10):
            A = np.polyfit(x[k], y[k], 1)
            r = y - np.polyval(A, x)
            s = 1.4826 * np.median(np.abs(r[k] - np.median(r[k])))
            k2 = np.abs(r) < 3 * s
            if np.array_equal(k2, k):
                break
            k = k2
        return A, k.mean(), s

    print("(1) LMC slope of W_JKs vs log P (3-sigma clipped), paper slopes: OSARG -3.96, LSP -4.40")
    for lab, t, p0 in [("Tier 1 (OSARG)", t1, 1.75), ("Tier 2 (LSP)", t2, 2.7)]:
        m_ = d["lmc"].to_numpy() & t
        x, y = d.loc[m_, "logp"].to_numpy() - p0, d.loc[m_, "W"].to_numpy()
        A, kept, s = clipped(x, y)
        bs = [clipped(x[i], y[i])[0][0] for i in (rng.integers(0, len(x), len(x)) for _ in range(200))]
        print(f"  {lab}: N {len(x):,}; slope {A[0]:.2f} +- {np.std(bs):.2f}; W at log P {p0} = {A[1]:.3f} (M {A[1] - DM_LMC:+.3f}); kept {100 * kept:.0f}%, "
              f"clipped sd {s:.2f} mag")
    print("(2) held-out MW, paper relation: median ln(d_PL x parallax) per log P bin (positive = PL too far)")
    for lab, t, edges in [("Tier 1", t1, np.arange(1.6, 1.901, 0.05)), ("Tier 2", t2, np.arange(2.5, 2.901, 0.05))]:
        cells = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            m_ = d["val"].to_numpy(bool) & hold & t & (d["logp"] >= lo).to_numpy() & (d["logp"] < hi).to_numpy()
            dd = d.loc[m_, "delta"]
            cells.append(f"{lo:.2f}: {np.median(dd):+.3f} [{len(dd)}], d_PL med {d.loc[m_, 'd_pl'].median():.1f}")
        print(f"  {lab}: " + "; ".join(cells))
    print("(3) parallax-space PL fit (tuning half) under different selections:")
    for name, t, p0 in [("OSARG", t1, 1.75), ("LSP", t2, 2.7)]:
        q = SEQ[name]
        a0, b0 = q["a"], q["a"] * p0 + q["b"]
        for lab, sel in [("poe_pred > 5", poe_pred > 5), ("poe_pred > 10", poe_pred > 10), ("poe_pred > 20", poe_pred > 20),
                         ("poe_pred > 5, d_PL 2-4", (poe_pred > 5) & (d["d_pl"] >= 2).to_numpy() & (d["d_pl"] < 4).to_numpy()),
                         ("poe_pred > 5, d_PL 4-8", (poe_pred > 5) & (d["d_pl"] >= 4).to_numpy() & (d["d_pl"] < 8).to_numpy())]:
            idx = np.flatnonzero(t & ~hold & field & pv & sel)
            if len(idx) > 15000:
                idx = rng.choice(idx, 15000, replace=False)
            a, b, s1, f, mu2, s2 = pl_fit(d["W"].to_numpy()[idx], d["logp"].to_numpy()[idx], d["plx"].to_numpy()[idx],
                                          d["parallax_error"].to_numpy()[idx], p0, a0, b0)
            print(f"  {name}, {lab}: N {len(idx):,}; slope {a:.2f}, M(log P {p0}) {b:+.3f}; core {s1 / 0.4605:.3f} mag; f {f:.3f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["steps", "variants", "final", "slopecheck"])
    ap.add_argument("--relation", choices=["zhang24", "dr4recal"], default="zhang24",
                    help="PL relation for the tiers' distances in 'final': Zhang+24 (default) or the DR4-parallax recalibration")
    a = ap.parse_args()
    d = load()
    if a.stage == "steps":
        steps(d)
    elif a.stage == "variants":
        variants(d)
    elif a.stage == "slopecheck":
        slopecheck(d)
    else:
        final(d, a.relation)


if __name__ == "__main__":
    main()
