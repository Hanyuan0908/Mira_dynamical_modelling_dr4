"""Gaia DR4 geometric distances, following what the Gaia DR4 papers do (user, 2026-12-08: "follow the recommendation of the DR4 in
deriving the distance"; "for a small sample compare your distances with BJ distances").

What the DR4 documents say (local PDFs ~/Desktop/PhD_projects/paper_gaia_dr4/, arXiv:2612.03167):
  * DR4 publishes NO distance catalogue. The DR4 papers that need distances use the Bailer-Jones Bayesian framework on the corrected
    parallax: GSP-Spec (DPACP-265, Palicio et al. 2026) -- "Bailer-Jones et al. (2021) 'geometric' distances ... including the
    zero-point correction from Lindegren et al. (2026)" for its Galactic maps (its Sect. 3.2 log g step uses the posterior MODE with
    the Bailer-Jones 2018 EDSD prior instead, to save computing time).
  * Zero point: parallax_corrected = parallax - tentative_parallax_bias (DPACP-297 Sect. 5.1; DPACP-215 Sect. 4.1.1). The bias is
    given for AGIS solutions (and NSS); it is NULL for SEAPipe (gaia_source_environment) rows, for which DPACP-215 Table 3 says
    "calculate and subtract bias" (same as AGIS); SIF crowded-field solutions have a 1-2 mas bias ("often best avoided").
  * Uncertainties: "generally underestimated by a moderate factor, usually in the range 1.05 to 1.3 ... It is not possible to give a
    general prescription" (Hernandez et al. 2026, arXiv:2612.03167, Sect. 7.4). DPACP-277 (pulsating stars) inflates by 10 % and
    adds sigma_Z = 5 microarcsec for the bias uncertainty (Lindegren et al. 2026 Sect. 6.3 gives 2-4.8 microarcsec, by ecliptic
    latitude, quoted in DPACP-226).
Adopted here (stated, not a DPAC prescription):  plx_c = plx - Z;   sigma = sqrt((K_INFL * sigma_plx)^2 + SIG_Z^2), K_INFL = 1.10,
SIG_Z = 0.005 mas;  prior = Bailer-Jones et al. (2021) generalised gamma distribution per HEALPix level-5 pixel,
    P(r) ~ r^beta exp[-(r/L)^alpha]   (GGDrlen, GGDalpha, GGDbeta of prior_summary.csv; r in pc),
likelihood N(plx_c | 1000/r, sigma^2);  summary = posterior median with 16th / 84th percentiles (as BJ21) and the posterior mode
(as GSP-Spec Sect. 3.2). Posterior evaluated on a per-star grid of 1000 points in ln r (no MCMC noise).

Modes:
  check-bj   random sample of the DR4 RV catalogue (~/mira_dr4_runs/gaia_dr4_rv_all) -> WSDB (VPN): Gaia DR3 astrometry +
             gaia_edr3_aux.distances_bj (Bailer-Jones 2021) for the same source_id. (1) implementation check: OUR code on DR3
             parallaxes with the Lindegren+21 DR3 zero point (gaiadr3_zeropoint 0.1.0) must reproduce BJ21 r_med_geo; (2) DR4 vs BJ21.
             Writes results/gaia_dr4_distance_check_vs_bailer_jones.json and
             figures/gaia_dr4_rv_vac/gaia_dr4_distances_vs_bailer_jones_edr3.png
Usage: python gaia_dr4_distances.py check-bj [--n 30000]
"""
import argparse
import io
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

RUNS = Path(os.environ.get("MIRA_DR4_RUNS_LOCAL", Path.home() / "mira_dr4_runs"))
RV_ALL = RUNS / "gaia_dr4_rv_all"
VAC = RUNS / "gaia_dr4_rv_vac"
PRIOR_FILE = VAC / "inputs" / "prior_summary.csv"     # Bailer-Jones+21 prior summary (same 2,388,502 bytes as keeper.mpdl.mpg.de copy)
K_INFL, SIG_Z = 1.10, 0.005                            # parallax-error inflation factor; bias uncertainty [mas]
HPX5_DIV = 2 ** 35 * 4 ** (12 - 5)                     # source_id -> HEALPix level-5 nested index


def load_prior(path=PRIOR_FILE):
    p = pd.read_csv(path).sort_values("healpix")
    assert (p.healpix.to_numpy() == np.arange(12288)).all()
    return p.GGDrlen.to_numpy(), p.GGDalpha.to_numpy(), p.GGDbeta.to_numpy()


def healpix5(source_id):
    return (np.asarray(source_id, dtype=np.int64) // HPX5_DIV).astype(np.int64)


def _prior_upper(L, a, b, frac=1e-7):
    """r [pc] above which the GGD prior holds < frac of its mass (per pixel), from a global log grid"""
    lr = np.linspace(np.log(1e-1), np.log(1e7), 8001)          # 0.23 % steps; pixel blocks of 512 keep memory < 0.2 GB
    out = np.empty(len(L))
    for s in range(0, len(L), 512):
        sl = slice(s, s + 512)
        lp = (b[sl, None] + 1) * lr[None] - np.exp(a[sl, None] * (lr[None] - np.log(L[sl, None])))      # density in ln r
        lp -= lp.max(1, keepdims=True)
        c = np.cumsum(np.exp(lp), 1)
        c /= c[:, -1:]
        out[sl] = np.exp(lr[np.argmax(c >= 1 - frac, axis=1)])
    return out


class Prior:
    def __init__(self, path=PRIOR_FILE):
        self.L, self.a, self.b = load_prior(path)
        self.rmax = _prior_upper(self.L, self.a, self.b)


def posterior(plx, err, hpx, prior, n=1000, nsamp=0, rng=None, batch=20000):
    """plx, err [mas] (already corrected / inflated), hpx = HEALPix-5 index. Returns dict of r_med, r_lo (16 %), r_hi (84 %), r_mode
    [pc] and, if nsamp > 0, samples (N, nsamp). Rows with non-finite plx or err get NaN. Memory: ~5 x batch x n x 8 bytes."""
    plx, err, hpx = np.asarray(plx, float), np.asarray(err, float), np.asarray(hpx)
    N = len(plx)
    out = {k: np.full(N, np.nan) for k in ("r_med", "r_lo", "r_hi", "r_mode")}
    if nsamp:
        out["samples"] = np.full((N, nsamp), np.nan, dtype=np.float32)
        rng = rng or np.random.default_rng(1)
    ok = np.isfinite(plx) & np.isfinite(err) & (err > 0) & (hpx >= 0)
    idx = np.flatnonzero(ok)
    t = np.linspace(0, 1, n)
    for s in range(0, len(idx), batch):
        i = idx[s:s + batch]
        p, e = plx[i], err[i]
        L, a, b, rmax = prior.L[hpx[i]], prior.a[hpx[i]], prior.b[hpx[i]], prior.rmax[hpx[i]]
        hi_p, lo_p = p + 10 * e, p - 10 * e                     # likelihood window +-10 sigma in parallax
        r_lo = np.where(hi_p > 0, 1000 / np.where(hi_p > 0, hi_p, 1), 1.0)
        r_hi = np.where(lo_p > 0, 1000 / np.where(lo_p > 0, lo_p, 1), rmax)
        r_lo = np.clip(np.minimum(r_lo, 0.5 * r_hi), 0.1, None)
        r_hi = np.maximum(r_hi, 2 * r_lo)
        lr = np.log(r_lo)[:, None] + t[None] * np.log(r_hi / r_lo)[:, None]          # (m, n) grid in ln r
        lpost = (b[:, None] + 1) * lr - np.exp(a[:, None] * (lr - np.log(L)[:, None])) \
            - 0.5 * ((p[:, None] - 1000 * np.exp(-lr)) / e[:, None]) ** 2          # density in ln r (Jacobian r included)
        lpost -= lpost.max(1, keepdims=True)
        w = np.exp(lpost)
        cdf = np.concatenate([np.zeros((len(i), 1)), np.cumsum(0.5 * (w[:, 1:] + w[:, :-1]), 1)], 1)
        cdf /= cdf[:, -1:]
        rows = np.arange(len(i))
        flat = (cdf + 2.0 * rows[:, None]).ravel()                # rows made globally sorted -> one searchsorted for all rows

        def qtl(q):                                              # q: (m, Q) quantile levels per row -> (m, Q) radii
            q = np.broadcast_to(np.asarray(q, float).reshape(len(i), -1) if np.ndim(q) == 2 else
                                np.asarray(q, float)[None, :], (len(i), np.size(q) if np.ndim(q) < 2 else q.shape[1]))
            k = np.searchsorted(flat, (q + 2.0 * rows[:, None]).ravel(), side="left").reshape(q.shape) - n * rows[:, None]
            k = np.clip(k, 1, n - 1)                             # = number of grid cdf values < q in the row
            r_ = rows[:, None]
            c0, c1 = cdf[r_, k - 1], cdf[r_, k]
            f = np.where(c1 > c0, (q - c0) / np.where(c1 > c0, c1 - c0, 1), 0.5)
            return np.exp(lr[r_, k - 1] + f * (lr[r_, k] - lr[r_, k - 1]))

        out["r_lo"][i], out["r_med"][i], out["r_hi"][i] = qtl(np.array([0.15865525, 0.5, 0.84134475])).T
        lr_mode = lpost - lr                                     # density in r
        k = np.clip(np.argmax(lr_mode, 1), 1, n - 2)
        y0, y1, y2 = lr_mode[rows, k - 1], lr_mode[rows, k], lr_mode[rows, k + 1]
        den = y0 - 2 * y1 + y2
        sh = np.where(den < 0, 0.5 * (y0 - y2) / np.where(den < 0, den, -1), 0.0)
        out["r_mode"][i] = np.exp(lr[rows, k] + np.clip(sh, -1, 1) * (lr[rows, 1] - lr[rows, 0]))
        if nsamp:
            out["samples"][i] = qtl(rng.random((len(i), nsamp))).astype(np.float32)
        del lr, lpost, w, cdf
    return out


def dr4_corrected(df):
    """DR4 corrected parallax and inflated error [mas] (NaN where parallax or bias is NULL)"""
    return df.parallax - df.tentative_parallax_bias, np.sqrt((K_INFL * df.parallax_error) ** 2 + SIG_Z ** 2)


# ------------------------------------------------------------------------------------------------ check against Bailer-Jones (2021)
def sample_rv_catalogue(n, seed=20261208):
    import pyarrow.parquet as pq
    files = sorted(RV_ALL.glob("*chunk_*.parquet"))
    rng = np.random.default_rng(seed)
    total = json.load(open(RV_ALL / "manifest.json"))["rows"]
    f = n / total
    cols = ["source_id", "ra", "dec", "parallax", "parallax_error", "tentative_parallax_bias", "phot_g_mean_mag", "bp_rp", "ruwe",
            "astrometry_origin", "unreliable_astrometry"]
    parts = []
    for fn in files:
        t = pq.read_table(fn, columns=cols).to_pandas()
        parts.append(t[rng.random(len(t)) < f])
    return pd.concat(parts, ignore_index=True)


def fetch_dr3_bj(ids):
    sys.path.insert(0, str(Path(__file__).parent))
    from gaia_dr4_rv_sample_query import connect
    """sorted ids in batches of 3000 (a random all-sky sample means random page reads, ~20 ms per id; one statement per batch stays
    far below the 10-min statement timeout); finished batches are cached so a rerun resumes"""
    cache = VAC / "check_vs_bailer_jones_wsdb_batches"
    cache.mkdir(parents=True, exist_ok=True)
    ids = np.sort(np.asarray(ids, dtype=np.int64))
    con = connect()
    cur = con.cursor()
    t0 = time.time()
    parts = []
    for k, s in enumerate(range(0, len(ids), 3000)):
        f = cache / f"batch_{k:03d}_{ids[s]}.csv"
        if not f.exists():
            cur.execute("drop table if exists ids; create temp table ids (source_id bigint primary key)")
            cur.copy_expert("copy ids from stdin with csv", io.StringIO("\n".join(map(str, ids[s:s + 3000]))))
            cur.execute("analyze ids")
            buf = io.StringIO()
            cur.copy_expert("""copy (select i.source_id, g.ra as ra3, g.dec as dec3, g.parallax as plx3, g.parallax_error as plx3_err,
                g.phot_g_mean_mag as g3, g.nu_eff_used_in_astrometry as nu_eff3, g.pseudocolour as pc3, g.ecl_lat as ecl_lat3,
                g.astrometric_params_solved as aps3, g.ruwe as ruwe3, d.r_med_geo, d.r_lo_geo, d.r_hi_geo, d.flag as bj_flag
                from ids i left join gaia_dr3.gaia_source g on g.source_id = i.source_id
                left join gaia_edr3_aux.distances_bj d on d.source_id = i.source_id order by i.source_id) to stdout with csv header""", buf)
            con.commit()
            f.write_text(buf.getvalue())
            print(f"  WSDB batch {k}: {min(s + 3000, len(ids)):,}/{len(ids):,} ids, {time.time() - t0:.0f} s", flush=True)
        parts.append(pd.read_csv(f))
    con.close()
    return pd.concat(parts, ignore_index=True)


def dr3_zero_point(d):
    sys.path.insert(0, str(VAC / "inputs" / "pkgs"))
    import warnings
    from zero_point import zpt
    zpt.load_tables()
    z = np.full(len(d), np.nan)
    m = d.aps3.isin([31, 95]).to_numpy() & d.g3.notna().to_numpy() & d.ecl_lat3.notna().to_numpy()
    nu = d.nu_eff3.fillna(1.5).to_numpy()
    pc = d.pc3.fillna(1.5).to_numpy()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        z[m] = zpt.get_zpt(d.g3.to_numpy()[m], nu[m], pc[m], d.ecl_lat3.to_numpy()[m], d.aps3.to_numpy()[m], _warnings=True)
    return z


def running(x, y, edges):
    k = np.digitize(x, edges) - 1
    rows = []
    for j in range(len(edges) - 1):
        v = y[k == j]
        v = v[np.isfinite(v)]
        if len(v) >= 20:
            rows.append((0.5 * (edges[j] + edges[j + 1]), np.median(v), *np.percentile(v, [16, 84]), len(v)))
    return np.array(rows)


def check_bj(n):
    from common import RESULTS_DIR, set_style, savefig, INK, INK_2, ACCENT, BLUE_RAMP
    import matplotlib.pyplot as plt
    t0 = time.time()
    s = sample_rv_catalogue(n)
    print(f"sample: {len(s):,} random rows of the DR4 RV catalogue ({time.time() - t0:.0f} s)", flush=True)
    b = fetch_dr3_bj(s.source_id.to_numpy())
    d = s.merge(b, on="source_id", how="left")
    d["sep_mas"] = np.hypot((d.ra - d.ra3) * np.cos(np.deg2rad(d.dec)), d.dec - d.dec3) * 3.6e6   # DR4 J2017.5 vs DR3 J2016.0
    prior = Prior()
    d["hpx"] = healpix5(d.source_id)
    res = dict(n_sample=len(d), n_in_dr3=int(d.plx3.notna().sum()), n_with_bj=int(d.r_med_geo.notna().sum()), k_infl=K_INFL, sig_z_mas=SIG_Z)
    # (1) implementation check on DR3 inputs
    z3 = dr3_zero_point(d)
    res["dr3_zp_nan_replaced_by_-0.017"] = int(np.isnan(z3[d.plx3.notna().to_numpy()]).sum())
    z3 = np.where(np.isnan(z3), -0.017, z3)
    m3 = d.r_med_geo.notna() & d.plx3.notna()
    impl = {}
    for kname, k in (("k1.0", 1.0), ("k1.1_sigz5", None)):
        e3 = d.plx3_err if k == 1.0 else np.sqrt((K_INFL * d.plx3_err) ** 2 + SIG_Z ** 2)
        o = posterior((d.plx3 - z3)[m3].to_numpy(), e3[m3].to_numpy(), d.hpx[m3].to_numpy(), prior)
        lr = np.log(o["r_med"] / d.r_med_geo[m3].to_numpy())
        llo, lhi = np.log(o["r_lo"] / d.r_lo_geo[m3].to_numpy()), np.log(o["r_hi"] / d.r_hi_geo[m3].to_numpy())
        impl[kname] = dict(N=int(m3.sum()), median_ln_ratio=float(np.median(lr)), p1=float(np.percentile(lr, 1)),
                           p99=float(np.percentile(lr, 99)), frac_within_1pc=float(np.mean(np.abs(lr) < 0.01)),
                           frac_within_2pc=float(np.mean(np.abs(lr) < 0.02)), median_ln_ratio_r_lo=float(np.median(llo)),
                           median_ln_ratio_r_hi=float(np.median(lhi)))
        if k == 1.0:
            d.loc[m3, "r3_ours"] = o["r_med"]
    res["implementation_check_dr3_inputs"] = impl
    # (2) DR4 vs BJ21
    p4, e4 = dr4_corrected(d)
    o4 = posterior(p4.to_numpy(), e4.to_numpy(), d.hpx.to_numpy(), prior)
    for k in ("r_med", "r_lo", "r_hi", "r_mode"):
        d[f"{k}_dr4"] = o4[k]
    m4 = d.r_med_geo.notna() & d.r_med_dr4.notna()
    d["fpe4"] = e4 / p4                                                  # fractional parallax error (DR4, corrected, inflated)
    lr4 = np.log(d.r_med_dr4 / d.r_med_geo)
    e3i = d.plx3_err
    dz = ((p4 - (d.plx3 - z3)) / np.sqrt(e4 ** 2 + e3i ** 2))             # DR4 vs DR3 corrected parallaxes, normalised
    good = m4 & (d.sep_mas < 100) & (d.unreliable_astrometry == False) & (d.ruwe < 1.4)
    bins = [(0, 0.05), (0.05, 0.1), (0.1, 0.2), (0.2, 0.5), (0.5, 1e9), (-1e9, 0)]
    res["dr4_vs_bj"] = dict(N=int(good.sum()), by_fractional_parallax_error={
        f"{lo}-{hi}": dict(N=int((good & (d.fpe4 >= lo) & (d.fpe4 < hi)).sum()),
                           median_ln_ratio=float(np.nanmedian(lr4[good & (d.fpe4 >= lo) & (d.fpe4 < hi)])),
                           p16=float(np.nanpercentile(lr4[good & (d.fpe4 >= lo) & (d.fpe4 < hi)], 16)),
                           p84=float(np.nanpercentile(lr4[good & (d.fpe4 >= lo) & (d.fpe4 < hi)], 84)))
        for lo, hi in bins if (good & (d.fpe4 >= lo) & (d.fpe4 < hi)).sum() >= 20})
    zg = dz[good]
    res["dr4_minus_dr3_corrected_parallax_normalised"] = dict(N=int(zg.notna().sum()), median=float(np.nanmedian(zg)),
        robust_sd=float(1.4826 * np.nanmedian(np.abs(zg - np.nanmedian(zg)))),
        median_diff_microarcsec=float(1e3 * np.nanmedian((p4 - (d.plx3 - z3))[good])))
    res["n_dr4_rows_without_bias_or_parallax"] = int(d.r_med_dr4.isna().sum())
    res["seconds"] = time.time() - t0
    out = RESULTS_DIR / "gaia_dr4_distance_check_vs_bailer_jones.json"
    json.dump(res, open(out, "w"), indent=1)
    d.to_parquet(VAC / "check_vs_bailer_jones_sample.parquet")
    print(json.dumps(res, indent=1))

    # figure: three panels in one row
    set_style()
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.9))
    m = m3 & d.r3_ours.notna()
    x = np.log10(d.plx3 / d.plx3_err)[m]
    y = 100 * np.log(d.r3_ours / d.r_med_geo)[m]
    ax[0].scatter(x, y, s=2, c=INK_2, alpha=0.3, lw=0, rasterized=True)
    rr = running(x.to_numpy(), y.to_numpy(), np.linspace(-1, 3, 17))
    ax[0].plot(rr[:, 0], rr[:, 1], c=ACCENT, lw=2, label="median")
    ax[0].fill_between(rr[:, 0], rr[:, 2], rr[:, 3], color=ACCENT, alpha=0.25, lw=0, label="16-84 %")
    ax[0].set(xlabel=r"log$_{10}$ DR3 parallax / error", ylabel=r"100 ln($r_{\rm ours}$ / $r_{\rm BJ21}$) [%]", ylim=(-5, 5),
              title="Our code on DR3 inputs vs BJ21")
    ax[0].legend(frameon=False, fontsize=9)
    x = np.log10(d.fpe4.clip(1e-3, 1e3))[good]
    y = lr4[good]
    ax[1].scatter(x, y, s=2, c=INK_2, alpha=0.3, lw=0, rasterized=True)
    rr = running(x.to_numpy(), y.to_numpy(), np.linspace(-3, 1, 17))
    ax[1].plot(rr[:, 0], rr[:, 1], c=BLUE_RAMP[5], lw=2)
    ax[1].fill_between(rr[:, 0], rr[:, 2], rr[:, 3], color=BLUE_RAMP[3], alpha=0.3, lw=0)
    ax[1].axhline(0, c=INK, lw=0.8)
    ax[1].set(xlabel=r"log$_{10}$ DR4 fractional parallax error", ylabel=r"ln($r_{\rm DR4}$ / $r_{\rm BJ21}$)", ylim=(-1, 1),
              title="DR4 distances vs BJ21 (DR3)")
    x = d.phot_g_mean_mag[good]
    y = 1e3 * (p4 - (d.plx3 - z3))[good]
    rr = running(x.to_numpy(), y.to_numpy(), np.arange(5, 16.5, 0.5))
    ax[2].plot(rr[:, 0], rr[:, 1], c=BLUE_RAMP[5], lw=2, marker="o", ms=3)
    ax[2].axhline(0, c=INK, lw=0.8)
    ax[2].set(xlabel="G [mag]", ylabel=r"median ($\varpi_{\rm DR4} - Z_{\rm DR4}$) $-$ ($\varpi_{\rm DR3} - Z_{\rm DR3}$) [$\mu$as]",
              ylim=(-30, 30), title="Corrected parallaxes, DR4 minus DR3")
    fig.tight_layout()
    savefig(fig, "gaia_dr4_rv_vac/gaia_dr4_distances_vs_bailer_jones_edr3")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["check-bj"])
    ap.add_argument("--n", type=int, default=30000)
    a = ap.parse_args()
    if a.mode == "check-bj":
        check_bj(a.n)


if __name__ == "__main__":
    main()
