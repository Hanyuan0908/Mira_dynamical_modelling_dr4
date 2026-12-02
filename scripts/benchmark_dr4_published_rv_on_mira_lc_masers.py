"""Gaia DR4's published Mira radial velocities scored on the mira_lc maser benchmark, with mira_lc's own protocol.

Benchmark: mira_lc data/dr4_rv/benchmark/stars.csv (progress_RVS.md Sect. 12d): 337 maser Miras with DR4 epoch RVS
(calib / hold-out / unsplit), truth = maser systemic velocity (OH 1612 double-peak centre or SiO), G_RVS = DR4
external_apparent_grvs.
Protocol (12d): sets dev = calib + unsplit and hold-out, reported separately; G_RVS bins < 11, 11-12, 12-13, 13-14, >= 14;
zero point per method = median(V - maser) on calib stars with G_RVS < 12; failure = no velocity or |V - maser - ZP| > 20 km/s;
robust sd = 1.4826 MAD of (V - maser - ZP) over ALL stars with failures entered as 999 km/s; 16-84 % from 2000 bootstrap
resamples of stars. Nothing is tuned on the hold-out: the Gaia values are published numbers.
Methods scored here (from gaiadr4_lpv_rvs.fits and the LPV table, joined by source_id):
  gaia_valid     radial_velocity_single where radial_velocity_single_is_valid, else no velocity
  gaia_any       radial_velocity_single whatever the flag
  gaia_median    rv_median_robust (median of the epoch RVs)
  gaia_rv_model  model_rv_mean (LPV RV Fourier model)
For comparison, mira_lc's own rows from data/dr4_rv/benchmark/summary.csv: o_pt_fit (its per-transit default) and
o_stack (all-transit stack).
Also: how many benchmark stars are in the field O-rich candidates, and the expected number of bad RVs in the 30,093-star
6D sample if the dev failure rates per G_RVS bin applied to it.
Figure: figures/gaia_dr4_lpv/dr4_published_rv_vs_mira_lc_maser_benchmark_by_grvs.png
Run: python scripts/benchmark_dr4_published_rv_on_mira_lc_masers.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import DATA_DIR, ACCENT, INK_2, BLUE_RAMP, set_style, savefig
from select_galactic_field_orich_miras_gaia_2mass import read_dr4_columns

BENCH = Path.home() / "Library/CloudStorage/Dropbox/python_script/mira_lc/data/dr4_rv/benchmark"
BINS = [("<11", -99, 11), ("11-12", 11, 12), ("12-13", 12, 13), ("13-14", 13, 14), (">=14", 14, 99)]
RNG = np.random.default_rng(12345)


def rsd(res):
    res = np.asarray(res, float)
    return 1.4826 * np.median(np.abs(res - np.median(res))) if len(res) else np.nan


def score(df, col, zp):
    res = df[col] - df["truth"] - zp
    fail = ~np.isfinite(res) | (res.abs() > 20)
    r999 = np.where(fail, 999.0, res)
    # as in 12d: when half or more fail the robust sd is undefined (">50"); store inf
    rs = (lambda r: np.inf if np.mean(np.asarray(r) == 999.0) >= 0.5 else rsd(r))
    out = dict(N=len(df), fail_pct=100 * fail.mean(), rsd_all=rs(r999), n_rec=int((~fail).sum()),
               rsd_rec=rsd(res[~fail]) if (~fail).sum() > 2 else np.nan)
    if len(df) >= 5:
        bs_f, bs_r = [], []
        for _ in range(2000):
            i = RNG.integers(0, len(df), len(df))
            bs_f.append(100 * fail.to_numpy()[i].mean()); bs_r.append(rs(r999[i]))
        out.update(fail_lo=np.percentile(bs_f, 16), fail_hi=np.percentile(bs_f, 84), rsd_lo=np.percentile(bs_r, 16),
                   rsd_hi=np.percentile(bs_r, 84))
    return out


def main():
    st = pd.read_csv(BENCH / "stars.csv", usecols=["source_id", "split", "truth", "truth_src", "G_RVS", "period"])
    ids = st["source_id"].to_numpy(np.int64)
    g = read_dr4_columns("gaiadr4_lpv_rvs.fits", ids, ["radial_velocity_single", "radial_velocity_single_is_valid",
                                                       "rv_median_robust", "rv_invalid_reason", "external_apparent_grvs"])
    lp = read_dr4_columns("gaiadr4_vari_long_period_variable.fits", ids, ["model_rv_num_frequencies", "model_rv_mean"])
    st = st.merge(g, on="source_id", how="left").merge(lp, on="source_id", how="left")
    print(f"benchmark stars: {len(st)} (calib {np.sum(st['split'] == 'calib')}, hold-out {np.sum(st['split'] == 'holdout')}, "
          f"unsplit {np.sum(~st['split'].isin(['calib', 'holdout']))}); found in gaiadr4_lpv_rvs: {st['radial_velocity_single'].notna().sum() + 0}"
          f" with a value, {st['radial_velocity_single_is_valid'].notna().sum()} with a row")
    print(f"  G_RVS (benchmark) vs external_apparent_grvs: max |diff| {np.nanmax(np.abs(st['G_RVS'] - st['external_apparent_grvs'])):.3f}")
    valid = st["radial_velocity_single_is_valid"].astype(str).str.strip().str.lower().isin(["true", "1", "t"])
    st["gaia_valid"] = np.where(valid, st["radial_velocity_single"], np.nan)
    st["gaia_any"] = st["radial_velocity_single"]
    st["gaia_median"] = st["rv_median_robust"]
    st["gaia_rv_model"] = np.where(st["model_rv_num_frequencies"].fillna(0) > 0, st["model_rv_mean"], np.nan)
    st["set"] = np.where(st["split"] == "holdout", "holdout", "dev")
    cand = pd.read_csv(DATA_DIR / "gaia_dr4_galactic_field_orich_mira_candidates.csv", usecols=["source_id", "logp"])
    st["in_orich"] = st["source_id"].isin(set(cand["source_id"]))
    print(f"  in the field O-rich candidates: {st['in_orich'].sum()} of {len(st)}; benchmark period median {st['period'].median():.0f} d "
          f"(field O-rich median {10 ** cand['logp'].median():.0f} d)")
    print(f"  valid flag per bin (all sets): " + "; ".join(
        f"{lab} {valid[(st['G_RVS'] >= lo) & (st['G_RVS'] < hi)].sum()}/{np.sum((st['G_RVS'] >= lo) & (st['G_RVS'] < hi))}" for lab, lo, hi in BINS))

    methods = ["gaia_valid", "gaia_any", "gaia_median", "gaia_rv_model"]
    zps = {}
    zsel = (st["split"] == "calib") & (st["G_RVS"] < 12)
    for mth in methods:
        d = (st[mth] - st["truth"])[zsel]
        zps[mth] = float(np.nanmedian(d)) if np.isfinite(d).any() else 0.0
        print(f"  ZP {mth}: {zps[mth]:+.2f} km/s (calib, G_RVS < 12, N {int(np.isfinite(d).sum())})")
    mine = pd.read_csv(BENCH / "summary.csv")
    rows = []
    for mth in methods:
        for s in ["dev", "holdout"]:
            for lab, lo, hi in BINS:
                b = st[(st["set"] == s) & (st["G_RVS"] >= lo) & (st["G_RVS"] < hi)]
                rows.append(dict(method=mth, set=s, gbin=lab, zp=zps[mth], **score(b, mth, zps[mth])))
    t = pd.DataFrame(rows)
    out = DATA_DIR / "dr4_published_rv_mira_lc_maser_benchmark_summary.csv"
    t.to_csv(out, index=False)
    print(f"\nrobust sd (all stars, failures = 999) [16-84 %] km/s, failure % — dev | hold-out; mira_lc o_stack / o_pt_fit for reference")
    for lab, _, _ in BINS:
        line = [f"  G_RVS {lab}:"]
        for mth in methods:
            parts = []
            for s in ["dev", "holdout"]:
                r = t[(t["method"] == mth) & (t["set"] == s) & (t["gbin"] == lab)].iloc[0]
                rs = ">50" if not np.isfinite(r["rsd_all"]) or r["rsd_all"] > 50 else f"{r['rsd_all']:.1f}"
                parts.append(f"{rs} {r['fail_pct']:.0f}% (N {r['N']})")
            line.append(f"{mth}: " + " | ".join(parts))
        for mth in ["o_stack", "o_pt_fit"]:
            parts = []
            for s in ["dev", "holdout"]:
                r = mine[(mine["method"] == mth) & (mine["set"] == s) & (mine["gbin"] == lab)]
                if len(r):
                    r = r.iloc[0]
                    parts.append(f"{'>50' if r['rsd_all'] > 50 else format(r['rsd_all'], '.1f')} {r['fail_pct']:.0f}%")
            line.append(f"{mth}: " + " | ".join(parts))
        print("\n      ".join(line))
    print(f"wrote {out}")

    # failures of the valid Gaia RVs: how far off
    res = st["gaia_valid"] - st["truth"] - zps["gaia_valid"]
    bad = np.isfinite(res) & (res.abs() > 20)
    print(f"\nvalid Gaia RVs that fail (|res| > 20): {bad.sum()} of {np.isfinite(res).sum()}; |res| percentiles 16/50/84 "
          f"{np.percentile(res[bad].abs(), [16, 50, 84]).round(0)} km/s; sign + {np.sum(res[bad] > 0)} / - {np.sum(res[bad] < 0)}")

    # do the failed valid RVs follow the truth, or cluster (which would shrink, not inflate, a velocity dispersion)?
    gv = st["gaia_valid"] - zps["gaia_valid"]
    good = np.isfinite(res) & ~bad
    for lab, m_ in [("good", good), ("failed", bad)]:
        tr, gg = st.loc[m_, "truth"], gv[m_]
        sl = np.polyfit(tr, gg, 1)[0] if m_.sum() > 3 else np.nan
        print(f"  {lab} valid RVs (N {m_.sum()}): slope of Gaia (minus ZP) on maser {sl:.2f}; corr {np.corrcoef(tr, gg)[0, 1]:.2f}; "
              f"robust sd: maser {rsd(tr):.1f}, Gaia {rsd(gg):.1f} km/s; median |maser| {tr.abs().median():.1f}, median |Gaia| {gg.abs().median():.1f}")
    print(f"  failed: Gaia minus ZP percentiles 5/16/50/84/95: {np.percentile(gv[bad], [5, 16, 50, 84, 95]).round(0)}")

    # does the failure rate among valid Gaia RVs depend on period (benchmark median 439 d, field O-rich 292 d)?
    print("\nfailure among VALID Gaia RVs by period and G_RVS (dev + hold-out pooled; N in brackets):")
    okv = np.isfinite(st["gaia_valid"])
    failv = (st["gaia_valid"] - st["truth"] - zps["gaia_valid"]).abs() > 20
    for plo, phi_ in [(0, 350), (350, 450), (450, 3000)]:
        cells = []
        for lab, lo, hi in [("<11", -99, 11), ("11-12", 11, 12), (">=12", 12, 99)]:
            b = okv & (st["period"] >= plo) & (st["period"] < phi_) & (st["G_RVS"] >= lo) & (st["G_RVS"] < hi)
            cells.append(f"{lab}: {100 * failv[b].mean():.0f}% [{b.sum()}]" if b.sum() else f"{lab}: - [0]")
        b = okv & (st["period"] >= plo) & (st["period"] < phi_)
        print(f"  P {plo}-{phi_} d: all {100 * failv[b].mean():.0f}% [{b.sum()}]; " + "; ".join(cells))
    b = okv & st["in_orich"]
    print(f"  benchmark stars in the field O-rich candidates: {100 * failv[b].mean():.0f}% [{b.sum()}]; not in: "
          f"{100 * failv[okv & ~st['in_orich']].mean():.0f}% [{(okv & ~st['in_orich']).sum()}]")

    # expected bad RVs in the 6D sample, using the dev failure rate of gaia_valid among stars that HAVE a valid RV
    six = pd.read_csv(DATA_DIR / "gaia_dr4_galactic_field_orich_mira_rv_6d.csv", usecols=["external_apparent_grvs"])
    tot = 0.0
    print("\nif the benchmark's failure rate AMONG VALID Gaia RVs (dev | hold-out) applied to the 30,093-star 6D sample:")
    for lab, lo, hi in BINS:
        n6 = int(np.sum((six["external_apparent_grvs"] >= lo) & (six["external_apparent_grvs"] < hi)))
        fr = []
        for s in ["dev", "holdout"]:
            b = (st["set"] == s) & (st["G_RVS"] >= lo) & (st["G_RVS"] < hi) & np.isfinite(st["gaia_valid"])
            r = (st.loc[b, "gaia_valid"] - st.loc[b, "truth"] - zps["gaia_valid"]).abs() > 20
            fr.append((100 * r.mean(), int(b.sum())))
        tot += n6 * fr[0][0] / 100 if np.isfinite(fr[0][0]) else 0
        print(f"  G_RVS {lab}: 6D N {n6:,}; failure among valid: dev {fr[0][0]:.0f}% (N {fr[0][1]}) | hold-out {fr[1][0]:.0f}% (N {fr[1][1]})")
    print(f"  -> expected bad RVs in the 6D sample (dev rates): {tot:,.0f} of {len(six):,} ({100 * tot / len(six):.0f}%)")

    # ---------------- figure ----------------
    set_style()
    fig, axs = plt.subplots(1, 3, figsize=(19.5, 5.8))
    x = np.arange(len(BINS))
    styles = [("gaia_valid", "Gaia DR4 radial_velocity_single (valid only)", ACCENT, "o"),
              ("gaia_any", "Gaia DR4 radial_velocity_single (any flag)", "#b9b8b3", "s"),
              ("gaia_median", "Gaia DR4 rv_median_robust", "#6b6a66", "^")]
    for j, s in enumerate(["dev", "holdout"]):
        ax = axs[j]
        for k, (mth, lab, col, mk) in enumerate(styles):
            r = t[(t["method"] == mth) & (t["set"] == s)].set_index("gbin").loc[[b[0] for b in BINS]]
            ax.errorbar(x + 0.08 * (k - 1.5), r["fail_pct"], yerr=[r["fail_pct"] - r["fail_lo"], r["fail_hi"] - r["fail_pct"]],
                        fmt=mk + "-", color=col, capsize=3, label=lab)
        for k, (mth, lab, col) in enumerate([("o_stack", "mira_lc all-transit stack (o_stack)", BLUE_RAMP[6]),
                                             ("o_pt_fit", "mira_lc per-transit default (o_pt_fit)", BLUE_RAMP[3])]):
            r = mine[(mine["method"] == mth) & (mine["set"] == s)].set_index("gbin").loc[[b[0] for b in BINS]]
            ax.errorbar(x + 0.08 * (k + 1.5), r["fail_pct"], yerr=[r["fail_pct"] - r["fail_lo"], r["fail_hi"] - r["fail_pct"]],
                        fmt="D--", color=col, capsize=3, label=lab)
        n = t[(t["method"] == "gaia_valid") & (t["set"] == s)].set_index("gbin").loc[[b[0] for b in BINS], "N"]
        ax.set_xticks(x); ax.set_xticklabels([f"{b[0]}\nN {nn}" for b, nn in zip(BINS, n)])
        ax.set_xlabel("G_RVS bin"); ax.set_ylabel("failure % (no velocity or |V − maser − ZP| > 20 km/s)")
        ax.set_ylim(-3, 103)
        ax.set_title(f"({'ab'[j]}) {'development set (calib + unsplit)' if s == 'dev' else 'hold-out set'}", loc="left")
        ax.legend(loc="upper left", fontsize=8)
    ax = axs[2]
    res = st["gaia_valid"] - st["truth"] - zps["gaia_valid"]
    ok = np.isfinite(res)
    for s, mk, col in [("dev", "o", BLUE_RAMP[5]), ("holdout", "s", ACCENT)]:
        b = ok & (st["set"] == s)
        ax.scatter(st.loc[b, "G_RVS"], np.clip(res[b], -295, 295), s=14, marker=mk, color=col, alpha=0.8, label=f"{s} (N {b.sum()})")
    ax.axhspan(-20, 20, color="#e8e7e3", zorder=0, label="±20 km/s (benchmark success)")
    ax.axhline(0, color="k", lw=0.6)
    ax.set_ylim(-300, 300)
    ax.set_xlabel("G_RVS (external_apparent_grvs)"); ax.set_ylabel(f"valid Gaia RV − maser − ZP ({zps['gaia_valid']:+.1f}) (km/s, clipped at ±295)")
    ax.set_title("(c) Gaia DR4 valid combined RVs on the maser benchmark", loc="left")
    ax.legend(loc="lower left", fontsize=8)
    fig.text(0.01, -0.02, "Benchmark: mira_lc data/dr4_rv/benchmark (337 maser Miras with DR4 epoch RVS; progress_RVS.md Sect. 12d). "
             "Failure as in 12d; mira_lc's own methods from its summary.csv.", fontsize=8, color=INK_2)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/dr4_published_rv_vs_mira_lc_maser_benchmark_by_grvs")


if __name__ == "__main__":
    main()
