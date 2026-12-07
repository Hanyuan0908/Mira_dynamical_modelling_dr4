"""The stationarity ratio as a PRIOR, not a likelihood term (user, 2026-12-07: "given its range and variation, maybe we shouldn't take
the bar density change as a metric, but as a prior. If we require the ratio to sit between 0.65 and 1, what will we see in t7,
Au18, and the actual measurement in the Milky Way's Sormani+22 and Hunter+24 potential?").

ln L = -(chi2 - chi2_min) / (2 T1) on the regular grid (0.3 kpc rings, one |z| < 2 layer; Decision (user) 2026-12-07), its own T1;
prior: uniform in the design box AND 0.65 <= ratio <= 1, ratio = A_lib / A_data (the plain statistic: stacked orbits observed with
K = 2 distance draws over the observed tracers). The ratio is known at the design points only, so ln(ratio) is emulated with the
pipeline's emulator (test1_gp_emulator.Emulator, as ln L) and the prior is applied to the emulated value inside emcee (the same
sampler settings as compare_grid_strategies.posterior). Emulator accuracy of ln(ratio): 5-fold cross-validation, printed.
Cases:
  t7_g16    t = 7 G < 16 mock, own family, plain-library chi2 (truth 25.20, 27, 1, 1)
  au18_g16  Au18 G < 16 mock, own family, plain-library chi2 (truth 36.27, 27, 1, 1)
  dr4_s22   DR4 Miras (log P <= 2.6), Sormani+22, solar frame FIXED, 832 libraries, symmetrised-library chi2 (the adopted DR4 chi2)
  dr4_h24   DR4 Miras, Hunter+24, same
Usage: python stationarity_ratio_prior_posteriors.py [--cases ...] [--lo 0.65 --hi 1]   (0.65-1 keeps the original file names; others get _<lo>_to_<hi>)
Output: results/stationarity_ratio_prior_posteriors.{csv,txt}, results/stationarity_ratio_prior_chain_<case>_<variant>.npy,
        figures/stationarity_ratio_prior_0p65_to_1_corner_regular_grid_<case>.png
"""
import argparse

import numpy as np
import pandas as pd
import emcee
from scipy.optimize import minimize
import matplotlib.pyplot as plt
import corner

import test1_gp_emulator as ge
from stationarity_reward_test import CASES as MOCKS
from common import RESULTS_DIR, set_style, savefig, BLUE_RAMP, ACCENT

B = "fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024"
G = "_r0.3_z2_dz2"
LO_R, HI_R = 0.65, 1.0          # set from --lo / --hi in main()
TAG = ""
KEYS = ["Omega_abs", "phi_b_deg", "S", "bar_frac"]
NAMES = [r"$|\Omega_b|$", r"$\phi_b$", r"$S$", "bar_frac"]


def load(case):
    if case in ("t7_g16", "au18_g16"):
        c = MOCKS[case]
        tr = pd.read_csv(RESULTS_DIR / f"stationarity_reward_{case}.csv")
        jit = pd.read_csv(RESULTS_DIR / f"chi2_jitter_per_grid_{c['jitter']}.csv")
        return dict(run=c["run"], tr=tr, chi2=tr[f"chi2_{B}_sfratio{G}"].values, ratio=tr.r_plain.values, jit=jit[jit.grid == G],
                    truth=[c["truth"][k] for k in KEYS], label=c["label"] + ", plain-library χ²")
    fam, lab = {"dr4_s22": ("sormani22", "Sormani+22"), "dr4_h24": ("hunter24", "Hunter+24")}[case]
    sub = f"gaia_dr4_mira_lmcw0686_{fam}_logp_le_2p6_sym4"
    st = pd.read_csv(RESULTS_DIR / f"stationarity_reward_dr4_{case[-3:]}.csv")
    ev = pd.read_csv(RESULTS_DIR / sub / "evals.csv")
    tr = ev[ev.kind == "qmc"].merge(st, on="idx").reset_index(drop=True)
    jit = pd.read_csv(RESULTS_DIR / f"chi2_jitter_per_grid_dr4_mira_lmcw_{case[-3:]}_sym4_logp_le_2p6.csv")
    return dict(run=sub, tr=tr, chi2=tr[f"chi2_{B}_sfratio{G}_sym4_logp_le_2p6"].values, ratio=tr.r_plain.values, jit=jit[jit.grid == G],
                truth=None, label=f"DR4 Miras (log P ≤ 2.6), {lab}, solar frame fixed, symmetrised-library χ²")


def cv_rms(u, y, k=5):
    idx = np.random.default_rng(0).permutation(len(u))
    res = []
    for f in range(k):
        te = idx[f::k]
        tr = np.setdiff1d(idx, te)
        e = ge.Emulator(u[tr], y[tr])
        res.append(np.atleast_1d(e.predict(u[te])) - y[te])
    return float(np.sqrt(np.mean(np.concatenate(res) ** 2)))


def sample(u, y, lnr_emu=None, extra_ok=None):
    """extra_ok(q) -> bool: any further prior on the unit-cube point (used by potential_bar_prior_posteriors.py)."""
    emu = ge.Emulator(u, y)

    def ok(q):
        if np.any(q < 0) or np.any(q > 1):
            return False
        if extra_ok is not None and not extra_ok(q):
            return False
        if lnr_emu is None:
            return True
        r = float(np.exp(np.atleast_1d(lnr_emu.predict(q))[0]))
        return LO_R <= r <= HI_R

    def lp(q):
        return float(np.atleast_1d(emu.predict(q))[0]) if ok(q) else -np.inf

    starts = [x for x in u[np.argsort(-y)] if ok(x)][:8]
    best = None
    for x0 in starts:
        r = minimize(lambda q: -lp(q) if np.isfinite(lp(q)) else 1e6, x0, method="Nelder-Mead", options=dict(maxiter=400))
        if ok(r.x) and (best is None or r.fun < best.fun):
            best = r
    x0 = best.x if best is not None else starts[0]
    p0 = []
    rng = np.random.default_rng(1)
    while len(p0) < 32:
        q = np.clip(x0 + 1e-3 * rng.standard_normal(4), 0, 1)
        if ok(q):
            p0.append(q)
    s = emcee.EnsembleSampler(32, 4, lp)
    s.random_state = np.random.RandomState(2).get_state()
    s.run_mcmc(np.array(p0), 3000, progress=False)
    return ge.from_unit(s.get_chain(discard=1000, thin=5, flat=True))


def corner_pair(case, D, chains, T1, name=None):
    set_style()
    fig = plt.figure(figsize=(19, 10))
    outer = fig.add_gridspec(1, 2, wspace=0.16, left=0.05, right=0.99, bottom=0.07, top=0.83)
    allch = np.vstack([c for _, c in chains])
    rng = [tuple(np.percentile(allch[:, i], [0.3, 99.7])) for i in range(4)]
    rng = [(a - 0.05 * (b - a), b + 0.05 * (b - a)) for a, b in rng]
    tru = D["truth"]
    for jx, (lab, ch) in enumerate(chains):
        inner = outer[jx].subgridspec(4, 4, wspace=0.07, hspace=0.07)
        q = np.percentile(ch, [16, 50, 84], axis=0)
        for r in range(4):
            for cc in range(r + 1):
                ax = fig.add_subplot(inner[r, cc])
                if r == cc:
                    ax.hist(ch[:, r], bins=30, range=rng[r], histtype="step", color=BLUE_RAMP[5], lw=1.5, density=True)
                    for v in q[:, r]:
                        ax.axvline(v, color=BLUE_RAMP[5], ls="--", lw=1)
                    if tru:
                        ax.axvline(tru[r], color=ACCENT, lw=2)
                    ax.set_yticks([])
                    ax.set_title(f"{NAMES[r]} = {q[1, r]:.2f}$^{{+{q[2, r] - q[1, r]:.2f}}}_{{-{q[1, r] - q[0, r]:.2f}}}$", fontsize=9.5)
                else:
                    corner.hist2d(ch[:, cc], ch[:, r], ax=ax, range=[rng[cc], rng[r]], bins=25, smooth=1.0, levels=(0.393, 0.865),
                                  plot_datapoints=False, plot_density=False, fill_contours=True, color=BLUE_RAMP[5])
                    if tru:
                        ax.axvline(tru[cc], color=ACCENT, lw=1.5)
                        ax.axhline(tru[r], color=ACCENT, lw=1.5)
                        ax.plot(tru[cc], tru[r], "s", color=ACCENT, ms=5)
                    ax.set_ylim(rng[r])
                ax.set_xlim(rng[cc])
                if r == 3:
                    ax.set_xlabel(NAMES[cc])
                else:
                    ax.set_xticklabels([])
                if cc == 0 and r > 0:
                    ax.set_ylabel(NAMES[r])
                elif r != cc:
                    ax.set_yticklabels([])
                ax.tick_params(labelsize=8)
        pos = outer[jx].get_position(fig)
        extra = (" truth in 68%: " + "; ".join(f"{n} {'in' if q[0, i] <= tru[i] <= q[2, i] else 'OUT'}" for i, n in zip((0, 3), ("Ω_b", "bar_frac")))) if tru else ""
        fig.text(pos.x0 + 0.5 * pos.width, 0.875, f"{lab}\nshare bar_frac < 0.7: {np.mean(ch[:, 3] < 0.7):.2f}; share Ω_b < 30: {np.mean(ch[:, 0] < 30):.2f};{extra}",
                 ha="center", va="bottom", fontsize=11.5)
    t = f"; truth (orange): Ω_b {tru[0]:.2f}, φ_b {tru[1]:g}, S {tru[2]:g}, bar_frac {tru[3]:g}" if tru else ""
    fig.suptitle(f"{D['label']} — regular grid (0.3 kpc rings, one |z| < 2 layer), T1 = {T1:.1f}{t}", fontsize=12, x=0.01, ha="left", y=0.995)
    savefig(fig, name or f"stationarity_ratio_prior_{LO_R:g}_to_{HI_R:g}_corner_regular_grid_{case}".replace(".", "p"))
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cases", nargs="+", default=["t7_g16", "au18_g16", "dr4_s22", "dr4_h24"])
    ap.add_argument("--lo", type=float, default=0.65, help="lower bound of the ratio prior (default 0.65)")
    ap.add_argument("--hi", type=float, default=1.0, help="upper bound of the ratio prior (default 1)")
    a = ap.parse_args()
    global LO_R, HI_R, TAG
    LO_R, HI_R = a.lo, a.hi
    TAG = "" if (LO_R, HI_R) == (0.65, 1.0) else f"_{LO_R:g}_to_{HI_R:g}".replace(".", "p")   # 0.65-1 keeps its original file names
    rows = []
    for case in a.cases:
        D = load(case)
        ge.use_run(D["run"])
        u = ge.to_unit(D["tr"])
        T1 = float(np.std(D["jit"].chi2.values[1:] - D["jit"].chi2.values[0], ddof=1))
        y = -(D["chi2"] - D["chi2"].min()) / (2 * T1)
        lnr = np.log(D["ratio"])
        inside = (D["ratio"] >= LO_R) & (D["ratio"] <= HI_R)
        print(f"\n=== {case}: {len(u)} design points, T1 {T1:.2f}; design points with {LO_R:g} <= ratio <= {HI_R:g}: {inside.mean():.2f}; "
              f"emulator of ln(ratio), 5-fold CV rms {cv_rms(u, lnr):.3f}", flush=True)
        lnr_emu = ge.Emulator(u, lnr)
        chains = []
        for tag, lab, pr in (("chi2_only", "kinematic χ² only", None), ("ratio_prior", f"χ² + prior {LO_R:g} ≤ ratio ≤ {HI_R:g}", lnr_emu)):
            ch = sample(u, y, pr)
            np.save(RESULTS_DIR / f"stationarity_ratio_prior_chain_{case}_{tag}{TAG}.npy", ch)
            chains.append((lab, ch))
            q = np.percentile(ch, [16, 50, 84], axis=0)
            r_post = np.exp(np.atleast_1d(lnr_emu.predict(ge.to_unit(pd.DataFrame(ch[::20], columns=KEYS)))))
            row = dict(case=case, variant=tag, T1=T1, weak_share=float(np.mean(ch[:, 3] < 0.7)), slow_share=float(np.mean(ch[:, 0] < 30)),
                       ratio_p50=float(np.median(r_post)), share_ratio_outside=float(np.mean((r_post < LO_R) | (r_post > HI_R))))
            for i, k in enumerate(KEYS):
                row[f"{k}_p16"], row[f"{k}_p50"], row[f"{k}_p84"] = q[:, i]
                if D["truth"]:
                    row[f"{k}_in68"] = bool(q[0, i] <= D["truth"][i] <= q[2, i])
            rows.append(row)
            ins = lambda i: ("" if not D["truth"] else (" in" if row[f"{KEYS[i]}_in68"] else " OUT"))
            print(f"  {lab:28s}: Omega {q[1, 0]:.2f} ({q[0, 0]:.2f}-{q[2, 0]:.2f}){ins(0)} | phi {q[1, 1]:.1f}{ins(1)} | S {q[1, 2]:.2f} ({q[0, 2]:.2f}-{q[2, 2]:.2f}){ins(2)} | "
                  f"bar_frac {q[1, 3]:.2f} ({q[0, 3]:.2f}-{q[2, 3]:.2f}){ins(3)} | weak {row['weak_share']:.2f}, Omega<30 {row['slow_share']:.2f} | "
                  f"emulated ratio median {row['ratio_p50']:.2f}, outside [{LO_R:g}, {HI_R:g}] {row['share_ratio_outside']:.2f}", flush=True)
        corner_pair(case, D, chains, T1)
    pd.DataFrame(rows).to_csv(RESULTS_DIR / f"stationarity_ratio_prior_posteriors{TAG}.csv", index=False)


if __name__ == "__main__":
    main()
