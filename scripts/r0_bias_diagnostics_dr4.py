"""Why do the 8-parameter DR4 fits put R0 at the 7.6 kpc edge? (user, 2026-12-07: "we need to consider why R0 is very biased
compared to other measurements. Anything inside 8-8.4 is acceptable. 7.6 is very unacceptable.")

(A) How strongly does the likelihood reject R0 = 8-8.4?  For both 8-parameter runs (Hunter+24 frame8, Sormani+22 frame8 phi_b
    15-30): the best design point in R0 bins (no emulator) for the kinematic chi2 alone (Delta chi2 / (2 T1)) and with the
    stationarity term (tau 0.1); and the emulated PROFILE ln L(R0) (max over the other 7 parameters, L-BFGS-B from the 12 best
    design points; same emulator as the posteriors).
(B) Where does our Mira distance scale put the Galactic Centre?  Adopted catalogue (LMC W_JKs = Ks - 0.686 (J - Ks) relation),
    Miras with dm_err < 0.4 toward the bulge (|l| < 4 deg, 3 < |b| < 12 deg): KDE mode and median of d in bins of |b| and of the
    reddening E(J - Ks) = (J - Ks) - (J - Ks)_0(log P), with (J - Ks)_0(log P) the median colour-period line of high-latitude
    Miras (|b| > 30 deg, low extinction). If the 0.686 coefficient over-corrects reddening along these sightlines (a steeper
    extinction law, e.g. A_Ks / E(J - Ks) ~ 0.5 toward the bulge, Nishiyama et al. 2009 -- to be checked), W is too bright by
    (0.686 - k) E(J - Ks) and the distances shrink with E(J - Ks).
Usage: python r0_bias_diagnostics_dr4.py [--likelihood] [--distances]
Output: results/r0_bias_diagnostics_dr4.txt (tee), figures/gaia_dr4_miras_bulge_distance_peak_vs_latitude_and_reddening.png
"""
import argparse
import os

import numpy as np
import pandas as pd

from common import ROOT, RESULTS_DIR

R0_BINS = np.array([7.6, 7.8, 8.0, 8.2, 8.4, 8.6])
R0_GRID = np.array([7.6, 7.7, 7.8, 7.9, 8.0, 8.1, 8.178, 8.3, 8.4, 8.5, 8.6])
GRID = "_geo20_z2_dz2"
B = "fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024"


def likelihood():
    import importlib
    from scipy.optimize import minimize
    from solar_frame_feasibility_t7 import emulator
    for fam in ("hunter24", "sormani22"):
        os.environ["DR4_FRAME8_FAMILY"] = fam
        import dr4_h24_bar_and_frame_search as fr
        fr = importlib.reload(fr)
        ev = pd.read_csv(fr.OUT / "evals.csv").merge(pd.read_csv(fr.OUT / "stationarity_ratio.csv"), on="idx")
        jit = pd.read_csv(fr.OUT / "chi2_jitter.csv")
        j = jit[jit.grid == GRID]
        T1 = float(np.std(j.chi2.values[1:] - j.chi2.values[0], ddof=1))
        col = f"chi2_{B}_sfratio{GRID}"
        yk = -(ev[col].values - ev[col].min()) / (2 * T1)
        ys = yk - 0.5 * (np.log(ev.ratio.values) / 0.1) ** 2
        print(f"\n=== {fr.FAM['label']} ({fr.RUN}), T1 {T1:.2f} on geo20; ln L relative to the best design point")
        print("  R0 bin      n   best kinematic ln L (its V/R0)   best ln L with stationarity tau 0.1 (its Omega_b, bar_frac)")
        for lo, hi in zip(R0_BINS[:-1], R0_BINS[1:]):
            m = (ev.R0 >= lo) & (ev.R0 < hi)
            ik, is_ = np.argmax(np.where(m, yk, -np.inf)), np.argmax(np.where(m, ys, -np.inf))
            print(f"  {lo:.1f}-{hi:.1f}  {m.sum():4d}   {yk[ik] - yk.max():7.2f} ({ev.V_sun[ik] / ev.R0[ik]:.2f})            "
                  f"{ys[is_] - ys.max():7.2f} ({ev.Omega_abs[is_]:.1f}, {np.exp(ev.lnf[is_]):.2f})")
        u = fr.to_unit(ev)
        k0 = fr.PARS.index("R0")
        for name, y in (("kinematic only", yk), ("with stationarity tau 0.1", ys)):
            emu = emulator(u, y)
            starts = u[np.argsort(-y)[:12]]
            prof = []
            for R0 in R0_GRID:
                ur = (R0 - fr.BOX["R0"][0]) / (fr.BOX["R0"][1] - fr.BOX["R0"][0])
                best = (-np.inf, None)
                for s in starts:
                    x0 = np.delete(s, k0)
                    f = lambda x: -float(emu(np.insert(x, k0, ur))[0])
                    r = minimize(f, x0, method="L-BFGS-B", bounds=[(0, 1)] * (len(x0)))
                    if -r.fun > best[0]:
                        best = (-r.fun, np.insert(r.x, k0, ur))
                q = fr.from_unit(best[1][None])[0]
                prof.append((R0, best[0], q))
            top = max(p[1] for p in prof)
            print(f"  emulated profile ln L(R0), {name}: " + ", ".join(f"{R0:g}: {lp - top:+.2f}" for R0, lp, _ in prof))
            print("      at the profile maximum per R0, (Omega_b, bar_frac, V_sun, V/R0): " +
                  "; ".join(f"{R0:g}: ({q[0]:.1f}, {np.exp(q[3]):.2f}, {q[6]:.0f}, {q[6] / R0:.1f})" for R0, _, q in prof if R0 in (7.6, 7.8, 8.0, 8.178, 8.4)))


def distances():
    import matplotlib.pyplot as plt
    from scipy.stats import gaussian_kde
    from common import set_style, savefig, BLUE_RAMP, ACCENT, INK
    set_style()
    c = pd.read_csv(ROOT / "data/gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation.csv",
                    usecols=["l", "b", "j_m", "ks_m", "logp", "dm", "dm_err", "d_kpc", "W_JKs", "ph_qual"])
    c = c[np.isfinite(c.dm) & (c.dm_err < 0.4) & np.isfinite(c.j_m) & np.isfinite(c.ks_m)].copy()
    c["l180"] = ((c.l + 180) % 360) - 180
    c["JK"] = c.j_m - c.ks_m
    hi = c[np.abs(c.b) > 30]
    e = np.arange(2.0, 2.81, 0.1)
    mid, med = [], []
    for a, b_ in zip(e[:-1], e[1:]):
        m = (hi.logp >= a) & (hi.logp < b_)
        if m.sum() >= 15:
            mid.append(0.5 * (a + b_)); med.append(np.median(hi.JK[m]))
    coef = np.polyfit(mid, med, 1)
    print(f"\nintrinsic colour from {len(hi):,} Miras at |b| > 30 deg: (J - Ks)_0 = {coef[1]:.3f} + {coef[0]:.3f} log P "
          f"(medians in 0.1 dex bins: {', '.join(f'{x:.2f}:{y:.2f}' for x, y in zip(mid, med))})")
    c["EJK"] = c.JK - np.polyval(coef, c.logp)
    bul = c[(np.abs(c.l180) < 4) & (np.abs(c.b) > 3) & (np.abs(c.b) < 12)]
    print(f"bulge window |l| < 4, 3 < |b| < 12 deg: {len(bul):,} Miras; E(J - Ks) median {bul.EJK.median():.2f} (16-84% "
          f"{bul.EJK.quantile(0.16):.2f}-{bul.EJK.quantile(0.84):.2f})")
    grid = np.linspace(3, 14, 1101)

    def peak(d):
        k = gaussian_kde(d, bw_method=0.15)
        return float(grid[np.argmax(k(grid))]), float(np.median(d))

    fig, ax = plt.subplots(1, 2, figsize=(16, 6), layout="constrained")
    rows = []
    for col_, (lab, edges, key) in enumerate((("|b| [deg]", [3, 4.5, 6, 8, 12], np.abs(bul.b)),
                                             ("E(J − Ks) [mag]", [-0.2, 0.15, 0.3, 0.5, 0.8, 2.5], bul.EJK))):
        a = ax[col_]
        for i, (lo, hi_) in enumerate(zip(edges[:-1], edges[1:])):
            m = (key >= lo) & (key < hi_)
            if m.sum() < 50:
                continue
            d = bul.d_kpc[m].values
            pk, md = peak(d)
            k = gaussian_kde(d, bw_method=0.15)
            a.plot(grid, k(grid), color=BLUE_RAMP[2 + i], lw=1.8, label=f"{lab.split(' [')[0]} {lo:g}–{hi_:g}: N {m.sum():,}, mode {pk:.2f}, median {md:.2f} kpc")
            rows.append((lab, lo, hi_, int(m.sum()), pk, md, float(np.median(bul.EJK[m]))))
            print(f"  {lab:16s} {lo:5.2f}-{hi_:5.2f}: N {m.sum():5d}, median E(J-Ks) {np.median(bul.EJK[m]):.2f}: distance mode {pk:.2f}, median {md:.2f} kpc")
        a.axvline(8.178, color=ACCENT, ls="--", lw=1.4, label="R0 = 8.178 kpc (GRAVITY 2019)")
        a.axvline(7.75, color=INK, ls=":", lw=1.4, label="R0 ≈ 7.75–7.80 (our 8-parameter fits)")
        a.set(xlabel="distance (LMC W_JKs relation) [kpc]", ylabel="KDE density", xlim=(3, 14))
        a.set_title(f"Gaia DR4 Miras toward the bulge (|l| < 4°, 3° < |b| < 12°, dm_err < 0.4), split by {lab}", fontsize=10)
        a.legend(frameon=False, fontsize=8)
    savefig(fig, "gaia_dr4_miras_bulge_distance_peak_vs_latitude_and_reddening")
    pd.DataFrame(rows, columns=["split", "lo", "hi", "n", "mode_kpc", "median_kpc", "median_EJK"]).to_csv(RESULTS_DIR / "r0_bias_bulge_distance_peaks.csv", index=False)
    # the size of the effect if the bulge law has A_Ks/E(J-Ks) = k instead of 0.686
    for k in (0.5, 0.53, 0.6):
        f = 10 ** (-0.2 * (0.686 - k) * bul.EJK.median())
        print(f"  if A_Ks/E(J-Ks) = {k} along these sightlines: W too bright by {(0.686 - k) * bul.EJK.median():.3f} mag at the median E(J-Ks); "
              f"distances x {f:.3f} (8.178 -> {8.178 * f:.2f} kpc)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--likelihood", action="store_true")
    ap.add_argument("--distances", action="store_true")
    a = ap.parse_args()
    if a.distances:
        distances()
    if a.likelihood:
        likelihood()


if __name__ == "__main__":
    main()
