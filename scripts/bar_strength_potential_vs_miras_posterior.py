"""Is the slow, weak-bar potential's bar far weaker than the bar measured from the Miras' density and from their stacked orbits?
(user, 2026-12-07). Over the POSTERIOR, not single points.

For DR4 (log P <= 2.6, solar frame fixed, symmetrised-library chi2 on the regular grid, chains of stationarity_ratio_prior_posteriors.py),
for every posterior sample (thinned) of Hunter+24 and Sormani+22, the bar-aligned A2/A0 (mean of the 1-4 kpc rings, |z| < 3; the
measure of the 2026-12-05 table, stacked_orbit_bar_by_mode.py):
  potential  A2/A0 of the trial potential's BARYON surface density at (bar_frac, S) (stacked_orbit_bar_by_mode.model_a2 /
             baryons), on a 14 x 12 grid in (bar_frac, S) and interpolated (bilinear);
  Miras      A2/A0 of the observed Miras in the sample's bar frame (a_data of the design points, interpolated in phi_b);
  orbits     A2/A0 of their stacked orbits observed with distance errors (K = 2) = ratio x Miras, with the ratio from the ln(ratio)
             emulator (as the prior).
Split: slow mode (Omega_b < 30) and fast mode (Omega_b >= 30).
Usage: python bar_strength_potential_vs_miras_posterior.py [--prior 0p7_to_1]
Output: results/bar_strength_potential_vs_miras_posterior.{csv,txt}, figures/dr4_bar_strength_potential_vs_miras_and_orbits_posterior.png
"""
import argparse

import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator
import matplotlib.pyplot as plt

import test1_gp_emulator as ge
import stacked_orbit_bar_by_mode as so
from stationarity_reward_test import SEL
from common import RESULTS_DIR, set_style, savefig, BLUE_RAMP, ACCENT, INK, INK_2

FAMS = {"dr4_h24": ("hunter24", "mw", "Hunter+24"), "dr4_s22": ("sormani22", "sormani22", "Sormani+22")}
KEYS = ["Omega_abs", "phi_b_deg", "S", "bar_frac"]
F_GRID = np.linspace(0.25, 1.5, 14)
S_GRID = np.linspace(0.5, 1.8, 12)


def potential_a2_table(galaxy):
    T = np.zeros((len(F_GRID), len(S_GRID)))
    for i, f in enumerate(F_GRID):
        for j, S in enumerate(S_GRID):
            T[i, j] = float(np.mean(so.model_a2(so.baryons(galaxy, f, S))[SEL]))
    return RegularGridInterpolator((F_GRID, S_GRID), T)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prior", default="0p7_to_1", help="tag of the prior chains (stationarity_ratio_prior_chain_<case>_ratio_prior_<tag>.npy); "
                    "'0p65_to_1' = the original file names")
    a = ap.parse_args()
    sfx = "" if a.prior == "0p65_to_1" else f"_{a.prior}"
    set_style()
    rows = []
    fig, ax = plt.subplots(1, 2, figsize=(17, 6.5), layout="constrained", sharey=True)
    for axx, (case, (fam, galaxy, lab)) in zip(ax, FAMS.items()):
        pot = potential_a2_table(galaxy)
        st = pd.read_csv(RESULTS_DIR / f"stationarity_reward_dr4_{case[-3:]}.csv")
        sub = f"gaia_dr4_mira_lmcw0686_{fam}_logp_le_2p6_sym4"
        ev = pd.read_csv(RESULTS_DIR / sub / "evals.csv")
        tr = ev[ev.kind == "qmc"].merge(st, on="idx").reset_index(drop=True)
        ge.use_run(sub)
        lnr_emu = ge.Emulator(ge.to_unit(tr), np.log(tr.r_plain.values))
        o = np.argsort(tr.phi_b_deg.values)
        a_data_of_phi = lambda phi: np.interp(phi, tr.phi_b_deg.values[o], pd.Series(tr.a_data.values[o]).rolling(25, center=True, min_periods=1).median().values)
        for variant, f in (("chi2 only", f"stationarity_ratio_prior_chain_{case}_chi2_only{sfx}.npy"),
                           (f"+ prior {a.prior.replace('p', '.').replace('_to_', '-')}", f"stationarity_ratio_prior_chain_{case}_ratio_prior{sfx}.npy")):
            ch = np.load(RESULTS_DIR / f)[::10]
            A_pot = pot(np.column_stack([np.clip(ch[:, 3], F_GRID[0], F_GRID[-1]), np.clip(ch[:, 2], S_GRID[0], S_GRID[-1])]))
            A_mir = a_data_of_phi(ch[:, 1])
            A_orb = np.exp(np.atleast_1d(lnr_emu.predict(ge.to_unit(pd.DataFrame(ch, columns=KEYS))))) * A_mir
            for mode, m in (("slow (Omega < 30)", ch[:, 0] < 30), ("fast (Omega >= 30)", ch[:, 0] >= 30), ("all", np.ones(len(ch), bool))):
                if m.sum() < 20:
                    continue
                r = dict(family=lab, variant=variant, mode=mode, share=float(m.mean()), Omega=float(np.median(ch[m, 0])),
                         bar_frac=float(np.median(ch[m, 3])), S=float(np.median(ch[m, 2])),
                         A2_potential=float(np.median(A_pot[m])), A2_potential_16=float(np.percentile(A_pot[m], 16)), A2_potential_84=float(np.percentile(A_pot[m], 84)),
                         A2_orbits=float(np.median(A_orb[m])), A2_miras=float(np.median(A_mir[m])),
                         potential_over_miras=float(np.median(A_pot[m] / A_mir[m])), orbits_over_potential=float(np.median(A_orb[m] / A_pot[m])))
                rows.append(r)
                print(f"{lab:10s} {variant:16s} {mode:18s} share {r['share']:.2f}: Omega {r['Omega']:.1f}, bar_frac {r['bar_frac']:.2f}, S {r['S']:.2f} | "
                      f"A2 potential {r['A2_potential']:.3f} ({r['A2_potential_16']:.3f}-{r['A2_potential_84']:.3f}), stacked orbits {r['A2_orbits']:.3f}, "
                      f"Miras {r['A2_miras']:.3f} | potential/Miras {r['potential_over_miras']:.2f}, orbits/potential {r['orbits_over_potential']:.2f}", flush=True)
            if variant != "chi2 only":
                slow = ch[:, 0] < 30
                for m, mk, nm in ((slow, "o", "slow mode (Ω_b < 30)"), (~slow, "s", "fast mode (Ω_b ≥ 30)")):
                    axx.scatter(ch[m, 3], A_pot[m], s=6, marker=mk, color=BLUE_RAMP[3] if nm.startswith("slow") else BLUE_RAMP[6], alpha=0.5,
                                label=f"potential's baryon bar, {nm} ({m.mean():.0%})")
                    axx.scatter(ch[m, 3], A_orb[m], s=6, marker=mk, color=INK_2 if nm.startswith("slow") else INK, alpha=0.4,
                                label=f"stacked orbits (observed), {nm}")
                q = np.percentile(A_mir, [16, 50, 84])
                axx.axhspan(q[0], q[2], color=ACCENT, alpha=0.25, label=f"observed Miras: {q[1]:.3f}")
                axx.set(xlabel="bar_frac", title=f"DR4 Miras, {lab} (frame fixed): posterior samples, {variant}")
                axx.legend(frameon=False, fontsize=7.5, loc="upper left", markerscale=2)
    ax[0].set_ylabel("bar-aligned A2/A0, mean of the 1–4 kpc rings")
    fig.suptitle("Bar strength over the posterior: the trial potential's baryons vs the observed Miras and their stacked orbits "
                 "(regular grid, symmetrised χ²)", fontsize=11.5, x=0.01, ha="left")
    savefig(fig, "dr4_bar_strength_potential_vs_miras_and_orbits_posterior")
    pd.DataFrame(rows).to_csv(RESULTS_DIR / "bar_strength_potential_vs_miras_posterior.csv", index=False)


if __name__ == "__main__":
    main()
