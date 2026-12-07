"""The stationarity ratio AT THE GROUND-TRUTH POTENTIAL across the 25 G < 16 mocks (user, 2026-12-07: "check this ratio across the
25 galaxies we have in the library and give me a general stats of this ratio at the ground truth potential").

Per galaxy (12 N-body snapshots, 13 Auriga): own family at bar_frac 1, S 1, phi_b 27 deg, Omega_b = the truth (N-body: the simulation
table's finite-difference pattern speed at the snapshot time; Auriga: run_meta omega_truth, our Dehnen measurement), as
run_test2_g16_grid_strategies.sh. The mock's tracers are integrated 1 Gyr (accuracy 1e-5, kept every 50 Myr) and the statistic of
the term is measured exactly as in the likelihood (stationarity_ratio_decomposition_mocks.py functions):
  C  the ratio in ln L: orbits from the OBSERVED 6D, the library observed with K = 2 distance draws, over the observed tracers;
  C_S  the same with the library weighted by the mock's exact selection function;
  B  orbits from the TRUE 6D, observed with K = 2 draws, over the observed tracers (no distance errors in the initial conditions);
  A  orbits from the TRUE 6D, unobserved, over the tracers' true positions (selection only).
Usage: python stationarity_ratio_at_truth_suite.py --galaxy nbody_t4   (one galaxy; resumable)
       python stationarity_ratio_at_truth_suite.py --summary
Output: results/stationarity_ratio_at_truth_suite/<galaxy>.json, results/stationarity_ratio_at_truth_suite.csv,
        figures/stationarity_ratio_at_truth_across_25_mocks.png
"""
import argparse
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import h5py
import agama

import steady_state_likelihood as ssl
import stacked_orbit_bar_by_mode as so
from stationarity_ratio_decomposition_mocks import a2, integrate, TrueS, unobserved, observed, PHI
from common import ROOT, RESULTS_DIR

GALAXIES = ["nbody_t2", "nbody_t2.375", "nbody_t2.625", "nbody_t3", "nbody_t3.375", "nbody_t3.625", "nbody_t4", "nbody_t4.5", "nbody_t5",
            "nbody_t5.5", "nbody_t6.25", "nbody", "au5", "au9", "au10", "au12", "au14", "au17", "au18", "au20", "au22", "au24", "au26",
            "au27", "au28"]
MOCKS = Path(os.environ.get("MIRA_MOCKS_DRIVE", "/Volumes/USB/hanyuan/projects/mira_dynamics_dr4/Mira_dynamical_modelling_dr4/mock"))
OUT = RESULTS_DIR / "stationarity_ratio_at_truth_suite"


def short(g):
    return "t7" if g == "nbody" else g.replace("nbody_", "") if g.startswith("nbody_") else g


def truth_omega(g):
    if g.startswith("nbody"):
        from galaxies import galaxy
        t = galaxy(g)["time"]
        tab = pd.read_csv(MOCKS / "Nbody/bar_strength_and_pattern_speed.csv")      # on the drive (mock/Nbody is not local)
        return float(tab.loc[np.isclose(tab.snap_time, t), "pattern_speed_fd"].iloc[0])
    return float(json.load(open(RESULTS_DIR / f"test2_{short(g)}_sf_12p5pct_g16_axifix" / "run_meta.json"))["omega_truth"])


def run(g):
    OUT.mkdir(parents=True, exist_ok=True)
    f_out = OUT / f"{g}.json"
    if f_out.exists():
        print(f"{g}: exists")
        return
    agama.setUnits(mass=1, length=1, velocity=1)
    ssl.ACCURACY = 1e-5
    Om = truth_omega(g)
    with h5py.File(MOCKS / f"{g}_mock_selection_g16_sigmaDM0.271_N36k.hdf5", "r") as f:
        obs = np.column_stack([f[k][:] for k in ("x", "y", "z", "vx", "vy", "vz")]).astype(float)
        tru = np.column_stack([f[k + "_true"][:] for k in ("x", "y", "z", "vx", "vy", "vz")]).astype(float)
        sigma = float(f.attrs["sigma_DM"])
        assert f.attrs["galaxy"] == g, (f.attrs["galaxy"], g)
        Strue = TrueS(f)
    pot = ssl.bar_aligned_potential(1.0, 1.0, g)
    tr_true, tr_obs = integrate(pot, tru, Om), integrate(pot, obs, Om)
    bar = lambda s: ssl.rotate_z(s, np.radians(PHI))
    d_true = a2(*bar(tru)[np.abs(tru[:, 2]) < so.ZMAX][:, :2].T)
    d_obs = a2(*bar(obs)[np.abs(obs[:, 2]) < so.ZMAX][:, :2].T)
    r = dict(galaxy=g, kind="N-body" if g.startswith("nbody") else "Auriga", Omega_true=Om, n=len(obs), A_data_true=d_true, A_data_obs=d_obs,
             A_lib_C=observed(tr_obs, sigma), A_lib_CS=observed(tr_obs, sigma, Strue), A_lib_B=observed(tr_true, sigma), A_lib_A=unobserved(tr_true))
    r.update(C=r["A_lib_C"] / d_obs, C_S=r["A_lib_CS"] / d_obs, B=r["A_lib_B"] / d_obs, A=r["A_lib_A"] / d_true)
    json.dump(r, open(f_out, "w"), indent=1)
    print(f"{g}: Omega {Om:.2f}; ratio in ln L (C) {r['C']:.3f}, with exact S {r['C_S']:.3f}; true-6D orbits (B) {r['B']:.3f}; "
          f"selection only (A) {r['A']:.3f}", flush=True)


def summary():
    import matplotlib.pyplot as plt
    from common import set_style, savefig, BLUE_RAMP, ACCENT, INK, INK_2
    df = pd.DataFrame([json.load(open(OUT / f"{g}.json")) for g in GALAXIES if (OUT / f"{g}.json").exists()])
    df.to_csv(RESULTS_DIR / "stationarity_ratio_at_truth_suite.csv", index=False)
    print(f"{len(df)} galaxies")
    for col, lab in (("C", "ratio in ln L (orbits from observed 6D, observed library)"), ("C_S", "same, library weighted by the exact selection"),
                     ("B", "orbits from TRUE 6D, observed library"), ("A", "selection only (true 6D, unobserved)")):
        for kind, d in (("all", df), ("N-body", df[df.kind == "N-body"]), ("Auriga", df[df.kind == "Auriga"])):
            v = d[col].values
            print(f"  {col:3s} {kind:7s} (n {len(v):2d}): median {np.median(v):.3f}, mean {v.mean():.3f} +- {v.std(ddof=1):.3f} (std), "
                  f"16-84% {np.percentile(v, 16):.3f}-{np.percentile(v, 84):.3f}, range {v.min():.3f}-{v.max():.3f}  [{lab}]")
    lnC = np.log(df.C.values)
    print(f"  penalty at the truth, 0.5 (ln C / tau)^2: tau 0.1 median {np.median(0.5 * (lnC / 0.1) ** 2):.2f} (range "
          f"{np.min(0.5 * (lnC / 0.1) ** 2):.2f}-{np.max(0.5 * (lnC / 0.1) ** 2):.2f}); tau 0.2 median {np.median(0.5 * (lnC / 0.2) ** 2):.2f}")
    print(f"  ln C: mean {lnC.mean():.3f}, std {lnC.std(ddof=1):.3f} (the scatter of the reference across galaxies, in ln)")
    set_style()
    fig, ax = plt.subplots(1, 2, figsize=(18, 6.5), layout="constrained", gridspec_kw=dict(width_ratios=[2.2, 1]))
    x = np.arange(len(df))
    for col, mk, c, lab in (("A", "^", BLUE_RAMP[2], "A: selection only (true 6D, unobserved)"), ("B", "s", BLUE_RAMP[4], "B: orbits from the true 6D, observed"),
                            ("C", "o", INK, "C: the ratio in ln L (orbits from the observed 6D)")):
        ax[0].plot(x, df[col], mk, color=c, ms=8, label=lab)
    ax[0].axhline(1, color=INK_2, lw=1)
    ax[0].axhline(np.median(df.C), color=ACCENT, ls="--", lw=1.5, label=f"median of C = {np.median(df.C):.2f}")
    ax[0].set_xticks(x, [short(g) for g in df.galaxy], rotation=60, ha="right", rotation_mode="anchor")
    ax[0].set(ylabel="A_lib / A_data at the ground truth", title="stationarity ratio at the ground-truth potential, per galaxy (G < 16 mocks, 12.5% distance errors)")
    ax[0].legend(frameon=False, fontsize=9)
    for kind, c in (("N-body", BLUE_RAMP[5]), ("Auriga", ACCENT)):
        ax[1].hist(df.C[df.kind == kind], bins=np.arange(0.5, 1.15, 0.04), color=c, alpha=0.6, label=f"{kind} ({(df.kind == kind).sum()})")
    ax[1].axvline(1, color=INK_2, lw=1)
    ax[1].set(xlabel="ratio in ln L at the truth (C)", ylabel="galaxies", title="distribution of C")
    ax[1].legend(frameon=False)
    savefig(fig, "stationarity_ratio_at_truth_across_25_mocks")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--galaxy")
    ap.add_argument("--summary", action="store_true")
    a = ap.parse_args()
    if a.galaxy:
        run(a.galaxy)
    if a.summary:
        summary()


if __name__ == "__main__":
    main()
