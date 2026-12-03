"""How much near/far asymmetry of the v_R m = 2 term does the Mira distance error alone produce? (User, 2026-12-03: some asymmetry
is expected because the distance error smears physical distance more on the far side, especially at the far end of the bar.)

Truth: the barred N-body (mock/nbody_stars_mwframe.hdf5; bar at 27 deg, R0 8.122, same frame as the data), 600,000 particles drawn by
mass. Observed: d_obs = d x 10^(0.2 dm_err N(0, 1)) with dm_err drawn per particle from the final Mira catalogue's dm_err (Sanders 2023
LMC scatter (+) 2MASS; data/gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv, Galactic sample): all periods, or the
log P >= 2.45 subset; optionally times (1 + bias). Velocities re-derived from the true proper motions and line-of-sight velocities
(observe.to_galactic / to_galactocentric). Plane masks |b| > 2 / 3 deg stand in for the extinction gap. v_R m = 2 at R 1-4 kpc,
|z| < 1 kpc (test_dr4_mira_vR_quadrupole_vs_osarg.m2), near (x < 0) / far (x > 0); 5 error realisations each.
Figure: figures/gaia_dr4_lpv/nbody_vR_near_far_asymmetry_from_mira_distance_errors.png
Run: python scripts/test_nbody_near_far_from_mira_distance_errors.py
"""
import h5py
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import DATA_DIR, MOCK_DIR, ACCENT, INK_2, BLUE_RAMP, set_style, savefig
from observe import to_galactic, to_galactocentric
from test_dr4_mira_vR_quadrupole_vs_osarg import m2

RNG = np.random.default_rng(61)


def main():
    with h5py.File(MOCK_DIR / "nbody_stars_mwframe.hdf5", "r") as f:
        mass = f["mass"][:]
        idx = np.sort(RNG.choice(len(mass), 600000, replace=False, p=mass / mass.sum()))
        x, y, z, vx, vy, vz = (f[k][:][idx].astype(np.float64) for k in ["x", "y", "z", "vx", "vy", "vz"])
    obs = to_galactic(x, y, z, vx, vy, vz)
    cat = pd.read_csv(DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv", low_memory=False)
    cat = cat[cat["in_galactic_6d_sample"]]
    dme = {"all periods": cat["dm_err"].dropna().to_numpy(), "log P >= 2.45": cat.loc[cat["logp"] >= 2.45, "dm_err"].dropna().to_numpy()}
    print(f"dm_err medians: all {np.median(dme['all periods']):.3f}, log P >= 2.45 {np.median(dme['log P >= 2.45']):.3f} mag")
    models = [("no error", None, 0.0), ("Mira errors, all periods", "all periods", 0.0), ("Mira errors, log P >= 2.45", "log P >= 2.45", 0.0),
              ("log P >= 2.45 errors + 3% bias", "log P >= 2.45", 0.03), ("log P >= 2.45 errors + 5% bias", "log P >= 2.45", 0.05),
              ("log P >= 2.45 errors + 8% bias", "log P >= 2.45", 0.08)]
    rows = []
    for mask_lab, bmin in [("no plane mask", 0.0), ("|b| > 2 deg", 2.0), ("|b| > 3 deg", 3.0)]:
        keep = np.abs(obs["b"]) > bmin
        for lab, key, bias in models:
            nr = 1 if key is None else 5
            amps = []
            for _ in range(nr):
                d = obs["d"][keep].copy()
                if key is not None:
                    e = RNG.choice(dme[key], keep.sum())
                    d = d * 10 ** (0.2 * e * RNG.standard_normal(keep.sum())) * (1 + bias)
                X, Y, Z, VX, VY, VZ = to_galactocentric(obs["l"][keep], obs["b"][keep], d, obs["pml"][keep], obs["pmb"][keep], obs["vlos"][keep])
                df = pd.DataFrame({"x": X, "y": Y, "z": Z, "vx": VX, "vy": VY})
                qn, qf = m2(df[df["x"] < 0], 1, 4, nboot=20), m2(df[df["x"] > 0], 1, 4, nboot=20)
                qa = m2(df, 1, 4, nboot=20)
                amps.append((qa["amp"], qa["node"], qn["amp"], qn["node"], qf["amp"], qf["node"]))
            a = np.array(amps)
            m_, s_ = a.mean(axis=0), a.std(axis=0) if nr > 1 else np.zeros(6)
            ratio = a[:, 4] / a[:, 2]
            rows.append(dict(mask=mask_lab, model=lab, all=m_[0], node=m_[1], near=m_[2], near_sd=s_[2], near_node=m_[3], far=m_[4], far_sd=s_[4],
                             far_node=m_[5], ratio=ratio.mean(), ratio_sd=ratio.std()))
            print(f"{mask_lab}, {lab}: all {m_[0]:.1f} @ {m_[1]:+.0f}; near {m_[2]:.1f} +- {s_[2]:.1f} @ {m_[3]:+.0f}; far {m_[4]:.1f} +- {s_[4]:.1f} @ {m_[5]:+.0f}; "
                  f"far/near {ratio.mean():.2f} +- {ratio.std():.2f}")
    t = pd.DataFrame(rows)

    set_style()
    fig, axs = plt.subplots(1, 3, figsize=(19, 5.8), sharey=True)
    for ax, mask_lab in zip(axs, ["no plane mask", "|b| > 2 deg", "|b| > 3 deg"]):
        q = t[t["mask"] == mask_lab].reset_index(drop=True)
        xs = np.arange(len(q))
        ax.errorbar(xs - 0.08, q["near"], yerr=q["near_sd"], color=BLUE_RAMP[5], marker="v", ms=8, ls="none", capsize=2, label="near (x < 0)")
        ax.errorbar(xs + 0.08, q["far"], yerr=q["far_sd"], color=ACCENT, marker="^", ms=8, ls="none", capsize=2, label="far (x > 0)")
        for x_, r in q.iterrows():
            ax.text(x_, max(r["near"], r["far"]) + 1.5, f"{r['ratio']:.2f}", ha="center", fontsize=8, color=INK_2)
        ax.set_xticks(xs)
        ax.set_xticklabels([m.replace("log P >= 2.45 errors", "long-P errors").replace("Mira errors, ", "") for m in q["model"]], rotation=25, fontsize=8)
        ax.set_title(f"N-body truth, {mask_lab}: v_R m = 2, R 1–4 kpc, |z| < 1\n(numbers: far/near; data: 1.80 all, 0.98 short, 2.40 long)", loc="left", fontsize=10)
    axs[0].set_ylabel(r"$\langle v_R\rangle$ m = 2 amplitude (km/s)")
    axs[0].legend(fontsize=8)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/nbody_vR_near_far_asymmetry_from_mira_distance_errors")


if __name__ == "__main__":
    main()
