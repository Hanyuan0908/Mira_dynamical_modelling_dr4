"""Does a global shift of the Mira line-of-sight velocities (a zero-point error of a few km/s) remove the near/far asymmetry of
the v_R butterfly? Data: the final catalogue (data/gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv,
in_galactic_6d_sample). For each shift dv in -5 ... +5 km/s: v_los = v0 + dv, the Galactocentric velocities recomputed
(observe.to_galactocentric; positions unchanged), and the v_R m = 2 term at R 1-4 kpc, |z| < 1 kpc
(test_dr4_mira_vR_quadrupole_vs_osarg.m2) on all stars, the near side (x < 0) and the far side (x > 0); all periods and log P < / >= 2.45.
Figure: figures/gaia_dr4_lpv/mira_vR_quadrupole_near_far_vs_rv_zero_point_shift.png
Run: python scripts/test_mira_rv_zero_point_shift_near_far.py
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import DATA_DIR, ACCENT, INK_2, BLUE_RAMP, set_style, savefig
from observe import to_galactocentric
from test_dr4_mira_vR_quadrupole_vs_osarg import m2

SHIFTS = [-5, -3, -2, -1, 0, 1, 2, 3, 5]


def main():
    f = pd.read_csv(DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv", low_memory=False)
    s = f[f["in_galactic_6d_sample"]].copy()
    print(f"Galactic 6D Miras: {len(s):,}")
    rows = []
    for dv in SHIFTS:
        x, y, z, vx, vy, vz = to_galactocentric(s["l"].to_numpy(), s["b"].to_numpy(), s["d_kpc"].to_numpy(), s["pml"].to_numpy(),
                                                s["pmb"].to_numpy(), s["v0"].to_numpy() + dv)
        g = pd.DataFrame({"x": x, "y": y, "z": z, "vx": vx, "vy": vy, "logp": s["logp"].to_numpy()})
        for sub, msk in [("all periods", np.ones(len(g), bool)), ("log P < 2.45", (g["logp"] < 2.45).to_numpy()), ("log P >= 2.45", (g["logp"] >= 2.45).to_numpy())]:
            gg = g[msk]
            qa, qn, qf = m2(gg, 1, 4, nboot=100), m2(gg[gg["x"] < 0], 1, 4, nboot=100), m2(gg[gg["x"] > 0], 1, 4, nboot=100)
            rows.append(dict(dv=dv, sub=sub, all=qa["amp"], all_e=qa["amp_err"], all_node=qa["node"], near=qn["amp"], near_e=qn["amp_err"],
                             near_node=qn["node"], far=qf["amp"], far_e=qf["amp_err"], far_node=qf["node"]))
        r = [x_ for x_ in rows if x_["dv"] == dv]
        print(f"dv {dv:+d} km/s: " + " | ".join(f"{x_['sub']}: all {x_['all']:.1f} @ {x_['all_node']:+.0f}, near {x_['near']:.1f} @ {x_['near_node']:+.0f}, "
                                                f"far {x_['far']:.1f} @ {x_['far_node']:+.0f}, far/near {x_['far'] / x_['near']:.2f}" for x_ in r))
    t = pd.DataFrame(rows)

    set_style()
    fig, axs = plt.subplots(1, 3, figsize=(19, 5.6), sharey=True)
    for ax, sub in zip(axs, ["all periods", "log P < 2.45", "log P >= 2.45"]):
        q = t[t["sub"] == sub]
        ax.errorbar(q["dv"] - 0.08, q["near"], yerr=q["near_e"], color=BLUE_RAMP[5], marker="v", ms=7, capsize=2, label="near side (x < 0)")
        ax.errorbar(q["dv"] + 0.08, q["far"], yerr=q["far_e"], color=ACCENT, marker="^", ms=7, capsize=2, label="far side (x > 0)")
        ax.plot(q["dv"], q["all"], color="k", marker="s", ms=5, lw=1.2, label="both sides")
        for _, r in q.iterrows():
            ax.text(r["dv"], max(r["near"], r["far"]) + 2.5, f"{r['far'] / r['near']:.2f}", ha="center", fontsize=7, color=INK_2)
        ax.axvline(0, color=INK_2, lw=0.6)
        ax.set_xlabel("shift added to every Mira line-of-sight velocity (km/s)")
        ax.set_title(f"{sub}: v_R m = 2, R 1–4 kpc, |z| < 1 kpc (numbers: far/near)", loc="left", fontsize=10)
    axs[0].set_ylabel(r"$\langle v_R\rangle$ m = 2 amplitude (km/s)")
    axs[0].legend(fontsize=8)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/mira_vR_quadrupole_near_far_vs_rv_zero_point_shift")


if __name__ == "__main__":
    main()
