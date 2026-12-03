"""Does the solar radius R0 used in the Galactocentric transformation change the near/far asymmetry of the Mira kinematics?
(User, 2026-12-03: "What if we use a different R0 (solar radius) when computing the kinematic from astrometry?")

Data: the final catalogue (data/gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv, in_galactic_6d_sample): l, b,
d_kpc (Sanders 2023 MW relation), pml, pmb, v0. For each R0 in 7.8 ... 8.4 kpc, AGAMA getGalactocentricFromGalactic with
z_sun 20.8 pc and either (a) v_sun fixed at (12.9, 245.6, 7.78) km/s, or (b) v_sun,y = 245.6 x R0 / 8.122 (the proper motion of
Sgr A* held fixed, Reid & Brunthaler 2020). Then the v_R m = 2 term at R 1-4 kpc, |z| < 1 kpc
(test_dr4_mira_vR_quadrupole_vs_osarg.m2) for both sides, the near side (x < 0) and the far side (x > 0), all periods and log P < / >= 2.45;
and the m = 2 of v_phi - <v_phi>_{m=0}(R) (as test_mira_near_far_symmetry_other_fields.py) per side.
Figure: figures/gaia_dr4_lpv/mira_vR_vphi_near_far_asymmetry_vs_solar_radius_R0.png
Run: python scripts/test_mira_near_far_vs_R0.py
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import agama

from common import DATA_DIR, ACCENT, INK_2, BLUE_RAMP, set_style, savefig, Z_SUN_KPC, V_SUN_KMS
from observe import K_PM
from test_dr4_mira_vR_quadrupole_vs_osarg import m2
from dr4_mira_6d_and_kinematic_maps_mira_lc_vlos import vphi_m0
from test_mira_near_far_symmetry_other_fields import m2fit

R0S = [7.8, 7.9, 8.0, 8.122, 8.2, 8.275, 8.4]


def transform(s, R0, scale_vsun):
    vs = (V_SUN_KMS[0], V_SUN_KMS[1] * (R0 / 8.122 if scale_vsun else 1.0), V_SUN_KMS[2])
    x, y, z, vx, vy, vz = agama.getGalactocentricFromGalactic(
        np.radians(s["l"].to_numpy()), np.radians(s["b"].to_numpy()), s["d_kpc"].to_numpy(),
        s["pml"].to_numpy() * K_PM, s["pmb"].to_numpy() * K_PM, s["v0"].to_numpy(),
        galcen_distance=R0, z_sun=Z_SUN_KPC, galcen_v_sun=vs)
    g = pd.DataFrame({"x": x, "y": y, "z": z, "vx": vx, "vy": vy, "logp": s["logp"].to_numpy()})
    g["R"], g["phi"] = np.hypot(x, y), np.arctan2(y, x)
    g["vR"], g["vphi"] = (x * vx + y * vy) / g["R"], -(x * vy - y * vx) / g["R"]
    return g, vs


def main():
    f = pd.read_csv(DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv", low_memory=False)
    s = f[f["in_galactic_6d_sample"]].copy()
    # check: R0 8.122 with fixed v_sun reproduces the catalogue
    g0, _ = transform(s, 8.122, False)
    print(f"check at R0 8.122: max |x - catalogue| {np.max(np.abs(g0['x'].to_numpy() - s['x'].to_numpy())):.1e}, max |vR - catalogue| "
          f"{np.nanmax(np.abs(g0['vR'].to_numpy() - s['vR'].to_numpy())):.1e}")
    rows = []
    for scale in [False, True]:
        for R0 in R0S:
            g, vs = transform(s, R0, scale)
            gz = g[g["z"].abs() < 1].copy()
            a0, _ = vphi_m0(gz)
            gz["dvphi"] = gz["vphi"] - a0
            inner = gz[(gz["R"] > 1) & (gz["R"] < 4) & np.isfinite(gz["dvphi"])]
            for sub, msk in [("all periods", np.ones(len(g), bool)), ("log P < 2.45", (g["logp"] < 2.45).to_numpy()),
                             ("log P >= 2.45", (g["logp"] >= 2.45).to_numpy())]:
                gg = g[msk]
                qa, qn, qf = m2(gg, 1, 4, nboot=100), m2(gg[gg["x"] < 0], 1, 4, nboot=100), m2(gg[gg["x"] > 0], 1, 4, nboot=100)
                ii = inner[(inner["logp"] < 2.45) if sub == "log P < 2.45" else (inner["logp"] >= 2.45) if sub == "log P >= 2.45" else np.ones(len(inner), bool)]
                pn = m2fit(ii.loc[ii["x"] < 0, "phi"].to_numpy(), ii.loc[ii["x"] < 0, "dvphi"].to_numpy())[0]
                pf = m2fit(ii.loc[ii["x"] > 0, "phi"].to_numpy(), ii.loc[ii["x"] > 0, "dvphi"].to_numpy())[0]
                rows.append(dict(scale=scale, R0=R0, vsun_y=vs[1], sub=sub, all=qa["amp"], node=qa["node"], near=qn["amp"], near_e=qn["amp_err"],
                                 near_node=qn["node"], far=qf["amp"], far_e=qf["amp_err"], far_node=qf["node"], vphi_near=pn, vphi_far=pf, N=qa["N"]))
            r = [x_ for x_ in rows if x_["scale"] == scale and x_["R0"] == R0]
            print(f"{'v_sun,y scaled (Sgr A* PM fixed)' if scale else 'v_sun fixed'}, R0 {R0:.3f} (v_sun,y {vs[1]:.1f}): " +
                  " | ".join(f"{x_['sub']}: v_R all {x_['all']:.1f} @ {x_['node']:+.0f}, near {x_['near']:.1f} @ {x_['near_node']:+.0f} / far {x_['far']:.1f} @ "
                             f"{x_['far_node']:+.0f} ({x_['far'] / x_['near']:.2f}); v_phi m2 near {x_['vphi_near']:.1f} / far {x_['vphi_far']:.1f} "
                             f"({x_['vphi_far'] / x_['vphi_near']:.2f}); N {x_['N']}" for x_ in r))
    t = pd.DataFrame(rows)

    set_style()
    fig, axs = plt.subplots(1, 3, figsize=(19, 5.6))
    for ax, sub in zip(axs, ["all periods", "log P < 2.45", "log P >= 2.45"]):
        for scale, ls, lab in [(False, "-", "v☉ fixed"), (True, "--", "v☉,y ∝ R0 (Sgr A* PM fixed)")]:
            q = t[(t["sub"] == sub) & (t["scale"] == scale)]
            ax.errorbar(q["R0"], q["near"], yerr=q["near_e"], color=BLUE_RAMP[5], marker="v", ls=ls, capsize=2, label=f"v_R near, {lab}")
            ax.errorbar(q["R0"], q["far"], yerr=q["far_e"], color=ACCENT, marker="^", ls=ls, capsize=2, label=f"v_R far, {lab}")
            if not scale:
                for _, r in q.iterrows():
                    ax.text(r["R0"], r["far"] + 2.5, f"{r['far'] / r['near']:.2f}", ha="center", fontsize=7, color=INK_2)
        ax.axvline(8.122, color=INK_2, lw=0.6)
        ax.set_xlabel("R0 used in the transformation (kpc)")
        ax.set_title(f"{sub}: v_R m = 2, R 1–4 kpc, |z| < 1\n(numbers: far/near with v☉ fixed)", loc="left", fontsize=10)
    axs[0].set_ylabel(r"$\langle v_R\rangle$ m = 2 amplitude (km/s)")
    axs[0].legend(fontsize=7)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/mira_vR_vphi_near_far_asymmetry_vs_solar_radius_R0")


if __name__ == "__main__":
    main()
