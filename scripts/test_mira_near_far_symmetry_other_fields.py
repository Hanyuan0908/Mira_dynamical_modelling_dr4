"""Is the near/far asymmetry of the Mira kinematics confined to v_R? (User, 2026-12-03: visually the asymmetry is only in the v_R
field; the other kinematic fields look good.)

Data: the final catalogue (data/gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv, in_galactic_6d_sample),
|z| < 1 kpc, R 1-4 kpc; near side x < 0, far side x > 0; all periods, log P < 2.45 and log P >= 2.45.
  v_R    m = 2 amplitude and phase of the maximum (fit to 1, cos 2phi, sin 2phi, cos 4phi, sin 4phi), as before.
  v_phi  the same fit to v_phi - <v_phi>_{m=0}(R) (m = 0 from an m = 0, 2, 4 fit per 0.5 kpc ring using both sides, as in the maps).
  sigma_R, sigma_phi  robust dispersions (1.4826 MAD) per 1 kpc ring, per side, and the far/near ratio.
  v_z    median per side.
Errors: 200 bootstraps. Figure: figures/gaia_dr4_lpv/mira_near_far_symmetry_vR_vphi_dispersions_by_period.png
Run: python scripts/test_mira_near_far_symmetry_other_fields.py
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import DATA_DIR, ACCENT, INK_2, BLUE_RAMP, set_style, savefig
from dr4_mira_6d_and_kinematic_maps_mira_lc_vlos import vphi_m0

RNG = np.random.default_rng(53)


def robust_sd(x):
    x = np.asarray(x, float)
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def m2fit(phi, v):
    X = np.column_stack([np.ones_like(phi), np.cos(2 * phi), np.sin(2 * phi), np.cos(4 * phi), np.sin(4 * phi)])
    a = np.linalg.lstsq(X, v, rcond=None)[0]
    return np.hypot(a[1], a[2]), (0.5 * np.degrees(np.arctan2(a[2], a[1])) + 90) % 180 - 90     # amplitude, angle of the maximum


def boot(df, col, nb=200):
    phi, v = df["phi"].to_numpy(), df[col].to_numpy()
    amp, ang = m2fit(phi, v)
    bs = []
    for _ in range(nb):
        i = RNG.integers(0, len(v), len(v))
        bs.append(m2fit(phi[i], v[i]))
    bs = np.array(bs)
    return amp, np.std(bs[:, 0]), ang, np.std((bs[:, 1] - ang + 90) % 180 - 90)


def main():
    f = pd.read_csv(DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv", low_memory=False)
    s = f[f["in_galactic_6d_sample"] & (f["z"].abs() < 1)].copy()
    a0, _ = vphi_m0(s)
    s["dvphi"] = s["vphi"] - a0
    s = s[(s["R"] > 1) & (s["R"] < 4) & np.isfinite(s["dvphi"])]
    print(f"R 1-4 kpc, |z| < 1 kpc: {len(s):,} Miras (near {int((s['x'] < 0).sum()):,}, far {int((s['x'] > 0).sum()):,})")
    res = {}
    for sub, msk in [("all periods", np.ones(len(s), bool)), ("log P < 2.45", (s["logp"] < 2.45).to_numpy()), ("log P >= 2.45", (s["logp"] >= 2.45).to_numpy())]:
        g = s[msk]
        out = {}
        print(f"\n=== {sub} (N {len(g):,})")
        for col, lab in [("vR", "v_R"), ("dvphi", "v_phi - <v_phi>_m=0")]:
            r = {side: boot(g[(g["x"] < 0) if side == "near" else (g["x"] > 0)], col) for side in ["near", "far"]}
            out[col] = r
            print(f"  {lab} m = 2: near {r['near'][0]:.1f} +- {r['near'][1]:.1f} (max at {r['near'][2]:+.0f} deg); far {r['far'][0]:.1f} +- {r['far'][1]:.1f} "
                  f"(max at {r['far'][2]:+.0f} deg); far/near {r['far'][0] / r['near'][0]:.2f}")
        rings = []
        for lo, hi in [(1, 2), (2, 3), (3, 4)]:
            row = [lo, hi]
            for col in ["vR", "vphi"]:
                for side in ["near", "far"]:
                    q = g[(g["R"] >= lo) & (g["R"] < hi) & ((g["x"] < 0) if side == "near" else (g["x"] > 0))][col].to_numpy()
                    bs = [robust_sd(q[RNG.integers(0, len(q), len(q))]) for _ in range(100)]
                    row += [robust_sd(q), np.std(bs), len(q)]
            rings.append(row)
            print(f"  R {lo}-{hi}: sigma_R near {row[2]:.1f} +- {row[3]:.1f} / far {row[5]:.1f} +- {row[6]:.1f} (far/near {row[5] / row[2]:.2f}); "
                  f"sigma_phi near {row[8]:.1f} +- {row[9]:.1f} / far {row[11]:.1f} +- {row[12]:.1f} (far/near {row[11] / row[8]:.2f}); N near {row[4]}, far {row[7]}")
        out["rings"] = rings
        vz = {side: g[(g["x"] < 0) if side == "near" else (g["x"] > 0)]["vz"] for side in ["near", "far"]}
        print(f"  median v_z: near {np.median(vz['near']):+.1f} +- {1.2533 * robust_sd(vz['near']) / np.sqrt(len(vz['near'])):.1f}; far "
              f"{np.median(vz['far']):+.1f} +- {1.2533 * robust_sd(vz['far']) / np.sqrt(len(vz['far'])):.1f} km/s")
        res[sub] = out

    set_style()
    fig, axs = plt.subplots(1, 3, figsize=(19, 5.8))
    subs = list(res)
    ax = axs[0]
    for k, (col, lab, mk) in enumerate([("vR", r"$v_R$", "o"), ("dvphi", r"$v_\phi - \langle v_\phi\rangle_{m=0}$", "s")]):
        for j, sub in enumerate(subs):
            r = res[sub][col]
            xx = j + 0.2 * (k - 0.5)
            ax.errorbar([xx - 0.04], [r["near"][0]], yerr=[r["near"][1]], color=BLUE_RAMP[5], marker=mk, ms=7, capsize=2, ls="none",
                        label=f"{lab}, near" if j == 0 else None)
            ax.errorbar([xx + 0.04], [r["far"][0]], yerr=[r["far"][1]], color=ACCENT, marker=mk, ms=7, capsize=2, ls="none", mfc="white",
                        label=f"{lab}, far" if j == 0 else None)
            ax.text(xx, max(r["near"][0], r["far"][0]) + 2.5, f"{r['far'][0] / r['near'][0]:.2f}", ha="center", fontsize=8, color=INK_2)
    ax.set_xticks(range(3))
    ax.set_xticklabels(subs)
    ax.set_ylabel("m = 2 amplitude, R 1–4 kpc, |z| < 1 kpc (km/s)")
    ax.set_title("(a) m = 2 of v_R (circles) and v_φ residual (squares);\nnumbers: far/near", loc="left")
    ax.legend(fontsize=7, ncol=2)
    for ax, (ci, lab) in zip(axs[1:], [(2, r"$\sigma_R$"), (8, r"$\sigma_\phi$")]):
        for j, (sub, col) in enumerate(zip(subs, ["k", BLUE_RAMP[3], ACCENT])):
            rr = np.array(res[sub]["rings"], float)
            ax.errorbar(0.5 * (rr[:, 0] + rr[:, 1]) + 0.04 * (j - 1), rr[:, ci + 3] / rr[:, ci], yerr=np.hypot(rr[:, ci + 4] / rr[:, ci], rr[:, ci + 1] * rr[:, ci + 3] / rr[:, ci] ** 2),
                        color=col, marker="o", capsize=2, label=sub)
        ax.axhline(1, color=INK_2, lw=0.6)
        ax.set_xlabel("R ring centre (kpc)")
        ax.set_ylabel(f"far / near {lab}")
        ax.set_title(f"({'b' if ci == 2 else 'c'}) far/near ratio of {lab} (robust), |z| < 1 kpc", loc="left")
        ax.legend(fontsize=8)
    fig.tight_layout()
    savefig(fig, "gaia_dr4_lpv/mira_near_far_symmetry_vR_vphi_dispersions_by_period")


if __name__ == "__main__":
    main()
