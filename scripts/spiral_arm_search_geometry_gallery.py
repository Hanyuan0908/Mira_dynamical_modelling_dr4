"""Face-on gallery of the spiral geometries in the spiral search (user, 2026-12-10: "Can you make a plot that shows some example of spiral
arms in your parameter grid? I want to see is that coincidentally agree with the local arm so well, or by design").

Set-up being illustrated (spiral_arm_parameter_search_with_adopted_bar.py): each mode is a RIGID log-spiral (Cox & Gomez / Khalil et al.
2024 form) rotating at a CONSTANT pattern speed Omega_s, switched on one spiral rotation (2 pi / Omega_s) before today (smooth growth over
the first half, constant over the second), independent of the adopted (slowing) bar. Its arms (potential minima) cross R0 at the azimuth
'phase' ahead of the Sun (direction of rotation), sampled UNIFORMLY (Sobol) over 0-180 deg (m = 2) and 0-120 deg (m = 3): no arm data
were used. Arms are drawn between the mode's cut-offs (max(bar CR, spiral ILR) to the spiral OLR).
(1) 18 searched models with a slow, non-weak m = 2 mode (Omega_s < 13, contrast > 0.1; the regime where Sirius/Horn responds strongly),
    one per 10 deg of m = 2 phase; arm colour = sign of A_Sirius/Horn (orange inward < -0.1, blue outward > +0.1, grey otherwise).
(2) The qualitative Sirius/Horn solutions (A < -0.1; 11 models), both modes, with the mode-ablation result
    (spiral_arm_search_mode_ablation.py) in the title when available; last panel: A_Sirius/Horn against the m = 2 arm phase for all 642
    models, with Reid et al.'s Local arm crossing (11.8 deg).
Usage: python spiral_arm_search_geometry_gallery.py
Output: figures/spiral_arm_search_examples_of_searched_spiral_geometries_face_on.png,
        figures/spiral_arm_search_face_on_arms_of_qualitative_sirius_horn_solutions.png
"""
import json

import numpy as np
import pandas as pd

import solar_neighbourhood_resonances_test_particles as tp
import spiral_arms_with_final_bar_local_and_disc_vR as S
import spiral_arm_parameter_search_with_adopted_bar as SS
import spiral_arm_parameter_search_analysis as AN
from common import RESULTS_DIR, set_style, savefig, INK, ACCENT, BLUE_RAMP

R0 = tp.R0
IN_COL, OUT_COL, NEU_COL = ACCENT, BLUE_RAMP[5], "0.45"
LOCAL_BETA_AT_R0 = 9.0 - np.degrees(np.log(R0 / 8.26) / np.tan(np.radians(11.4)))   # Reid et al. (2019) Local arm at R0


def cutoffs(axi, row, bar_cr):
    out = {}
    for m, (o, c) in ((2, ("Om2", "c2")), (3, ("Om3", "c3"))):
        if row[c] >= 0.005:
            out[m] = (max(bar_cr, S.resonance_radius(axi, row[o], m, "ILR")), S.resonance_radius(axi, row[o], m, "OLR"))
    return out


def draw(a, row, info, col, show_m3=True, label=True):
    for nm in AN.REID19:
        R, b = AN.reid_arm(nm)
        x, y = AN.xy(R, b)
        a.plot(x, y, "-", color="0.75", lw=4.5, alpha=0.7, solid_capstyle="round", zorder=1)
        if label and nm == "Local":
            a.text(x[-1] + 0.4, y[-1] + 0.4, "Local", fontsize=9, color="0.4")
    for m, c, R, b in AN.model_arms(row, info):
        if m == 3 and not show_m3:
            continue
        x, y = AN.xy(R, b)
        a.plot(x, y, "-" if m == 2 else "--", color=col, lw=2.0 if m == 2 else 1.3, alpha=1.0 if m == 2 else 0.75, zorder=2)
    phb = tp.fit(SS.KEY)["phi_b"]
    bx, by = AN.xy(np.array([4.3, 4.3]), np.array([phb, phb + 180.0]))
    a.plot(bx, by, "-", color=INK, lw=3.5, zorder=3)
    a.plot(-R0, 0, "*", color="#e8b000", ms=13, mec=INK, mew=0.7, zorder=4)
    a.set(xlim=(-14, 14), ylim=(-14, 14), aspect="equal", xticks=[-10, 0, 10], yticks=[-10, 0, 10])


def main():
    import matplotlib.pyplot as plt
    set_style()
    d, _ = AN.load()
    axi = tp.axi_potential(SS.KEY)
    bar_cr = S.resonance_radius(axi, tp.fit(SS.KEY)["Omega"], 2, "CR")
    colour = lambda A: IN_COL if A < -0.1 else (OUT_COL if A > 0.1 else NEU_COL)

    # ---- (1) gallery of slow m = 2 geometries across phase ----
    slow = d[(d.Om2 < 13) & (d.c2 > 0.1)].copy()
    pick = []
    for lo in range(0, 180, 10):
        s = slow[(slow.ph2 >= lo) & (slow.ph2 < lo + 10)]
        if len(s):
            pick.append(s.iloc[np.argmin(np.abs(s.ph2.values - (lo + 5)))])
    fig, ax = plt.subplots(3, 6, figsize=(24, 13.2), layout="constrained")
    for a, r in zip(ax.ravel(), pick):
        draw(a, r, cutoffs(axi, r, bar_cr), colour(r.A_sirius_horn_40), label=False)
        a.set_title(f"#{int(r.idx)}: phase {r.ph2:.0f}°, pitch {r.p2:.0f}°, $\\Omega_s$ {r.Om2:.1f}\n"
                    f"$A_{{\\rm Sirius/Horn}}$ = {r.A_sirius_horn_40:+.2f}", fontsize=11, color=colour(r.A_sirius_horn_40))
    for a in ax.ravel()[len(pick):]:
        a.set_axis_off()
    for a in ax[-1]:
        a.set_xlabel("x [kpc]")
    for a in ax[:, 0]:
        a.set_ylabel("y [kpc]")
    fig.suptitle(f"Examples from the spiral search: {len(pick)} of the {len(slow)} models with a slow, non-weak m = 2 mode ($\\Omega_s$ < 13, "
                 "contrast > 0.1), one per 10° of arm phase (sampled uniformly 0–180°, where 180° ≡ 0° for two arms; no arm data used).\n"
                 "Solid: m = 2 arms, dashed: m = 3 arms (potential minima, between their cut-offs); orange: Sirius/Horn inward (< −0.1), "
                 "blue: outward (> +0.1), grey: neither; thick grey: Reid et al. (2019) arms; star: Sun; black: bar", fontsize=14)
    savefig(fig, "spiral_arm_search_examples_of_searched_spiral_geometries_face_on")
    plt.close(fig)
    print(f"gallery: {len(pick)} models; slow non-weak m = 2: {len(slow)}; A < -0.1 among them: {(slow.A_sirius_horn_40 < -0.1).sum()}; "
          f"Local arm crosses R0 at beta = {LOCAL_BETA_AT_R0:.1f} deg", flush=True)

    # ---- (2) all qualitative solutions ----
    abl_p = RESULTS_DIR / "spiral_arm_search_mode_ablation.json"
    abl = {r["idx"]: r for r in json.load(open(abl_p))} if abl_p.exists() else {}
    sol = d[d.A_sirius_horn_40 < -0.1].sort_values("A_sirius_horn_40")
    n = len(sol) + 1
    ncol = 4
    nrow = int(np.ceil(n / ncol))
    fig, ax = plt.subplots(nrow, ncol, figsize=(20, 5.3 * nrow), layout="constrained", squeeze=False)
    axf = ax.ravel()
    for a in axf[n:]:
        a.set_axis_off()
    for a, (_, r) in zip(axf, sol.iterrows()):
        draw(a, r, cutoffs(axi, r, bar_cr), IN_COL)
        t = (f"#{int(r.idx)}: A = {r.A_sirius_horn_40:+.2f}; m=2 {r.Om2:.1f}, c {r.c2:.2f}, ph {r.ph2:.0f}°;\n"
             f"m=3 {r.Om3:.1f}, c {r.c3:.2f}, ph {r.ph3:.0f}°")
        ab = abl.get(int(r.idx))
        if ab:
            g = lambda k: f"{ab[k]['A_sirius_horn_40']:+.2f}" if ab[k].get("valid") else "invalid"
            t += f"\nm=2 alone {g('m2_only')}, m=3 alone {g('m3_only')}"
        a.set_title(t, fontsize=10.5)
    a = axf[len(sol)]
    wrap = lambda ph: (ph + 90.0) % 180.0 - 90.0                      # m = 2 arms repeat every 180 deg: 179 deg = an arm 1 deg behind the Sun
    sc = a.scatter(wrap(d.ph2), d.A_sirius_horn_40, c=d.Om2, cmap="viridis", vmin=10, vmax=35, s=12)
    a.plot(wrap(sol.ph2), sol.A_sirius_horn_40, "o", ms=10, mfc="none", mec=IN_COL, mew=2)
    a.axvline(LOCAL_BETA_AT_R0, color="0.4", lw=1.5, ls="--")
    a.text(LOCAL_BETA_AT_R0 + 2, 0.62, "Local arm\nat $R_0$", fontsize=10, color="0.3", va="top")
    a.axhline(-0.1, color=IN_COL, lw=1.0, ls=":")
    a.axhline(0, color="0.5", lw=0.8)
    a.set(xlabel="m = 2 arm nearest the Sun at $R_0$ [deg ahead]", ylabel=r"$A_{\rm Sirius/Horn}$", xlim=(-90, 90),
          title="all 642 models (colour: m = 2 $\\Omega_s$); circles: the solutions")
    fig.colorbar(sc, ax=a, label=r"m = 2 $\Omega_s$ [km s$^{-1}$ kpc$^{-1}$]")
    fig.suptitle(f"The {len(sol)} models with a qualitatively inward Sirius/Horn ($A$ < −0.1; DR4 −0.29): solid m = 2, dashed m = 3 arms; "
                 "grey: Reid et al. (2019) arms", fontsize=14)
    savefig(fig, "spiral_arm_search_face_on_arms_of_qualitative_sirius_horn_solutions")


if __name__ == "__main__":
    main()
