"""Analysis of the spiral-arm parameter search with the adopted bar (spiral_arm_parameter_search_with_adopted_bar.py; 642 evaluations,
2026-12-09/10): which spirals make the inward Sirius/Horn v_R excess at the Sun (POSITION and SIGN; user, 2026-12-09), and where would
their arms lie?

Selection: the sign of the local asymmetry in the Sirius/Horn window (v_phi 240-265), A_Sirius/Horn (sigma_R 40 cold disc), against DR4
(-0.287); "DR4-level" solutions have A_Sirius/Horn <= -0.287. (The search's combined score ranked overall profile shape; its best point
keeps Sirius/Horn at -0.01, so it is not used to pick solutions.) For each solution: the trough position (v_phi of the minimum of A in
225-280) against DR4's, Hercules, the profile correlation, the disc median-v_R pattern, and the spiral's resonances in the adopted
model's axisymmetric potential (the m = 2 pattern's ILR / CR / OLR radii and the frequency ratio (Omega_0 - Omega_s) / kappa_0 at the Sun).
Arms (potential minima) of a mode: beta(R) = phase - ln(R / R0) / tan(pitch) + k 360/m (beta from the Sun in the direction of rotation),
drawn between the mode's cut-offs; observed arms: Reid et al. (2019) Table 2 log-periodic fits with kinks,
ln(R / R_kink) = -(beta - beta_kink) tan(psi), psi_< for beta <= beta_kink and psi_> beyond, over their data's beta range (R0 = 8.15 kpc
in their fits). Face-on frame: Galactocentric, Sun at x = -R0, y towards l = 90 deg (rotation clockwise seen from +z), bar near end at
beta = phi_b = 24 deg (half-length 4.3 kpc drawn as indicative only).
Usage: python spiral_arm_parameter_search_analysis.py
Output: figures/spiral_arm_search_adopted_bar_{sirius_horn_solutions_local_asymmetry_and_disc_median_vR,
        sirius_horn_against_spiral_parameters,face_on_arms_of_sirius_horn_solutions_vs_reid2019}.png,
        results/spiral_arm_search_adopted_bar_summary.{json,txt}
"""
import json

import numpy as np
import pandas as pd

import solar_neighbourhood_resonances_test_particles as tp
import spiral_arms_with_final_bar_local_and_disc_vR as S
import spiral_arm_parameter_search_with_adopted_bar as SS
from common import RESULTS_DIR, set_style, savefig, INK, INK_2, ACCENT, BLUE_RAMP

R0 = tp.R0
DR4_SIRIUS = None
REID19 = {"Sct-Cen": (23, 4.91, 14.1, 12.1, (0, 104)), "Sgr-Car": (24, 6.04, 17.1, 1.0, (2, 97)), "Local": (9, 8.26, 11.4, 11.4, (-8, 34)),
          "Perseus": (40, 8.87, 10.3, 8.7, (-23, 115)), "Outer": (18, 12.24, 3.0, 9.4, (-16, 71))}
SOL_COLS = [ACCENT, BLUE_RAMP[5], "#2a9d5c", "#8e44ad"]


def load():
    d = pd.read_csv(SS.OUT / "evals.csv")
    d = d[d.valid.astype(str) == "True"].copy()
    for c in d.columns:
        if c not in ("name", "kind", "spirals", "reason", "valid"):
            d[c] = pd.to_numeric(d[c], errors="coerce")
    arr = {int(i): dict(np.load(SS.OUT / "evals" / f"{int(i):04d}.npz", allow_pickle=True)) for i in d.idx}
    return d, arr


def reid_arm(name, n=400):
    bk, Rk, p1, p2, (b0, b1) = REID19[name]
    beta = np.linspace(b0, b1, n)
    psi = np.where(beta <= bk, p1, p2)
    R = Rk * np.exp(-np.radians(beta - bk) * np.tan(np.radians(psi)))
    return R, beta


def xy(R, beta_deg):
    b = np.radians(beta_deg)
    return -R * np.cos(b), R * np.sin(b)


def model_arms(row, info):
    out = []
    for m, (Om, c, ph, p) in ((2, ("Om2", "c2", "ph2", "p2")), (3, ("Om3", "c3", "ph3", "p3"))):
        if row[c] < 0.005:
            continue
        Rmin, Rmax = info[m]
        R = np.linspace(max(Rmin, 3.0), min(Rmax, 16.0), 300)
        for k in range(m):
            beta = row[ph] - np.degrees(np.log(R / R0) / np.tan(np.radians(row[p]))) + k * 360.0 / m
            out.append((m, row[c], R, beta))
    return out


def main():
    import matplotlib.pyplot as plt
    set_style()
    d, arr = load()
    Ad, dpts = S.local_profile_data(), S.data_points()
    vp = S.VP_G
    win = (vp > 225) & (vp < 280)
    trough_dr4 = float(vp[win][np.nanargmin(Ad[win])])
    A_sir_dr4 = float(np.nanmean(Ad[(vp > 240) & (vp < 265)]))
    A_her_dr4 = float(np.nanmean(Ad[(vp > 140) & (vp < 210)]))
    axi = tp.axi_potential(SS.KEY)
    Rg = np.linspace(2, 20, 3601)
    vc = np.sqrt(-Rg * axi.force(np.column_stack([Rg, 0 * Rg, 0 * Rg]))[:, 0])
    Om = vc / Rg
    kap = np.sqrt(Rg * np.gradient(Om ** 2, Rg) + 4 * Om ** 2)
    Om0, k0 = float(np.interp(R0, Rg, Om)), float(np.interp(R0, Rg, kap))
    bar_cr = S.resonance_radius(axi, tp.fit(SS.KEY)["Omega"], 2, "CR")
    Om_s_ilr_at_sun = Om0 - k0 / 2                                   # m = 2 pattern speed whose ILR sits at R0
    Om_s_min_valid = float(np.interp(R0 - 0.3, Rg, Om - kap / 2))  # Sun 0.3 kpc outside the ILR cut-off (validity rule of the search)
    n_all = len(d)
    sel = d[d.A_sirius_horn_40 <= A_sir_dr4].sort_values("r_local_40", ascending=False)
    rows, info = [], {}
    for _, r in sel.iterrows():
        i = int(r.idx)
        A = arr[i]["prof_40"]
        A25 = arr[i]["prof_25"]
        res = {}
        for m, (o, c) in ((2, ("Om2", "c2")), (3, ("Om3", "c3"))):
            if r[c] >= 0.005:
                res[m] = (max(bar_cr, S.resonance_radius(axi, r[o], m, "ILR")), S.resonance_radius(axi, r[o], m, "OLR"))
        info[i] = res
        rows.append(dict(idx=i, A_sirius_horn_40=float(r.A_sirius_horn_40), A_sirius_horn_25=float(r.A_sirius_horn_25),
                         A_hercules_40=float(r.A_hercules_40), trough_vphi=float(vp[win][np.nanargmin(A[win])]),
                         trough_vphi_25=float(vp[win][np.nanargmin(A25[win])]), r_local=float(r.r_local_40), r_disc=float(r.r_disc_40),
                         rms_disc=float(r.rms_disc_40), sign_agree_disc=float(r.sign_agree_disc_40),
                         m2=dict(Omega_s=float(r.Om2), contrast=float(r.c2), phase=float(r.ph2), pitch=float(r.p2),
                                 ILR=S.resonance_radius(axi, r.Om2, 2, "ILR"), CR=S.resonance_radius(axi, r.Om2, 2, "CR"),
                                 OLR=S.resonance_radius(axi, r.Om2, 2, "OLR"), ratio_at_sun=(Om0 - r.Om2) / k0),
                         m3=dict(Omega_s=float(r.Om3), contrast=float(r.c3), phase=float(r.ph3), pitch=float(r.p3))))
    base = {nm: d[d.name == nm].iloc[0] for nm in SS.BASELINES}
    counts = {f"A_Sirius/Horn < {t}": int((d.A_sirius_horn_40 < t).sum()) for t in (0.0, -0.1, -0.2, A_sir_dr4)}
    summary = dict(n_evaluations=n_all, DR4=dict(A_sirius_horn=A_sir_dr4, A_hercules=A_her_dr4, trough_vphi=trough_dr4), counts=counts,
                   Omega0=Om0, kappa0=k0, bar_CR=bar_cr, m2_pattern_speed_with_ILR_at_R0=Om_s_ilr_at_sun,
                   m2_lowest_valid_pattern_speed=Om_s_min_valid, search_box_m2_Omega_s=[float(SS.LO[0]), float(SS.HI[0])],
                   baselines={nm: dict(A_sirius_horn_40=float(b.A_sirius_horn_40), A_hercules_40=float(b.A_hercules_40),
                                       r_local_40=float(b.r_local_40), r_disc_40=float(b.r_disc_40)) for nm, b in base.items()},
                   solutions=rows)
    json.dump(summary, open(RESULTS_DIR / "spiral_arm_search_adopted_bar_summary.json", "w"), indent=1, default=float)
    lines = [f"{n_all} evaluations; DR4 A_Sirius/Horn {A_sir_dr4:+.3f}, A_Hercules {A_her_dr4:+.3f}, trough at v_phi {trough_dr4:.0f}",
             "counts: " + ", ".join(f"{k}: {v}" for k, v in counts.items()),
             f"Omega_0 {Om0:.2f}, kappa_0 {k0:.2f}; bar CR {bar_cr:.2f} kpc; m = 2 pattern with ILR at R0: {Om_s_ilr_at_sun:.2f}; lowest valid "
             f"(Sun 0.3 kpc outside the ILR): {Om_s_min_valid:.2f}; search box m = 2 Omega_s {SS.LO[0]:.0f}-{SS.HI[0]:.0f}"]
    for nm, b in base.items():
        lines.append(f"baseline {nm}: A_Sirius/Horn {b.A_sirius_horn_40:+.3f}, A_Hercules {b.A_hercules_40:+.3f}, r_local {b.r_local_40:+.2f}, "
                     f"r_disc {b.r_disc_40:+.2f}")
    for r in rows:
        m2 = r["m2"]
        lines.append(f"solution {r['idx']}: A_Sirius/Horn {r['A_sirius_horn_40']:+.3f} (sigma_R 25: {r['A_sirius_horn_25']:+.3f}), trough at "
                     f"{r['trough_vphi']:.0f} (DR4 {trough_dr4:.0f}), A_Hercules {r['A_hercules_40']:+.3f}, r_local {r['r_local']:+.2f}, r_disc "
                     f"{r['r_disc']:+.2f} (rms {r['rms_disc']:.1f}); m = 2: Omega_s {m2['Omega_s']:.2f}, contrast {m2['contrast']:.3f}, phase "
                     f"{m2['phase']:.1f}, pitch {m2['pitch']:.1f}, ILR {m2['ILR']:.2f} / CR {m2['CR']:.2f} / OLR {m2['OLR']:.2f} kpc, "
                     f"(Omega_0 - Omega_s)/kappa_0 {m2['ratio_at_sun']:.3f}; m = 3: Omega_s {r['m3']['Omega_s']:.2f}, contrast {r['m3']['contrast']:.3f}, "
                     f"phase {r['m3']['phase']:.1f}, pitch {r['m3']['pitch']:.1f}")
    with open(RESULTS_DIR / "spiral_arm_search_adopted_bar_summary.txt", "w") as fo:
        fo.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    best = [r["idx"] for r in rows[:4]]
    labs = {i: f"#{i}: m=2 {d.set_index('idx').loc[i, 'Om2']:.1f} km/s/kpc, phase {d.set_index('idx').loc[i, 'ph2']:.0f}°, pitch "
               f"{d.set_index('idx').loc[i, 'p2']:.0f}°, contrast {d.set_index('idx').loc[i, 'c2']:.2f}" for i in best}
    i_bar, i_kh = int(base["bar only"].idx), int(base["Khalil fiducial m=2 + m=3"].idx)

    # ---- (1) local asymmetry profiles + disc median v_R ----
    fig = plt.figure(figsize=(20, 11), layout="constrained")
    gs = fig.add_gridspec(2, 4)
    a0 = fig.add_subplot(gs[0, :3])
    a0.plot(vp, Ad, color=INK, lw=2.8, label=f"Gaia DR4 (300 pc): Sirius/Horn {A_sir_dr4:+.2f}, trough at {trough_dr4:.0f}")
    a0.plot(vp, arr[i_bar]["prof_40"], color="0.55", lw=1.8, ls="--", label=f"adopted bar only: Sirius/Horn {base['bar only'].A_sirius_horn_40:+.2f}")
    a0.plot(vp, arr[i_kh]["prof_40"], color="0.55", lw=1.8, ls=":",
            label=f"bar + Khalil et al. fiducial spirals: {base['Khalil fiducial m=2 + m=3'].A_sirius_horn_40:+.2f}")
    for i, col in zip(best, SOL_COLS):
        r = next(x for x in rows if x["idx"] == i)
        a0.plot(vp, arr[i]["prof_40"], color=col, lw=2.0, label=f"bar + spirals {labs[i]}: Sirius/Horn {r['A_sirius_horn_40']:+.2f}, trough {r['trough_vphi']:.0f}")
    a0.axhline(0, color=INK_2, lw=0.8)
    a0.axvspan(140, 210, color=ACCENT, alpha=0.07, lw=0)
    a0.axvspan(240, 265, color=BLUE_RAMP[4], alpha=0.12, lw=0)
    a0.set(xlabel=r"$v_\phi$ [km s$^{-1}$]", ylabel=r"$[n(v_R>0) - n(v_R<0)] / n$", xlim=(100, 340), ylim=(-0.75, 0.75),
           title=r"local $v_R$ asymmetry at the Sun, cold disc $\sigma_R$ = 40 km s$^{-1}$ (shaded: Hercules, Sirius/Horn)")
    a0.legend(fontsize=9.5, loc="lower left")
    a1 = fig.add_subplot(gs[0, 3])
    for i, col in zip(best, SOL_COLS):
        a1.plot(dpts.median_vR.values, arr[i]["med_40"], "o", color=col, ms=5)
    a1.plot(dpts.median_vR.values, arr[i_bar]["med_40"], "s", color="0.55", ms=4, mfc="none", label="bar only")
    lim = 1.08 * max(np.nanmax(np.abs(np.concatenate([arr[i]["med_40"] for i in best + [i_bar]]))), np.nanmax(np.abs(dpts.median_vR.values)))
    a1.plot([-lim, lim], [-lim, lim], color=INK_2, lw=0.8)
    a1.set(xlim=(-lim, lim), ylim=(-lim, lim), xlabel=r"DR4 median $v_R$ [km s$^{-1}$]", ylabel=r"model median $v_R$ [km s$^{-1}$]",
           title="30 disc points (R 6–11 kpc, ±20°)")
    a1.legend(fontsize=9.5, loc="upper left")
    pts = np.array(S.POINTS)
    axs = []
    for j, (nm, v) in enumerate([("Gaia DR4", dpts.median_vR.values), ("adopted bar only", arr[i_bar]["med_40"])] +
                                [(f"#{best[k]}", arr[best[k]]["med_40"]) for k in range(2)]):
        a = fig.add_subplot(gs[1, j])
        axs.append(a)
        sc = a.scatter(pts[:, 1], pts[:, 0], c=v, cmap="RdBu_r", vmin=-12, vmax=12, s=520, marker="s")
        ttl = nm if j < 2 else f"{nm}: r = {next(x for x in rows if x['idx'] == best[j - 2])['r_disc']:+.2f}"
        a.set(xlabel=r"$\phi - \phi_\odot$ [deg]", ylabel="R [kpc]", xlim=(-25, 25), ylim=(5.4, 11.6), title=f"median $v_R$: {ttl}")
    fig.colorbar(sc, ax=axs, location="right", shrink=0.9, label=r"median $v_R$ [km s$^{-1}$]")
    fig.suptitle(f"Spiral arms with the adopted bar ($\\Omega_b$ 32.91): the {len(rows)} of {n_all} searched spirals that reach DR4's inward "
                 "Sirius/Horn excess", fontsize=14)
    savefig(fig, "spiral_arm_search_adopted_bar_sirius_horn_solutions_local_asymmetry_and_disc_median_vR")
    plt.close(fig)

    # ---- (2) Sirius/Horn against each spiral parameter ----
    fig, ax = plt.subplots(2, 4, figsize=(20, 9), layout="constrained", sharey=True)
    nice = {"Om2": r"m = 2 $\Omega_s$ [km s$^{-1}$ kpc$^{-1}$]", "c2": "m = 2 density contrast", "ph2": "m = 2 arm phase at $R_0$ [deg]",
            "p2": "m = 2 pitch [deg]", "Om3": r"m = 3 $\Omega_s$ [km s$^{-1}$ kpc$^{-1}$]", "c3": "m = 3 density contrast",
            "ph3": "m = 3 arm phase at $R_0$ [deg]", "p3": "m = 3 pitch [deg]"}
    for a, c in zip(ax.ravel(), SS.NAMES):
        sc = a.scatter(d[c], d.A_sirius_horn_40, c=d.r_local_40, cmap="viridis", vmin=0, vmax=0.9, s=14)
        for i, col in zip(best, SOL_COLS):
            rr = d.set_index("idx").loc[i]
            a.plot(rr[c], rr.A_sirius_horn_40, "o", ms=11, mfc="none", mec=col, mew=2.2)
        a.axhline(A_sir_dr4, color=INK, lw=1.6, ls="--")
        a.axhline(0, color=INK_2, lw=0.8)
        a.set(xlabel=nice[c])
        if c == "Om2":
            a.axvspan(Om_s_min_valid, SS.LO[0], color="0.6", alpha=0.25, lw=0)
            a.set_xlim(Om_s_min_valid - 1, SS.HI[0] + 1)
    for a in ax[:, 0]:
        a.set_ylabel(r"$A_{\rm Sirius/Horn}$ ($v_\phi$ 240–265)")
    fig.colorbar(sc, ax=ax, location="right", shrink=0.8, label="correlation of the local profile with DR4")
    fig.suptitle(f"What spiral makes Sirius/Horn inward? {n_all} spiral models with the adopted bar; circles: the DR4-level solutions; dashed: DR4 "
                 f"({A_sir_dr4:+.2f});\ngrey band (first panel): m = 2 pattern speeds that are valid but were not searched ({Om_s_min_valid:.1f}–{SS.LO[0]:.0f})",
                 fontsize=14)
    savefig(fig, "spiral_arm_search_adopted_bar_sirius_horn_against_spiral_parameters")
    plt.close(fig)

    # ---- (3) face-on arms vs Reid et al. (2019) ----
    fig, ax = plt.subplots(1, len(best), figsize=(5.4 * len(best), 6.0), layout="constrained", squeeze=False)
    for a, i, col in zip(ax[0], best, SOL_COLS):
        rr = d.set_index("idx").loc[i]
        for nm in REID19:
            R, b = reid_arm(nm)
            x, y = xy(R, b)
            a.plot(x, y, "-", color="0.65", lw=5, alpha=0.6, solid_capstyle="round")
            a.text(x[len(x) // 2], y[len(y) // 2], nm, fontsize=9, color="0.35", ha="center", va="center")
        for m, c, R, b in model_arms(rr, info[i]):
            x, y = xy(R, b)
            a.plot(x, y, "-" if m == 2 else "--", color=col, lw=2.2 if m == 2 else 1.4, alpha=1.0 if m == 2 else 0.7)
        L = 4.3
        bx, by = xy(np.array([L, L]), np.array([tp.fit(SS.KEY)["phi_b"], tp.fit(SS.KEY)["phi_b"] + 180.0]))
        a.plot(bx, by, "-", color=INK, lw=4)
        a.plot(-R0, 0, "*", color="#e8b000", ms=16, mec=INK, mew=0.8)
        a.plot(0, 0, "+", color=INK, ms=10)
        a.set(xlim=(-14, 14), ylim=(-14, 14), aspect="equal", xlabel="x [kpc] (Sun at x = −R$_0$)", ylabel="y [kpc] (towards l = 90°)")
        a.set_title(f"#{i}: m=2 {rr.Om2:.1f}, phase {rr.ph2:.0f}°, pitch {rr.p2:.0f}°, contrast {rr.c2:.2f}\n"
                    f"m=3 (dashed) {rr.Om3:.1f}, contrast {rr.c3:.2f}", fontsize=11)
    fig.suptitle("Potential minima of the Sirius/Horn spiral solutions (coloured; between their cut-offs) vs the arms of Reid et al. (2019) "
                 "(grey; their data range); black: the bar (indicative length)", fontsize=13)
    savefig(fig, "spiral_arm_search_adopted_bar_face_on_arms_of_sirius_horn_solutions_vs_reid2019")


if __name__ == "__main__":
    main()
