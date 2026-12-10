"""The local v_R - v_phi plane with our best bar + spiral models, as Dillamore et al. (2025) Fig. 4 (density, antisymmetric part), and the
signed asymmetry of every island (user, 2026-12-10: "I wonder what the vR-vphi plane looks like with our best model in the style of
Dillamore et al. 2025's Fig. 4. Can we explain all the islands in DR4?").

Quick version at the Sun (backward integration, Dehnen 2000; the forward test-particle version over Dillamore's volume follows from
the bar + spiral runs): f(v_R, v_phi) at the Sun in the full time-dependent potential, cold Chiba et al. disc DF (sigma_R 40), 3 km/s grid,
2 x 2 sub-samples; same code as the spiral search (spiral_arm_parameter_search_with_adopted_bar: setup, backward_actions, to_f).
Models: adopted bar only (slowing); bar + the m = 2 spirals of solutions #69 (Omega_s 10.13, contrast 0.144, phase 12.1 deg, pitch 14.1 deg)
and #254 (10.57, 0.209, 2.4 deg, 16.4 deg), m = 3 switched off (the mode ablation showed m = 2 alone carries their Sirius/Horn signal).
Data: Gaia DR4 within 300 pc (plot_solar_neighbourhood_resonances_data_vs_test_particles cache: loc_vR, loc_vphi), same grid.
Panels: density (log); antisymmetric part n(v_R) - n(-v_R), positive part (Dillamore's style); signed fractional asymmetry
[n(v_R) - n(-v_R)] / [n(v_R) + n(-v_R)] (red: outward excess; 1-pixel smoothing; masked where the density < 1% of its maximum).
Island scorecard: the sign of the mean fractional asymmetry over the v_R > 0 half in v_phi boxes (each box: data vs model).
Usage: python local_velocity_plane_bar_plus_spiral_vs_dr4.py
Output: figures/local_velocity_plane_gaia_dr4_vs_adopted_bar_and_bar_plus_spiral.png, results/local_velocity_plane_islands_bar_plus_spiral.json
"""
import json

import numpy as np
import agama
from scipy.ndimage import gaussian_filter

import spiral_arm_parameter_search_with_adopted_bar as SS
import spiral_arms_with_final_bar_local_and_disc_vR as S
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
from common import RESULTS_DIR, set_style, savefig, INK

MODELS = [("adopted bar only", [0, 0, 0, 10, 20, 0, 0, 10]),
          ("bar + spiral #69 (m = 2: 10.1 km/s/kpc, arm 12° ahead)", [10.126, 0.144, 12.069, 14.085, 20, 0, 0, 10]),
          ("bar + spiral #254 (m = 2: 10.6 km/s/kpc, arm 2° ahead)", [10.570, 0.209, 2.448, 16.403, 20, 0, 0, 10])]
BOXES = [(150, 190), (190, 215), (215, 235), (240, 265), (265, 285), (285, 310)]
VR, VP = S.VR_G, S.VP_G


def model_f(theta, ctx):
    b, axi = ctx["b"], ctx["axi"]
    pots = [ctx["pot_bar"]]
    for m, th in ((2, theta[0:4]), (3, theta[4:8])):
        if th[1] >= 0.005:
            sp_, _, _ = S.spiral_potential(axi, ctx["H"], b, dict(m=m, Om=th[0], contrast=th[1], phase=th[2], pitch=th[3]), b["Omega"],
                                           sig_scale=b["vc"] ** 2)
            pots.append(sp_)
    pot = agama.Potential(*pots) if len(pots) > 1 else ctx["pot_bar"]
    xs, ys = S.point_xy(b, S.R0, 0.0)
    return SS.to_f(ctx, SS.backward_actions(pot, ctx, [(xs, ys)], VR, VP, 2), 1, len(VR), len(VP), 2)[40][0]


def fasym(n):
    a = n - n[::-1]
    s = n + n[::-1]
    fr = np.where(s > 0, a / np.where(s > 0, s, 1), np.nan)
    return np.where(gaussian_filter(n, 1) > 0.01 * n.max(), gaussian_filter(np.nan_to_num(fr), 1), np.nan)


def main():
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    set_style()
    ctx = SS.setup()
    C = np.load(P.CACHE)
    e = (np.append(VR - 1.5, VR[-1] + 1.5), np.append(VP - 1.5, VP[-1] + 1.5))
    rows = [("Gaia DR4 (300 pc)", np.histogram2d(C["loc_vR"], C["loc_vphi"], bins=e)[0])]
    for lab, th in MODELS:
        rows.append((lab, model_f(np.array(th, float), ctx)))
        print(f"computed: {lab}", flush=True)
    score = {}
    pos = VR > 5
    for lab, n in rows:
        F = fasym(n)
        score[lab] = {f"{lo}-{hi}": float(np.nanmean(F[pos][:, (VP > lo) & (VP < hi)])) for lo, hi in BOXES}
    dlab = rows[0][0]
    # pixel-level: density-weighted fraction of the v_R > 0 half (DR4 density > 5% of max, |A_DR4| > 0.1) where the signs agree
    nd = rows[0][1]
    Fd = fasym(nd)
    msk = pos[:, None] & (gaussian_filter(nd, 1) > 0.05 * nd.max()) & (np.abs(Fd) > 0.1) & np.isfinite(Fd)
    wd = gaussian_filter(nd, 1)
    pix = {}
    for lab, n in rows[1:]:
        Fm = fasym(n)
        ok = msk & np.isfinite(Fm)
        pix[lab] = dict(all=float(np.sum(wd[ok] * (np.sign(Fm[ok]) == np.sign(Fd[ok]))) / np.sum(wd[ok])),
                        inward_islands=float(np.sum((wd * (Fd < 0))[ok] * (Fm[ok] < 0)) / np.sum((wd * (Fd < 0))[ok])),
                        outward_islands=float(np.sum((wd * (Fd > 0))[ok] * (Fm[ok] > 0)) / np.sum((wd * (Fd > 0))[ok])))
    lines = ["pixel-level sign agreement (density-weighted, v_R > 0, |A_DR4| > 0.1): " + "; ".join(
        f"{k.split(' (')[0]}: all {v['all']:.2f}, DR4-inward islands {v['inward_islands']:.2f}, DR4-outward islands {v['outward_islands']:.2f}"
        for k, v in pix.items())]
    for lab, sc in score.items():
        if lab == dlab:
            lines.append("DR4: " + ", ".join(f"v_phi {k}: {v:+.3f}" for k, v in sc.items()))
        else:
            agree = sum(np.sign(sc[k]) == np.sign(score[dlab][k]) for k in sc)
            lines.append(f"{lab}: " + ", ".join(f"{k}: {v:+.3f}" for k, v in sc.items()) + f" | sign agrees in {agree}/{len(sc)} boxes")
    print("\n".join(lines))
    json.dump(dict(boxes=BOXES, mean_fractional_asymmetry_vR_gt_0=score, pixel_sign_agreement=pix), open(RESULTS_DIR / "local_velocity_plane_islands_bar_plus_spiral.json", "w"), indent=1)
    fig, ax = plt.subplots(len(rows), 3, figsize=(16, 4.1 * len(rows) + 1.0), layout="constrained", squeeze=False)
    ext = [VR[0] - 1.5, VR[-1] + 1.5, VP[0] - 1.5, VP[-1] + 1.5]
    ims = [None] * 3
    for i, (lab, n) in enumerate(rows):
        ims[0] = ax[i, 0].imshow(np.ma.masked_less_equal(n / n.max(), 0).T, origin="lower", extent=ext, aspect="auto", cmap="Greys",
                                 norm=LogNorm(3e-3, 1))
        A = np.clip(n - n[::-1], 0, None)
        ims[1] = ax[i, 1].imshow(np.ma.masked_less_equal(A / A.max(), 0).T, origin="lower", extent=ext, aspect="auto", cmap="Greys",
                                 norm=LogNorm(1e-2, 1))
        ims[2] = ax[i, 2].imshow(fasym(n).T, origin="lower", extent=ext, aspect="auto", cmap="RdBu_r", vmin=-0.6, vmax=0.6)
        for a in ax[i]:
            a.set(xlim=(-150, 150), ylim=(100, 350), xlabel=r"$v_R$ [km s$^{-1}$]", ylabel=r"$v_\phi$ [km s$^{-1}$]")
            P.tag(a, lab if i == 0 else lab.split(" (")[0])
        for lo, hi in BOXES:
            ax[i, 2].axhline(lo, color="0.5", lw=0.5, ls=":")
        if i:
            agree = sum(np.sign(score[lab][k]) == np.sign(score[dlab][k]) for k in score[lab])
            ax[i, 2].text(0.98, 0.03, f"boxes: {agree}/{len(BOXES)} signs agree; pixels: {pix[lab]['all']:.0%}", transform=ax[i, 2].transAxes,
                          ha="right", fontsize=10,
                          bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="0.6", lw=0.6))
    for j, (lab, ttl) in enumerate(((r"$f$ / max", "density"), (r"$n(v_R) - n(-v_R)$ / max, positive part", "antisymmetric part (Dillamore et al. Fig. 4 style)"),
                                    (r"$[n(v_R) - n(-v_R)] / [n(v_R) + n(-v_R)]$", "signed asymmetry (red: outward excess); dotted: island boxes"))):
        fig.colorbar(ims[j], ax=ax[:, j], location="bottom", shrink=0.85, aspect=35, pad=0.01, label=lab)
        ax[0, j].set_title(ttl, fontsize=12)
    fig.suptitle(r"Local $v_R$–$v_\phi$ plane at the Sun: Gaia DR4 (300 pc) vs the adopted bar and bar + slow m = 2 spiral (backward integration, "
                 r"cold disc $\sigma_R$ = 40 km s$^{-1}$)", fontsize=13)
    savefig(fig, "local_velocity_plane_gaia_dr4_vs_adopted_bar_and_bar_plus_spiral")


if __name__ == "__main__":
    main()
