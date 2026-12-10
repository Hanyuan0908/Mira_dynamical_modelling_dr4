"""Dillamore et al. (2025) Fig. 4 layout in their 1 kpc volume, with each MODEL's asymmetric islands drawn as contours ON the Gaia DR4 panels
(user, 2026-12-10: "make a 1 kpc version, and overlay the contour of the model to the data like in Figure 4 in Dillamore+2025").

Volume and binning as Dillamore et al. (and plot_solar_neighbourhood_resonances_data_vs_test_particles): |R - R0| < 1 kpc,
|phi - phi_sun| < 15 deg, |z| < 2 kpc; (v_R, L_z / R0) in 10 km/s bins; DR4 parallax/error > 10, zero-point corrected, standard frame.
Data panels: the antisymmetric part n(v_R) - n(-v_R) (positive part, i.e. where there is an excess), and pixels with one-sided binomial
p < 0.01 (their test).
Models: forward test particles of the adopted bar (slowing), and of the bar + the m = 2 spirals of solutions #69 / #254 when their runs
exist (solar_neighbourhood_resonances_test_particles.py; windowed stacking for the spiral runs). Each model is SCATTERED by the DR4
volume's median fractional distance error vs distance (model_distance_error_scatter, sample 'dillamore', median 1.5%) and cut at
parallax/error > 10 BEFORE the volume selection (user rule, 2026-12-10).
Model islands: where the model's fractional asymmetry (n(v_R) - n(-v_R)) / (n(v_R) + n(-v_R)) (1-pixel-smoothed counts) exceeds +0.1, with
density > 1% of the population's maximum; drawn separately for the cold disc (orange) and the hot disc + halo (blue), since their
relative weight in the model is arbitrary. Third column: the model's own antisymmetric part (all populations).
Score: coverage = fraction of DR4's significant-excess pixels (p < 0.01) inside a model island; purity = fraction of the model-island
pixels (where DR4 has stars) that are DR4-significant.
Usage: python dillamore_fig4_volume_data_with_model_contours.py
Output: figures/dillamore_fig4_volume_gaia_dr4_with_model_island_contours.png, results/dillamore_fig4_volume_model_island_overlap.json
"""
import json

import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.stats import binom

import solar_neighbourhood_resonances_test_particles as tp
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
import model_distance_error_scatter as MS
from common import RESULTS_DIR, set_style, savefig, ACCENT, BLUE_RAMP

R0 = tp.R0
VB = P.VB_D
RUNS = [("adopted bar only (slowing)", "hunter24_vcfit_slowing.npz"),
        ("bar + spiral #69 (m = 2, 10.1 km/s/kpc)", "hunter24_vcfit_slowing_spiral69_m2.npz"),
        ("bar + spiral #254 (m = 2, 10.6 km/s/kpc)", "hunter24_vcfit_slowing_spiral254_m2.npz")]
GROUPS = [("cold disc", lambda pop: pop == 0, ACCENT), ("hot disc + halo", lambda pop: pop >= 1, BLUE_RAMP[5])]
LEVEL = 0.1


def model_hist(fn):
    sim = np.load(tp.OUT / fn)
    rw, pop = sim["rows"], sim["pop"]
    pre = (np.abs(rw[:, 0] - R0) < 1.5) & (np.abs(rw[:, 1]) < 20) & (np.abs(rw[:, 2]) < 2.5)        # superset before scattering
    sc, keep = MS.scatter_rows(rw[pre], "dillamore")
    sc, pp = sc[keep], pop[pre][keep]
    m = (np.abs(sc[:, 0] - R0) < 1) & (np.abs(sc[:, 1]) < 15) & (np.abs(sc[:, 2]) < 2)
    sc, pp = sc[m], pp[m]
    H = {g: np.histogram2d(sc[f(pp), 3], sc[f(pp), 0] * sc[f(pp), 4] / R0, bins=VB)[0] for g, f, _ in GROUPS}
    H["all"] = np.histogram2d(sc[:, 3], sc[:, 0] * sc[:, 4] / R0, bins=VB)[0]
    return H, int(m.sum())


def island_mask(n):
    s = gaussian_filter(n, 1.0)
    fr = np.where(s + s[::-1] > 0, (s - s[::-1]) / np.maximum(s + s[::-1], 1e-12), 0.0)
    return (fr > LEVEL) & (s > 0.01 * s.max()), fr


def main():
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    from matplotlib.lines import Line2D
    set_style()
    C = np.load(P.CACHE)
    nd = C["dill_n"]
    Ad = np.clip(nd - nd[::-1, :], 0, None)
    p = binom.sf(nd - 1, nd + nd[::-1, :], 0.5)
    sig = (p < 0.01) & (nd + nd[::-1, :] > 0)
    have = nd + nd[::-1, :] > 0
    runs = [(lab, fn) for lab, fn in RUNS if (tp.OUT / fn).exists()]
    print("runs available:", [fn for _, fn in runs], flush=True)
    res = dict(DR4_significant_pixels=int(sig.sum()), level=LEVEL, models={})
    ext = [VB[0][0], VB[0][-1], VB[1][0], VB[1][-1]]
    vc = 0.5 * (VB[0][1:] + VB[0][:-1])
    lc = 0.5 * (VB[1][1:] + VB[1][:-1])
    fig, ax = plt.subplots(len(runs), 3, figsize=(17, 4.9 * len(runs) + 1.2), layout="constrained", squeeze=False)
    ims = [None] * 3
    for i, (lab, fn) in enumerate(runs):
        H, n_in = model_hist(fn)
        masks = {g: island_mask(H[g])[0] for g, _, _ in GROUPS}
        union = masks[GROUPS[0][0]] | masks[GROUPS[1][0]]
        r = dict(n_in_volume=n_in, coverage=float((sig & union).sum() / sig.sum()), purity=float((sig & union).sum() / max((union & have).sum(), 1)))
        for g, _, _ in GROUPS:
            r[f"coverage_{g}"] = float((sig & masks[g]).sum() / sig.sum())
        # coverage of DR4's significant excess at v_R < 0 (inward islands) and v_R > 0 separately
        neg = vc[:, None] < 0
        r["coverage_inward"] = float((sig & union & neg).sum() / max((sig & neg).sum(), 1))
        r["coverage_outward"] = float((sig & union & ~neg).sum() / max((sig & ~neg).sum(), 1))
        res["models"][lab] = r
        print(f"{lab}: {n_in:,} particles in the volume (scattered); DR4 significant-excess pixels inside model islands: {r['coverage']:.2f} "
              f"(inward v_R < 0: {r['coverage_inward']:.2f}, outward: {r['coverage_outward']:.2f}; cold-disc islands {r['coverage_cold disc']:.2f}, "
              f"hot + halo {r['coverage_hot disc + halo']:.2f}); purity {r['purity']:.2f}", flush=True)
        ims[0] = ax[i, 0].imshow(np.ma.masked_equal(Ad / Ad.max(), 0).T, origin="lower", extent=ext, aspect="auto", cmap="Greys", norm=LogNorm(1e-3, 1))
        ims[1] = ax[i, 1].imshow(np.ma.masked_where(~sig, -np.log10(np.clip(p, 1e-30, 1))).T, origin="lower", extent=ext, aspect="auto",
                                 cmap="Greys", vmin=0, vmax=12)
        Am = np.clip(H["all"] - H["all"][::-1, :], 0, None)
        ims[2] = ax[i, 2].imshow(np.ma.masked_equal(Am / max(Am.max(), 1), 0).T, origin="lower", extent=ext, aspect="auto", cmap="Greys",
                                 norm=LogNorm(1e-3, 1))
        for a in ax[i, :2]:
            for g, _, col in GROUPS:
                a.contour(vc, lc, masks[g].T.astype(float), levels=[0.5], colors=[col], linewidths=1.6)
        for j, a in enumerate(ax[i]):
            a.set(xlabel=r"$v_R$ [km s$^{-1}$]", ylabel=r"$L_z / R_0$ [km s$^{-1}$]", xlim=(-420, 420), ylim=(-150, 400))
            P.tag(a, "Gaia DR4 + model islands" if j < 2 else lab)
        ax[i, 0].text(0.98, 0.03, f"{lab}\nDR4 significant excess inside model islands: {r['coverage']:.0%}\n(inward {r['coverage_inward']:.0%}, "
                      f"outward {r['coverage_outward']:.0%}); purity {r['purity']:.0%}", transform=ax[i, 0].transAxes, ha="right", va="bottom",
                      fontsize=9.5, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.6", lw=0.6, alpha=0.9))
    ax[0, 0].legend(handles=[Line2D([], [], color=c, lw=1.6, label=f"model islands, {g}") for g, _, c in GROUPS], loc="upper left",
                    bbox_to_anchor=(0.0, 0.88), fontsize=10)
    for j, (lab, ttl) in enumerate(((r"$n(v_R) - n(-v_R)$ / max, positive part", "Gaia DR4: antisymmetric part"),
                                    (r"$-\log_{10} p$ where $p$ < 0.01", "Gaia DR4: significance of the excess"),
                                    (r"$n(v_R) - n(-v_R)$ / max, positive part", "model: antisymmetric part (all populations)"))):
        fig.colorbar(ims[j], ax=ax[:, j], location="bottom", shrink=0.85, aspect=35, pad=0.01, label=lab)
        ax[0, j].set_title(ttl, fontsize=13)
    fig.suptitle(r"As Dillamore et al. (2025) Fig. 4: $|R - R_0|$ < 1 kpc, $|\phi - \phi_\odot|$ < 15°, $|z|$ < 2 kpc. Contours: model islands "
                 f"(fractional asymmetry > +{LEVEL}); models scattered by the DR4 distance errors (median 1.5%)", fontsize=13)
    savefig(fig, "dillamore_fig4_volume_gaia_dr4_with_model_island_contours")
    json.dump(res, open(RESULTS_DIR / "dillamore_fig4_volume_model_island_overlap.json", "w"), indent=1)


if __name__ == "__main__":
    main()
