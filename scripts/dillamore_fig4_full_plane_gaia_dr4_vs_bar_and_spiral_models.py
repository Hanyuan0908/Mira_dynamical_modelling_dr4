"""Dillamore et al. (2025) Fig. 4 in its own 1 kpc volume and over its full velocity plane, Gaia DR4 and the models side by side (user,
2026-12-11: "expand the solar neighbourhood vR-vphi plane to 1 kpc as in Dillamore et al. 2025", choosing Dillamore's full range).

Volume and binning:
- |R - R0| < 1 kpc, |phi - phi_sun| < 15 deg, |z| < 2 kpc;
- (v_R, L_z / R0) in 10 km/s bins over v_R -420..420, L_z/R0 -150..400;
- DR4 parallax/error > 10, zero point corrected, standard frame: the cached 'dill_n' histogram and the 'halo' array, 30,809,203 stars.

Rows: Gaia DR4; the adopted bar alone (slowing, eta 0.003); bar + spiral #69; bar + spiral #254 (forward test particles, all three
populations: cold disc, hot disc, halo).

Like-for-like:
1. Each model is scattered by the volume's DR4 distance errors and cut at parallax/error > 10 before the volume selection (sample
   'dillamore', median 1.5%; user rule 2026-12-10).
2. Each population is reweighted to DR4's spatial distribution inside the volume, in cells of R (0.25 kpc) x phi (3 deg) x |z|
   (0.25 kpc). The parallax cut concentrates DR4 near the Sun.
3. The three population amplitudes are fitted to DR4's symmetric density n(v_R) + n(-v_R), least squares in log over pixels with >= 50
   DR4 stars. The populations' relative numbers in the simulation (400k each) are arbitrary.

Columns:
- (1) density n / max;
- (2) antisymmetric part n(v_R) - n(-v_R), positive part (Dillamore's middle column);
- (3) significance of the excess, -log10 p where p < 0.01. DR4: one-sided binomial (their test). Models: one-sided normal test on the
  weighted counts, z = (W+ - W-) / sqrt(sum w+^2 + sum w-^2);
- (4) signed fractional asymmetry A = (n(v_R) - n(-v_R)) / (n(v_R) + n(-v_R)), 1-pixel smoothed, shown in every row inside DR4's
  footprint (smoothed symmetric DR4 density > FOOT = 3e-4 of its maximum), so all rows cover the same pixels. A p < 0.01 mask would
  favour DR4, which has ~40x more stars than the models have particles.

Dashed: exact resonances of the adopted potential at the Sun (CR, 4:1 OLR, OLR, 1:1; as the earlier Fig. 4 remake), shaded over the
measured Omega_b 16-84% (31.71-34.04).

Score: among DR4 pixels with p < 0.01 and |A| > 0.1, the fraction where the model's A (smoothed, inside the model's FOOT footprint) has the
same sign, for L_z/R0 < 150 (halo and hot stars) and >= 150 (disc).

Usage: python dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models.py
Output: figures/dillamore_fig4_full_plane_1kpc_gaia_dr4_vs_adopted_bar_and_bar_plus_spiral_side_by_side.png,
        results/dillamore_fig4_full_plane_gaia_dr4_vs_models.json
"""
import json

import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.optimize import minimize
from scipy.stats import binom, norm

import resonance_check_gaia_dr4 as rc
import solar_neighbourhood_resonances_test_particles as tp
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
import model_distance_error_scatter as MS
from common import RESULTS_DIR, set_style, savefig, ACCENT, BLUE_RAMP

R0 = tp.R0
VB = P.VB_D
KEY = "hunter24_vcfit"
RUNS = [("adopted bar alone (slowing)", "hunter24_vcfit_slowing.npz"),
        ("bar + spiral #69 (m = 2, 10.1)", "hunter24_vcfit_slowing_spiral69_m2.npz"),
        ("bar + spiral #254 (m = 2, 10.6)", "hunter24_vcfit_slowing_spiral254_m2.npz")]
POPS = ("cold disc", "hot disc", "halo")
SB = (np.arange(R0 - 1, R0 + 1.001, 0.25), np.arange(-15, 15.01, 3.0), np.arange(0, 2.001, 0.25))   # spatial cells (R, phi, |z|)
NMIN_FIT = 50
FOOT = 3e-4
RES = (("CR", 0.0, ACCENT), ("4:1 OLR", 0.25, BLUE_RAMP[3]), ("OLR", 0.5, BLUE_RAMP[5]), ("1:1", 1.0, "#2a9d5c"))


def dr4_spatial():
    f = np.load(rc.DIR / "local_hunter24.npz")
    H = f["halo"]
    ph = P.dphi_rot(H[:, 0].astype(float), H[:, 1].astype(float))
    n = np.histogramdd(np.column_stack([H[:, 6], ph, np.abs(H[:, 2])]), bins=SB)[0]
    N = len(H)
    del H
    return n, N


def model_hists(fn, n_dr4_cells):
    sim = np.load(tp.OUT / fn)
    rw, pop = sim["rows"], sim["pop"]
    pre = (np.abs(rw[:, 0] - R0) < 1.5) & (np.abs(rw[:, 1]) < 20) & (np.abs(rw[:, 2]) < 2.5)
    sc, keep = MS.scatter_rows(rw[pre], "dillamore")
    sc, pp = sc[keep], pop[pre][keep]
    m = (np.abs(sc[:, 0] - R0) < 1) & (np.abs(sc[:, 1]) < 15) & (np.abs(sc[:, 2]) < 2)
    sc, pp = sc[m], pp[m]
    out, info = {}, {}
    pos = np.column_stack([sc[:, 0], sc[:, 1], np.abs(sc[:, 2])])
    idx = tuple(np.clip(np.digitize(pos[:, k], SB[k]) - 1, 0, len(SB[k]) - 2) for k in range(3))
    for p, name in enumerate(POPS):
        s = pp == p
        nm = np.histogramdd(pos[s], bins=SB)[0]
        wc = np.where(nm > 0, n_dr4_cells / np.maximum(nm, 1), 0.0)
        w = wc[idx[0][s], idx[1][s], idx[2][s]]
        lost = float(n_dr4_cells[nm == 0].sum() / n_dr4_cells.sum())
        vR, L = sc[s, 3], sc[s, 0] * sc[s, 4] / R0
        out[name] = dict(W=np.histogram2d(vR, L, bins=VB, weights=w)[0], W2=np.histogram2d(vR, L, bins=VB, weights=w ** 2)[0],
                         n=np.histogram2d(vR, L, bins=VB)[0])
        info[name] = dict(particles=int(s.sum()), dr4_fraction_in_empty_cells=lost)
    return out, info


def fit_amplitudes(Hp, nd):
    S_d = nd + nd[::-1]
    use = S_d >= NMIN_FIT
    S_p = [(Hp[n]["W"] + Hp[n]["W"][::-1]) / max(Hp[n]["W"].sum(), 1e-30) for n in POPS]

    def loss(la):
        S_m = sum(np.exp(a) * s for a, s in zip(la, S_p))
        return np.mean((np.log(S_m[use] + 1e-3) - np.log(S_d[use])) ** 2)
    x0 = np.log(np.full(3, S_d.sum() / 3))
    r = minimize(loss, x0, method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-8, maxiter=4000))
    amp = np.exp(r.x)
    return amp / np.array([max(Hp[n]["W"].sum(), 1e-30) for n in POPS]), float(np.sqrt(r.fun)), amp / amp.sum()


def maps_from(n, var=None):
    """n: counts (or weighted counts) on the (v_R, L_z/R0) grid; var: sum of squared weights (None = Poisson counts, binomial test)."""
    S = n + n[::-1]
    anti = np.clip(n - n[::-1], 0, None)
    if var is None:
        p = binom.sf(np.round(n) - 1, np.round(S), 0.5)
    else:
        V = var + var[::-1]
        z = np.where(V > 0, (n - n[::-1]) / np.sqrt(np.where(V > 0, V, 1)), 0.0)
        p = norm.sf(z)
    p = np.where(S > 0, p, 1.0)
    s = gaussian_filter(n, 1.0)
    A = np.where(s + s[::-1] > 0, (s - s[::-1]) / np.maximum(s + s[::-1], 1e-12), np.nan)
    foot = (s + s[::-1]) > FOOT * (s + s[::-1]).max()
    return dict(dens=n, anti=anti, p=p, A=A, foot=foot)


def score(d, m, lc):
    sig = (d["p"] < 0.01) | (d["p"][::-1] < 0.01)
    sel = sig & (np.abs(d["A"]) > 0.1) & np.isfinite(d["A"])
    has = m["foot"]
    out = {}
    for nm, reg in (("halo_hot_Lz_below_150", lc[None, :] < 150), ("disc_Lz_150_up", lc[None, :] >= 150)):
        s = sel & reg
        both = s & has & np.isfinite(m["A"])
        same = both & (np.sign(m["A"]) == np.sign(d["A"]))
        w = d["dens"] + d["dens"][::-1]
        out[nm] = dict(dr4_pixels=int(s.sum()), model_covers=float(both.sum() / max(s.sum(), 1)),
                       sign_agree=float(same.sum() / max(both.sum(), 1)),
                       sign_agree_star_weighted=float(w[same].sum() / max(w[both].sum(), 1)))
    return out


def main():
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    set_style()
    C = np.load(P.CACHE)
    nd = C["dill_n"]
    n_cells, N = dr4_spatial()
    print(f"DR4 volume: {N:,} stars; histogram total {int(nd.sum()):,}", flush=True)
    rows = [("Gaia DR4", maps_from(nd), None)]
    res = dict(n_dr4=N, models={})
    vc = 0.5 * (VB[0][1:] + VB[0][:-1])
    lc = 0.5 * (VB[1][1:] + VB[1][:-1])
    for lab, fn in RUNS:
        Hp, info = model_hists(fn, n_cells)
        coef, rms, frac = fit_amplitudes(Hp, nd)
        W = sum(c * Hp[n]["W"] for c, n in zip(coef, POPS))
        W2 = sum(c ** 2 * Hp[n]["W2"] for c, n in zip(coef, POPS))
        mp = maps_from(W, W2)
        sc = score(rows[0][1], mp, lc)
        res["models"][lab] = dict(populations=info, fitted_fraction={n: float(f) for n, f in zip(POPS, frac)}, log_density_rms=rms,
                                  n_significant_pixels=int((mp["p"] < 0.01).sum()), sign_agreement=sc)
        print(f"{lab}: particles " + ", ".join(f"{n} {info[n]['particles']:,}" for n in POPS)
              + " | fitted fractions " + ", ".join(f"{n} {f:.3f}" for n, f in zip(POPS, frac))
              + f" | log-density rms {rms:.2f} | DR4 stars in cells empty of model particles: "
              + ", ".join(f"{info[n]['dr4_fraction_in_empty_cells']:.3f}" for n in POPS), flush=True)
        for k, v in sc.items():
            print(f"    {k}: DR4 significant |A| > 0.1 pixels {v['dr4_pixels']}, model covers {v['model_covers']:.2f}, "
                  f"sign agrees {v['sign_agree']:.2f} (star-weighted {v['sign_agree_star_weighted']:.2f})", flush=True)
        rows.append((lab, mp, None))
    res["DR4_significant_pixels"] = int((rows[0][1]["p"] < 0.01).sum())
    RL = P.resonance_lines(KEY)
    om = tp.omega_interval(KEY)
    RLE = (P.resonance_lines(KEY, om[0]), P.resonance_lines(KEY, om[2]))
    ext = [VB[0][0], VB[0][-1], VB[1][0], VB[1][-1]]
    fig, ax = plt.subplots(4, 4, figsize=(23, 20), layout="constrained")
    ims = [None] * 4
    for i, (lab, mp, _) in enumerate(rows):
        d = mp["dens"]
        ims[0] = ax[i, 0].imshow(np.ma.masked_less_equal(d / d.max(), 0).T, origin="lower", extent=ext, aspect="auto", cmap="Greys",
                                 norm=LogNorm(1e-4, 1))
        a_ = mp["anti"]
        ims[1] = ax[i, 1].imshow(np.ma.masked_less_equal(a_ / max(a_.max(), 1e-30), 0).T, origin="lower", extent=ext, aspect="auto",
                                 cmap="Greys", norm=LogNorm(1e-3, 1))
        ims[2] = ax[i, 2].imshow(np.ma.masked_where(mp["p"] >= 0.01, -np.log10(np.clip(mp["p"], 1e-30, 1))).T, origin="lower", extent=ext,
                                 aspect="auto", cmap="Greys", vmin=0, vmax=12)
        ims[3] = ax[i, 3].imshow(np.ma.masked_where(~rows[0][1]["foot"] | ~np.isfinite(mp["A"]), mp["A"]).T, origin="lower", extent=ext, aspect="auto",
                                 cmap="RdBu_r", vmin=-0.6, vmax=0.6)
        for j, a in enumerate(ax[i]):
            if j >= 1:
                for nm, rv, col in RES:
                    a.contourf(RL["VR"], RL["VP"], P.omega_band(RLE[0]["r"], RLE[1]["r"], rv), levels=[0.5, 1.5], colors=[col], alpha=0.15)
                    a.contour(RL["VR"], RL["VP"], RL["r"], levels=[rv], colors=[col], linewidths=1.3, linestyles="--")
            a.set(xlim=(-420, 420), ylim=(-150, 400), xlabel=r"$v_R$ [km s$^{-1}$]", ylabel=r"$L_z / R_0$ [km s$^{-1}$]")
            P.tag(a, f"Gaia DR4 ({N / 1e6:.1f} M stars)" if i == 0 else lab)
        if i > 0:
            r = res["models"][lab]
            fr = r["fitted_fraction"]
            sa = r["sign_agreement"]
            ax[i, 0].text(0.97, 0.03, f"fitted mix: cold {fr['cold disc']:.2f}, hot {fr['hot disc']:.2f}, halo {fr['halo']:.2f}",
                          transform=ax[i, 0].transAxes, ha="right", va="bottom", fontsize=10.5,
                          bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.6", lw=0.6, alpha=0.9))
            ax[i, 3].text(0.97, 0.03, f"sign agrees with DR4: disc (L$_z$/R$_0$ ≥ 150) {sa['disc_Lz_150_up']['sign_agree']:.0%}, "
                          f"halo/hot (< 150) {sa['halo_hot_Lz_below_150']['sign_agree']:.0%}", transform=ax[i, 3].transAxes, ha="right",
                          va="bottom", fontsize=10.5, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.6", lw=0.6, alpha=0.9))
    for nm, rv, col in RES:
        ax[0, 0].plot([], [], "--", color=col, lw=1.4, label=nm)
    ax[0, 0].legend(loc="lower right", fontsize=10.5, ncol=2, title="resonances in columns 2–4: adopted $\\Omega_b$ 32.91\n(shaded: 16–84%, 31.71–34.04)", title_fontsize=10)
    for j, (lab, ttl) in enumerate(((r"$n(v_R, L_z/R_0)$ / max", "density"),
                                    (r"$n(v_R) - n(-v_R)$ / max, positive part", "antisymmetric part (Dillamore Fig. 4)"),
                                    (r"$-\log_{10} p$ where $p$ < 0.01", "significance of the excess"),
                                    (r"$A = [n(v_R) - n(-v_R)] / [n(v_R) + n(-v_R)]$", "signed asymmetry (red: excess at that $v_R$), inside DR4's footprint"))):
        fig.colorbar(ims[j], ax=ax[:, j], location="bottom", shrink=0.85, aspect=30, pad=0.01, label=lab)
        ax[0, j].set_title(ttl, fontsize=13)
    fig.suptitle(r"Dillamore et al. (2025) Fig. 4 volume ($|R - R_0|$ < 1 kpc, $|\phi - \phi_\odot|$ < 15°, $|z|$ < 2 kpc, $\varpi/\sigma_\varpi$ > 10), "
                 "full plane: Gaia DR4 and forward test particles (cold disc + hot disc + halo)\nmodels scattered by the DR4 distance errors, "
                 "reweighted to DR4's spatial distribution in the volume, population mix fitted to DR4's symmetric density", fontsize=14)
    savefig(fig, "dillamore_fig4_full_plane_1kpc_gaia_dr4_vs_adopted_bar_and_bar_plus_spiral_side_by_side")
    json.dump(res, open(RESULTS_DIR / "dillamore_fig4_full_plane_gaia_dr4_vs_models.json", "w"), indent=1)


if __name__ == "__main__":
    main()
