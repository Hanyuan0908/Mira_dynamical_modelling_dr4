"""Paper figure, two panels: Gaia DR4 local resonance structure with the predictions of the best model (bar eta 0.003 + slow m = 2 spiral #69).

Asked by the user (2026-12-13): "make a new version of the figure. Only keep two panels. (1) vR-vphi: with data in the background, and
foreground covers the model prediction in the contour, but remove the red one correspond to the 3:2 resonance but add the spiral-induced
signature by the slow-spiral arms. (2) R-vR, but swap the colour. Use orange points to label the data, and colour representing the
resonances the same as panel (1) to label the model. And, add errorbar to the scatter corresponding to the feature width in both the data
and the model". The model is the previous best (user, 2026-12-12: "remake the figure with our previous best model ... eta=0.003").

(1) Background: DR4's significant positive v_R excess n(v_R) - n(-v_R) in (v_R, L_z/R0) as black contours, Dillamore et al. (2025) Fig. 4
    volume and style (functions of plot_paper_dillamore_style_resonances_dr4_vs_best_model). Foreground, the model's predictions:
    * the bar's trapping regions CR / OLR / 1:1 (steady bar at Omega_b 32.914; resonance_separatrices_adopted_model.py); 3:2 dropped;
    * the spiral-induced signature: where the slow spiral ADDS positive excess, Delta A = A(bar + #69) - A(bar alone) >= DA_LEVEL, both
      forward runs at eta 0.003 with the same set-up (scattered by the DR4 distance errors, reweighted to DR4's spatial cells, mix
      fitted; A smoothed 1 px), inside DR4's footprint.
(2) Background: DR4 [n(v_R) - n(-v_R)] / n(R) for 0 < L_z < 500 kpc km/s (Dillamore Fig. 6). Stream peaks in 0.5 kpc bins (Dillamore recipe,
    resonance_check_stream_peaks_gaia_dr4: most prominent peak of the 10 km/s-kernel antisymmetric KDE in each stream's window); DR4 filled
    orange, model open in the resonance colours of (1) (Iphicles = CR stream blue, Beret = OLR stream orange); error bars = the feature
    width, the half-maximum points of the same KDE profile on either side of the peak (inside the window; includes the 10 km/s kernel).
    Dashed: exact CR / OLR orbits at L_z = 250 for Omega_b 32.914, in the same colours.
Run: python plot_paper_resonances_dr4_with_bar_and_spiral_model.py [--replot] [--run-sp --run-bar --model --seps --suffix]   (cache data/paper_resonances_dr4_bar_spiral_cache.npz)
Out: figures/paper/resonances_dr4_velocity_plane_and_halo_radial_phase_space_with_bar_and_spiral_model.{png,pdf}
"""
import argparse
import json

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from scipy.ndimage import gaussian_filter

import agama

import dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models as D
import model_distance_error_scatter as MS
import plot_paper_dillamore_style_resonances_dr4_vs_best_model as F
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
import resonance_check_stream_peaks_gaia_dr4 as sp
import solar_neighbourhood_resonances_test_particles as tp
from common import DATA_DIR, FIG_DIR, INK, RESULTS_DIR, rel, set_style

RUN_SP = "hunter24_vcfit_slowing_spiral69_m2.npz"          # bar eta 0.003 + spiral #69
RUN_BAR = "hunter24_vcfit_slowing.npz"                     # the same bar alone (eta 0.003, Omega_i 60, t_f 7.072)
MAPS = RESULTS_DIR / "omega_eta_grid_two_target_maps.npz"  # DR4 halo map, exact orbits at Omega_b 32.914
CACHE = DATA_DIR / "paper_resonances_dr4_bar_spiral_cache.npz"
FIG = "paper/resonances_dr4_velocity_plane_and_halo_radial_phase_space_with_bar_and_spiral_model"
RES = (("CR", "tab:blue"), ("OLR", "tab:orange"), ("1:1", "tab:green"))
C_SPIRAL = "tab:purple"
C_DATA = "#eb6834"
DA_LEVEL = 0.15


def halo_sample(fn):
    sim = np.load(tp.OUT / fn)
    rw, pop = sim["rows"], sim["pop"]
    Lz0 = rw[:, 0] * rw[:, 4]
    pre = (pop >= 1) & (Lz0 > -300) & (Lz0 < 800) & (np.abs(rw[:, 1]) < 20) & (np.abs(rw[:, 2]) < 2.5)
    sc, keep = MS.scatter_rows(rw[pre], "fig6")
    sc = sc[keep]
    Lz = sc[:, 0] * sc[:, 4]
    m = (Lz > 0) & (Lz < 500) & (np.abs(sc[:, 1]) < 15) & (np.abs(sc[:, 2]) < 2)
    return sc[m, 0].astype(float), sc[m, 3].astype(float)


def peaks_with_width(R, vR):
    """Stream peaks (as P.stream_peaks, no bootstrap) and the half-maximum points of the antisymmetric KDE around each peak."""
    out = {k: [] for k in ("R", "iphicles", "iph_lo", "iph_hi", "beret", "ber_lo", "ber_hi")}
    for lo, hi in zip(sp.R_EDGES[:-1], sp.R_EDGES[1:]):
        m = (R >= lo) & (R < hi)
        Rc = 0.5 * (lo + hi)
        bnd = [40 * (Rc - tp.R0) - 50, 25 * (Rc - tp.R0) - 240, 25 * (Rc - tp.R0) - 330]
        aa = sp.kde_antisym(vR[m], sp.VG)
        out["R"].append(Rc)
        for key, a_, b_, klo, khi in (("iphicles", bnd[1], bnd[0], "iph_lo", "iph_hi"), ("beret", bnd[2], bnd[1], "ber_lo", "ber_hi")):
            pk = sp.peak_in(sp.VG, aa, a_, b_)
            out[key].append(pk)
            if not np.isfinite(pk):
                out[klo].append(np.nan)
                out[khi].append(np.nan)
                continue
            i0 = int(np.argmin(np.abs(sp.VG - pk)))
            half = 0.5 * aa[i0]
            win = (sp.VG >= a_) & (sp.VG <= b_)
            i = i0
            while i > 0 and win[i - 1] and aa[i - 1] > half:
                i -= 1
            j = i0
            while j < len(aa) - 1 and win[j + 1] and aa[j + 1] > half:
                j += 1
            def cross(k, kn):                                             # linear interpolation of the half-maximum crossing
                if not win[kn] or aa[kn] > half:
                    return sp.VG[k]
                return sp.VG[k] + (half - aa[k]) * (sp.VG[kn] - sp.VG[k]) / (aa[kn] - aa[k])
            out[klo].append(float(cross(i, max(i - 1, 0))))
            out[khi].append(float(cross(j, min(j + 1, len(aa) - 1))))
    return {k: np.array(v, float) for k, v in out.items()}


def build(RUN_SP, RUN_BAR, CACHE):
    C = np.load(P.CACHE)
    nd = C["dill_n"].astype(float)
    n_cells, _ = D.dr4_spatial()
    out = {"dr4_n4": nd}
    for tag, fn in (("sp", RUN_SP), ("bar", RUN_BAR)):
        Hp, _ = D.model_hists(fn, n_cells)
        coef, _, _ = D.fit_amplitudes(Hp, nd)
        out[f"{tag}_n4"] = sum(c * Hp[n]["W"] for c, n in zip(coef, D.POPS))
    Rm, vm = halo_sample(RUN_SP)
    out["mod_R6"], out["mod_vR6"] = Rm, vm
    out["dr4_R6"], out["dr4_vR6"] = C["f6_R"].astype(float), C["f6_vR"].astype(float)
    np.savez(CACHE, **out)
    return dict(np.load(CACHE))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replot", action="store_true")
    # variants (user, 2026-12-13: "make a resonance plot with the original Hunter+24 rotation curve and we see"): the model's runs, its
    # potential key (exact orbit tracks, title), its trapping-region file, and an output suffix
    ap.add_argument("--run-sp", default=RUN_SP)
    ap.add_argument("--run-bar", default=RUN_BAR)
    ap.add_argument("--model", default="hunter24_vcfit")
    ap.add_argument("--seps", default=None, help="trapping-region npz in results/ (default: the adopted steady pockets)")
    ap.add_argument("--suffix", default="")
    a = ap.parse_args()
    cache = CACHE if not a.suffix else CACHE.with_name(CACHE.stem + a.suffix + ".npz")
    Z = dict(np.load(cache)) if a.replot and cache.exists() else build(a.run_sp, a.run_bar, cache)
    M = np.load(MAPS)
    S = np.load(F.SEPS if a.seps is None else RESULTS_DIR / a.seps)
    agama.setUnits(mass=1, length=1, velocity=1)
    fitm = tp.fit(a.model)
    pot_axi = tp.axi_potential(a.model)
    af = agama.ActionFinder(pot_axi)
    Rg = M["res_Rg"]
    trk = {nm: sp.track(pot_axi, af, tp.R0, fitm["Omega"], rv, Rg) for nm, rv in (("CR", 0.0), ("OLR", 0.5))}
    vc_R0 = float(np.sqrt(-pot_axi.force([tp.R0, 0, 0])[0] * tp.R0))
    set_style()
    plt.rcParams.update({"axes.labelsize": 13, "xtick.labelsize": 11, "ytick.labelsize": 11, "legend.fontsize": 9.5})

    # spiral-induced signature
    A_sp = D.maps_from(Z["sp_n4"])["A"]
    A_bar = D.maps_from(Z["bar_n4"])["A"]
    foot = D.maps_from(Z["dr4_n4"])["foot"]
    dA = np.where(foot & np.isfinite(A_sp) & np.isfinite(A_bar), A_sp - A_bar, 0.0)
    pk_d, pk_m = peaks_with_width(Z["dr4_R6"], Z["dr4_vR6"]), peaks_with_width(Z["mod_R6"], Z["mod_vR6"])

    W, H = 7.1, 4.25
    fig = plt.figure(figsize=(W, H))
    l, b, w, h, gap = 0.62, 1.02, 2.78, 2.6, 0.80
    ax1 = fig.add_axes([l / W, b / H, w / W, h / H])
    ax2 = fig.add_axes([(l + w + gap) / W, b / H, w / W, h / H])

    # (1) v_R - v_phi
    xc, yc = 0.5 * (D.VB[0][1:] + D.VB[0][:-1]), 0.5 * (D.VB[1][1:] + D.VB[1][:-1])
    ex = F.excess(Z["dr4_n4"])
    ax1.contour(xc, yc, ex.T, levels=ex.max() * np.logspace(-4.0, -0.05, 20), colors=INK, linewidths=0.5)
    for nm, col in RES:
        ax1.contour(S["vR"], S["vphi"], gaussian_filter(S[nm.replace(":", "to")].astype(float), 0.7).T, levels=[0.5], colors=[col],
                    linewidths=1.5)
    ax1.contour(xc, yc, gaussian_filter(dA, 0.7).T, levels=[DA_LEVEL], colors=[C_SPIRAL], linewidths=1.8)
    ax1.set(xlim=(-400, 400), ylim=(-150, 350), xlabel=r"$v_R$ [km s$^{-1}$]", ylabel=r"$L_z / R_0$ [km s$^{-1}$]")
    ax1.set_xticks([-300, -150, 0, 150, 300])
    for txt, xy, kw in (("Hercules", (190, 62), dict(ha="center")), ("Sirius/Horn", (-150, 300), dict(ha="right")), ("Hat", (75, 335), {}),
                        ("Iphicles", (-120, -55), dict(fontweight="bold", ha="center")),
                        ("Beret", (-318, -32), dict(fontweight="bold", ha="center"))):
        ax1.text(*xy, txt, fontsize=9, color=INK, va="center", **kw)
    ax1.set_title(r"(a) $|R - R_0| < 1$ kpc", fontsize=12)

    # (2) R - v_R
    ext6 = [P.RB6[0], P.RB6[-1], P.VB6[0], P.VB6[-1]]
    im = ax2.imshow(M["dr4_A6"].T, origin="lower", extent=ext6, aspect="auto", cmap="RdBu_r", vmin=-0.02, vmax=0.02, rasterized=True)
    ax2.plot(Rg, trk["CR"], ls="--", color="tab:blue", lw=1.5)
    ax2.plot(Rg, trk["OLR"], ls="--", color="tab:orange", lw=1.5)
    dx = 0.09                                                                    # data / model side by side in each R bin
    for pk, off, kind in ((pk_d, -dx, "data"), (pk_m, dx, "model")):
        for key, lo_, hi_, mk, col, cut in (("iphicles", "iph_lo", "iph_hi", "o", "tab:blue", 8.5), ("beret", "ber_lo", "ber_hi", "s", "tab:orange", 99)):
            sel = pk["R"] <= cut
            y = pk[key][sel]
            yerr = [y - pk[lo_][sel], pk[hi_][sel] - y]
            if kind == "data":
                ax2.errorbar(pk["R"][sel] + off, y, yerr=yerr, fmt=mk, ms=5, mfc=C_DATA, mec=INK, mew=0.7, ecolor=C_DATA, elinewidth=1.3,
                             capsize=1.5, zorder=6)
            else:
                ax2.errorbar(pk["R"][sel] + off, y, yerr=yerr, fmt=mk, ms=5, mfc="white", mec=col, mew=1.5, ecolor=col, elinewidth=1.3,
                             capsize=1.5, zorder=5)
    ax2.set(xlim=(5.5, 10.5), ylim=(-420, 100), xlabel=r"$R$ [kpc]")
    ax2.set_ylabel(r"$v_R$ [km s$^{-1}$]", labelpad=1)
    ax2.set_title(r"(b) $0 < L_z < 500$ kpc km s$^{-1}$", fontsize=12)
    p = ax2.get_position()
    cax = fig.add_axes([p.x0, p.y0 - 0.62 / H, p.width, 0.085 / H])
    fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[-0.02, -0.01, 0, 0.01, 0.02])
    cax.set_xlabel(r"DR4 $[n(v_R) - n(-v_R)]\,/\,n(R)$", fontsize=10.5, labelpad=1)
    cax.tick_params(labelsize=9.5)

    hs1 = [Line2D([], [], color=INK, lw=0.8, label=r"DR4 $v_R$ excess"),
           Line2D([], [], color="tab:blue", lw=1.5, label="CR"), Line2D([], [], color="tab:orange", lw=1.5, label="OLR"),
           Line2D([], [], color="tab:green", lw=1.5, label="1:1"), Line2D([], [], color=C_SPIRAL, lw=1.8, label="spiral-induced")]
    fig.legend(handles=hs1, loc="lower left", bbox_to_anchor=(l / W, 0.01), ncol=3, handlelength=1.6, handletextpad=0.4, columnspacing=0.9,
               labelspacing=0.3, borderaxespad=0.0, title="(a): DR4 (black); model trapping regions and spiral signature", title_fontsize=9,
               alignment="left")
    hs2 = [Line2D([], [], ls="none", marker="o", ms=5, mfc=C_DATA, mec=INK, mew=0.7, label="DR4 Iphicles"),
           Line2D([], [], ls="none", marker="s", ms=5, mfc=C_DATA, mec=INK, mew=0.7, label="DR4 Beret"),
           Line2D([], [], ls="none", marker="o", ms=5, mfc="white", mec="tab:blue", mew=1.5, label="model Iphicles"),
           Line2D([], [], ls="none", marker="s", ms=5, mfc="white", mec="tab:orange", mew=1.5, label="model Beret")]
    ax2.legend(handles=hs2, loc="upper left", fontsize=8.5, ncol=2, handletextpad=0.3, columnspacing=0.6, labelspacing=0.25, borderpad=0.35,
               frameon=True, facecolor="white", framealpha=0.85, edgecolor="0.6")
    eta_run = float(np.load(tp.OUT / a.run_sp)["eta"])
    fig.suptitle(rf"Gaia DR4 vs model: bar $\Omega_b = {fitm['Omega']:.1f}$ km s$^{{-1}}$ kpc$^{{-1}}$, $\eta = {eta_run:g}$, "
                 rf"$v_c(R_0) = {vc_R0:.1f}$ km s$^{{-1}}$, + slow $m = 2$ spiral", fontsize=12.5, y=0.995)

    out = FIG_DIR / f"{FIG}{a.suffix}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    for ext_ in (".png", ".pdf"):
        fig.savefig(out.with_suffix(ext_), pad_inches=0.05)
    print(f"saved {rel(out)} (+ .pdf)")
    inside = foot & np.isfinite(A_sp) & np.isfinite(A_bar)
    print(f"Delta A inside DR4 footprint: >= {DA_LEVEL} in {int((dA[inside] >= DA_LEVEL).sum())} px, <= -{DA_LEVEL} in "
          f"{int((dA[inside] <= -DA_LEVEL).sum())} px of {int(inside.sum())}; |Delta A| 95th pct {np.percentile(np.abs(dA[inside]), 95):.2f}")
    for lab, pk in (("DR4", pk_d), ("model", pk_m)):
        wi = pk["iph_hi"] - pk["iph_lo"]
        wb = pk["ber_hi"] - pk["ber_lo"]
        print(f"{lab}: Iphicles FWHM (R <= 8.5) median {np.nanmedian(wi[pk['R'] <= 8.5]):.0f} km/s; Beret FWHM median {np.nanmedian(wb):.0f} km/s")
    json.dump(dict(DA_LEVEL=DA_LEVEL, peaks_dr4={k: v.tolist() for k, v in pk_d.items()}, peaks_model={k: v.tolist() for k, v in pk_m.items()}),
              open(RESULTS_DIR / f"paper_resonances_dr4_bar_spiral_stream_peaks_and_widths{a.suffix}.json", "w"), indent=1)


if __name__ == "__main__":
    main()
