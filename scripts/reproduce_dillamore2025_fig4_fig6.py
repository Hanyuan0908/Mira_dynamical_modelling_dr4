"""Exact reproduction of Dillamore et al. (2025) Figs. 4 and 6 with our pipeline, next to their originals, and the stream-peak offsets.

Asked by the user (2026-12-13): "To show your point, try to reproduce their result exactly and then you can tell the difference", and "the
CR halo R-vR signature also deviate from the theoretical track".
Simulation: run_dillamore2025_reproduction.sh -> dillamore2025_slowing_reproduction.npz: published Hunter+24 bar, Omega_b 32.5 at t_f 7.2,
Sun 30 deg from the bar, eta 0.003 from Omega_i 60, their DF (our 'hot' = their Exponential disc, our 'halo' = their DoublePowerLaw
halo, equal numbers), TRUE positions (no observational errors, as theirs), snapshots stacked over t_f +- 0.15.
Fig. 4: positive antisymmetric component n(v_R, L_z/R0) - n(-v_R, L_z/R0), |R - R0| < 1 kpc, |phi - phi_sun| < 15 deg, |z| < 2 kpc; black
contours (20 log levels over 4 decades) where significant (binomial p < 0.01; for the stacked simulation the counts are scaled by
distinct particles / stacked samples in the volume); coloured: the DECELERATING-bar separatrices (resonance_separatrices_decelerating_bar.py, eta 0.003). Data: Gaia DR4
(theirs: DR3) in the same volume, parallax/error > 10.
Fig. 6: n(R, v_R) and its positive v_R excess for 0 < L_z < 500 kpc km/s, |phi - phi_sun| < 15 deg, |z| < 2 kpc; dashed: exact planar
resonant orbits at L_z = 250 (CR, OLR, 1:1, 3:2) in the axisymmetrised potential at Omega_b 32.5.
Offsets: stream peaks (Dillamore recipe, resonance_check_stream_peaks_gaia_dr4) minus the exact CR / OLR track at each R, for DR4, the
reproduction and our runs (true positions, hot disc + halo).
Run: python reproduce_dillamore2025_fig4_fig6.py [--sim FILE] [--tag TAG]
Out: figures/dillamore2025_reproduction_fig4_fig6_vs_original<tag>.png, results/dillamore2025_reproduction_stream_offsets<tag>.json
"""
import argparse
import json

import agama
import fitz
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm, PowerNorm

import dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models as D
import plot_paper_dillamore_style_resonances_dr4_vs_best_model as F
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
import resonance_check_stream_peaks_gaia_dr4 as sp
import solar_neighbourhood_resonances_test_particles as tp
from common import INK, RESULTS_DIR, savefig, set_style

ORIG = "/private/tmp/claude-501/-Users-hanyuan-Library-CloudStorage-Dropbox-python-script-mira-dynamics-dr4/c76af340-bf05-4227-a93a-801610644c33/scratchpad/dillamore2025_src/figures"
RES = (("CR", 0.0, "tab:blue"), ("OLR", 0.5, "tab:orange"), ("1:1", 1.0, "tab:green"), ("3:2", 1.5, "tab:red"))
RB, VB6 = np.arange(0.0, 20.01, 0.25), np.arange(-400, 401, 10)


def sim_samples(fn):
    z = np.load(tp.OUT / fn)
    rw, pop = z["rows"].astype(float), z["pop"]
    hh = pop >= 1                                                         # their DF: hot disc + halo
    rw = rw[hh]
    nsnap = len(np.unique(z["snap"]))
    Lz = rw[:, 0] * rw[:, 4]
    v4 = (np.abs(rw[:, 0] - tp.R0) < 1) & (np.abs(rw[:, 1]) < 15) & (np.abs(rw[:, 2]) < 2)
    n4 = np.histogram2d(rw[v4, 3], Lz[v4] / tp.R0, bins=D.VB)[0]
    # effective independent counts: distinct particles / stacked samples in the volume (a particle appears in several snapshots; it almost
    # never falls in the same 10 km/s pixel twice -- checked on hunter24_vcfit_slowing.npz: 291,109 samples, 282,363 distinct
    # (particle, pixel) pairs, 160,209 distinct particles)
    f_eff = len(np.unique(z["pid"][hh][v4])) / max(int(v4.sum()), 1)
    v6 = (Lz > 0) & (Lz < 500) & (np.abs(rw[:, 1]) < 15) & (np.abs(rw[:, 2]) < 2)
    meta = dict(Omega=float(z["fit_Omega"]), phi_b=float(z["fit_phi_b"]), eta=float(z["eta"]), nsnap=int(nsnap), f_eff=float(f_eff))
    return n4, rw[v6, 0], rw[v6, 3], meta


def tracks(model, Om, Rg):
    agama.setUnits(mass=1, length=1, velocity=1)
    pot = tp.axi_potential(model)
    af = agama.ActionFinder(pot)
    return {nm: sp.track(pot, af, tp.R0, Om, rv, Rg) for nm, rv, _ in RES}


def offsets(R, vR, trk, Rg):
    pk = P.stream_peaks(R, vR, nboot=0)
    Rc = np.array(pk["R"])
    out = dict(R=Rc.tolist())
    for key, res in (("iphicles", "CR"), ("beret", "OLR")):
        p = np.array(pk[key], float)
        t = np.interp(Rc, Rg, trk[res])
        out[key] = p.tolist()
        out[f"{key}_minus_{res}_track"] = (p - t).tolist()
    sel = Rc <= 8.5
    out["mean_iphicles_offset_R_le_8.5"] = float(np.nanmean(np.array(out["iphicles_minus_CR_track"])[sel]))
    out["mean_beret_offset"] = float(np.nanmean(out["beret_minus_OLR_track"]))
    return out


def excess_calibrated(n, smooth=0.8, min_pix=4):
    """Positive excess where significant at p < 0.01 after an EMPIRICAL noise calibration: z = (n - n_mirror) / sqrt(n + n_mirror) per
    pixel, divided by the robust (MAD) spread of z over pixels with >= 20 counts. For independent stars (DR4) the spread is ~1; for stacked
    snapshots it absorbs the snapshot-to-snapshot correlation. Islands < min_pix (8-connected) dropped."""
    from scipy.ndimage import gaussian_filter, label
    S = n + n[::-1]
    z = np.where(S > 0, (n - n[::-1]) / np.sqrt(np.where(S > 0, S, 1)), 0.0)
    use = S >= 20
    sig = 1.4826 * np.median(np.abs(z[use] - np.median(z[use])))
    s = gaussian_filter(n, smooth)
    ex = np.clip(s - s[::-1], 0, None)
    keep = (z / sig > 2.326) & (ex > 0)
    lab, nl = label(keep, structure=np.ones((3, 3)))
    keep &= np.bincount(lab.ravel(), minlength=nl + 1)[lab] >= min_pix
    return np.where(keep, ex, 0.0), float(sig)


def render_pdf(name, dpi=150):
    pix = fitz.open(f"{ORIG}/{name}.pdf")[0].get_pixmap(dpi=dpi)
    return np.frombuffer(pix.samples, np.uint8).reshape(pix.height, pix.width, pix.n)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sim", default="dillamore2025_slowing_reproduction.npz")
    ap.add_argument("--model", default="dillamore2025")
    ap.add_argument("--seps", default="resonance_separatrices_dillamore2025_slowing.npz")
    ap.add_argument("--tag", default="")
    a = ap.parse_args()
    C = np.load(P.CACHE)
    n4d = C["dill_n"].astype(float)
    n4s, R6, v6, meta = sim_samples(a.sim)
    Rg = np.linspace(0.5, 20, 600)
    trk = tracks(a.model, meta["Omega"], Rg)
    S = np.load(RESULTS_DIR / a.seps)

    set_style()
    fig = plt.figure(figsize=(17, 19), layout="constrained")
    gs = fig.add_gridspec(3, 4, height_ratios=[0.9, 1.0, 1.55])
    from scipy.ndimage import gaussian_filter
    ax0 = fig.add_subplot(gs[0, :])
    ax0.imshow(render_pdf("data_sim_seps"))
    ax0.axis("off")
    ax0.set_title("Dillamore et al. (2025) Fig. 4, original (data: Gaia DR3)", fontsize=13)
    xc, yc = 0.5 * (D.VB[0][1:] + D.VB[0][:-1]), 0.5 * (D.VB[1][1:] + D.VB[1][:-1])
    for j, (n, lab) in enumerate(((n4d, "Data: Gaia DR4 (ours; theirs DR3)"),
                                  (n4s * meta["f_eff"], f"Simulation: our reproduction [counts x {meta['f_eff']:.2f} = distinct particles / samples]"))):
        a_ = fig.add_subplot(gs[1, 2 * j:2 * j + 2])
        ex = F.excess(n)                                                  # binomial p < 0.01, islands >= 4 px (as the paper figures)
        a_.contour(xc, yc, ex.T, levels=ex.max() * np.logspace(-4.0, -0.05, 20), colors=INK, linewidths=0.5)
        for nm, _, col in RES:
            a_.contour(S["vR"], S["vphi"], gaussian_filter(S[nm.replace(":", "to")].astype(float), 0.7).T, levels=[0.5], colors=[col],
                       linewidths=1.8)
        a_.set(xlim=(-400, 400), ylim=(-150, 350), xlabel="v_R [km/s]", ylabel="L_z / R0 [km/s]")
        a_.set_title(lab + ("" if j == 0 else
                     f"\nresonances at Ω_b {meta['Omega']:.3g}, φ_b {meta['phi_b']:.3g}°, η {meta['eta']:g}; decelerating-bar separatrices; "
                     f"hot disc + halo, true positions, {meta['nsnap']} stacked snapshots"), fontsize=12)
    gs2 = gs[2, :].subgridspec(2, 4, width_ratios=[1.7, 1, 1, 0.95])
    ax6 = fig.add_subplot(gs2[:, 0])
    ax6.imshow(render_pdf("R_vR"))
    ax6.axis("off")
    ax6.set_title("Dillamore et al. (2025) Fig. 6, original", fontsize=12)
    ext = [RB[0], RB[-1], VB6[0], VB6[-1]]
    off = {}
    for i, (R, v, lab) in enumerate(((C["f6_R"].astype(float), C["f6_vR"].astype(float), "Gaia DR4"), (R6, v6, "Reproduction"))):
        h = np.histogram2d(R, v, bins=(RB, VB6))[0]
        a1, a2 = fig.add_subplot(gs2[i, 1]), fig.add_subplot(gs2[i, 2])
        a1.imshow(np.ma.masked_where(h <= 0, h).T, origin="lower", extent=ext, aspect="auto", cmap="magma", norm=LogNorm(1, h.max()))
        exr = np.ma.masked_where(np.clip(h - h[:, ::-1], 0, None) <= 0, np.clip(h - h[:, ::-1], 0, None))
        a2.imshow(exr.T, origin="lower", extent=ext, aspect="auto", cmap="Greys", norm=PowerNorm(0.5, 0, np.percentile(exr.compressed(), 99)))
        for nm, _, col in RES:
            for s in (1, -1):
                a2.plot(Rg, s * trk[nm], ls="--", color=col, lw=1.2)
        for a_ in (a1, a2):
            a_.set(xlim=(0, 20), ylim=(-400, 400), xlabel="R [kpc]", ylabel="v_R [km/s]")
        a1.set_title(lab)
        a2.set_title(f"{lab}, v_R asymmetric excess" + ("" if i == 0 else " (simulation kept at R 3-14 kpc)"))
        off[lab] = offsets(R, v, trk, Rg)
        pk = off[lab]
        Rc = np.array(pk["R"])
        a2.plot(Rc[Rc <= 8.5], np.array(pk["iphicles"])[Rc <= 8.5], "o", ms=5, color="tab:blue", mec="white")
        a2.plot(Rc, pk["beret"], "s", ms=5, mfc="none", mec="tab:orange", mew=1.5)
    ax_t = fig.add_subplot(gs2[:, 3])
    ax_t.axis("off")
    lines = ["Stream peak − exact track at L_z 250 [km/s]", "(positive = peak at smaller |v_R|)", ""]
    for lab, o in off.items():
        lines.append(f"{lab}:")
        lines.append("  Iphicles − CR: " + ", ".join(f"{v:+.0f}" for v, r in zip(o["iphicles_minus_CR_track"], o["R"]) if r <= 8.5)
                     + f"  (mean {o['mean_iphicles_offset_R_le_8.5']:+.1f})")
        lines.append("  Beret − OLR: " + ", ".join(f"{v:+.0f}" for v in o["beret_minus_OLR_track"]) + f"  (mean {o['mean_beret_offset']:+.1f})")
        lines.append("")
    ax_t.text(0.0, 1.0, "\n".join(lines), va="top", ha="left", fontsize=10.5, family="monospace")
    fig.suptitle(f"Reproducing Dillamore et al. (2025) with our pipeline ({a.sim})", fontsize=15)
    savefig(fig, f"dillamore2025_reproduction_fig4_fig6_vs_original{a.tag}")
    json.dump(dict(sim=a.sim, meta=meta, offsets=off), open(RESULTS_DIR / f"dillamore2025_reproduction_stream_offsets{a.tag}.json", "w"), indent=1)
    for lab, o in off.items():
        print(f"{lab}: Iphicles - CR track mean {o['mean_iphicles_offset_R_le_8.5']:+.1f}, Beret - OLR track mean {o['mean_beret_offset']:+.1f}")


if __name__ == "__main__":
    main()
