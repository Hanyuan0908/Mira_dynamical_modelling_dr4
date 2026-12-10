"""Does the ADOPTED model (Hunter+24, v_c x 1.026, Omega_b 32.91; Decision (user) 2026-12-09) predict where the ridges of the Gaia DR4
L_z - J_R plane lie? With stricter parallax cuts (user, 2026-12-09: "let's make the JR-Lz plot with a more strict parallax cut and see
whether our model can predict the location of resonances").

Data: the radius-weighted DR4 sample of kawata2021_action_space_resonances_gaia_dr4.py (RV, RUWE < 1.4, all_source_astrometry,
4 < R < 12 kpc, all azimuths; at most 150k stars drawn per 0.125 kpc radial bin, uniformly in parallax S/N), cut at
(parallax - bias)/error > 5, 10, 20; the radius weights are recomputed for each cut (each bin carries the same total weight).
Actions and frequencies in the adopted model's azimuthally averaged potential (v_c(R0) 234.8 km/s), normalised by L_z,0 = R0 v_c(R0).
Resonance lines: where the binned median of r = (Omega_b - Omega_phi) / Omega_R crosses l/m (i4:1R -1/4, CR 0, 4:1R 1/4, OLR 1/2,
4:3R 3/4, 1:1R 1), per J_R row (Kawata et al. 2021 define them from the stars' frequencies in the same way).
Ridges: the unsharp-mask contrast log10 (n * G1) - log10 (n * G(3 x 1.5 pixels)) of the weighted density (n * G1: 1-pixel smoothing
against pixel noise; pixels with < 30 stars masked). Test: the mean contrast ALONG each resonance line over J_R / L_z,0 < 0.06 (where the
data are dense), and the same for the line shifted by Delta L_z / L_z,0 in -0.15 ... +0.15: if the model predicts a ridge, this profile
peaks near Delta = 0 (peak position = offset; the profile away from 0 is the null). (A first version picked contrast peaks per J_R row:
~31 "ridges" per row, mostly pixel noise at J_R > 0.05, so any line fell within 0.02 of one by chance; REJECTED.)
Usage: python action_space_ridges_vs_adopted_model_resonances.py
Output: figures/gaia_dr4_action_space_ridges_vs_adopted_model_resonances_parallax_cuts.png,
        results/action_space_ridges_vs_adopted_model_resonances.{json,txt}
"""
import json

import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.signal import find_peaks

import kawata2021_action_space_resonances_gaia_dr4 as K
import solar_neighbourhood_resonances_test_particles as tp
from common import RESULTS_DIR, set_style, savefig, INK

KEY = "hunter24_vcfit"
CUTS = (5, 10, 20)
LZB, JRB = np.linspace(0.2, 1.8, 161), np.linspace(0.0, 0.12, 49)
LZC, JRC = 0.5 * (LZB[1:] + LZB[:-1]), 0.5 * (JRB[1:] + JRB[:-1])


def main():
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    set_style()
    z = np.load(K.OUT / "sample.npz")
    Om = tp.fit(KEY)["Omega"]
    vc0 = float(z[f"vc0_{KEY}"])
    L0 = tp.R0 * vc0
    Lz, Jr = z[f"Lz_{KEY}"] / L0, z[f"Jr_{KEY}"] / L0
    r = (Om - z[f"Omphi_{KEY}"]) / z[f"OmR_{KEY}"]
    xv, poe = z["xv"], z["poe"]
    SB = np.load(RESULTS_DIR / "action_space_separatrix_bands_adopted_model.npz")
    SB_RES = [("i4:1R", -1, 4), ("CR", 0, 2), ("4:1R", 1, 4), ("OLR", 1, 2), ("4:3R", 3, 4), ("1:1R", 2, 2)]
    R = np.hypot(xv[:, 0], xv[:, 1])
    ib = np.clip(np.digitize(R, K.R_EDGES) - 1, 0, len(K.R_EDGES) - 2)
    oms = tp.omega_interval(KEY)                                      # measured Omega_b 16 / 50 / 84 % (user, 2026-12-09: error bands)
    lerr = K.resonance_lines_with_error(Lz, Jr, z[f"Omphi_{KEY}"], z[f"OmR_{KEY}"], z["w"], LZB, JRB, oms)
    lines = {nm: v[1] for nm, v in lerr.items()}
    # how far each line moves (mean over the tested rows J_R/L_z0 < 0.06) across the Omega_b 16-84% interval
    shift_err = {}
    for nm, _, _ in K.RES:
        rows = np.isfinite(lines[nm]) & (JRC < 0.06)
        shift_err[nm] = [float(np.nanmean((lerr[nm][2] - lines[nm])[rows])), float(np.nanmean((lerr[nm][0] - lines[nm])[rows]))] \
            if rows.sum() >= 5 else None
    print("line shift across the Omega_b 16-84% interval " + f"({oms[0]:.2f}-{oms[2]:.2f}), Delta L_z/L_z0 (at 84%, at 16%): " +
          "; ".join(f"{nm} {v[0]:+.3f} / {v[1]:+.3f}" for nm, v in shift_err.items() if v), flush=True)
    out = dict(model=tp.fit(KEY), omega_interval=oms, line_shift_over_omega_interval=shift_err, vc_R0=vc0, Lz0=L0, cuts={})
    ims = [None, None]
    DEL = np.arange(-0.15, 0.1501, 0.005)
    fig, ax = plt.subplots(len(CUTS), 3, figsize=(22, 5.0 * len(CUTS) + 0.8), layout="constrained", squeeze=False,
                           gridspec_kw=dict(width_ratios=[1, 1, 0.8]))
    for i, cut in enumerate(CUTS):
        m = poe > cut
        n_bin = np.bincount(ib[m], minlength=len(K.R_EDGES) - 1).astype(float)
        w = np.where(m, 1.0 / np.maximum(n_bin[ib], 1), 0.0)
        H = np.histogram2d(Lz[m], Jr[m], bins=(LZB, JRB), weights=w[m])[0]
        N = np.histogram2d(Lz[m], Jr[m], bins=(LZB, JRB))[0]
        H1 = gaussian_filter(H, 1.0)
        con = np.log10(np.where(H1 > 0, H1, np.nan)) - np.log10(gaussian_filter(H, (3, 1.5)))
        con = np.where(N >= 30, con, np.nan)
        stats, prof = {}, {}
        for nm, rv, col in K.RES:
            rows = np.flatnonzero(np.isfinite(lines[nm]) & (JRC < 0.06))
            if len(rows) < 5:
                continue
            pr = []
            for dl in DEL:
                vals = [con[np.searchsorted(LZB, lines[nm][j] + dl) - 1, j] for j in rows
                        if LZB[0] < lines[nm][j] + dl < LZB[-1]]
                vals = np.array(vals, float)
                pr.append(np.nanmean(vals) if np.isfinite(vals).sum() >= 5 else np.nan)
            pr = np.array(pr)
            prof[nm] = pr
            k0 = int(np.argmin(np.abs(DEL)))
            win = np.abs(DEL) <= 0.03
            stats[nm] = dict(n_rows=int(len(rows)), contrast_on_line=float(pr[k0]),
                             best_offset_within_0p03=float(DEL[win][np.nanargmax(pr[win])]) if np.isfinite(pr[win]).any() else None,
                             peak_within_0p03=float(np.nanmax(pr[win])) if np.isfinite(pr[win]).any() else None,
                             null_mean=float(np.nanmean(pr[np.abs(DEL) > 0.05])), null_std=float(np.nanstd(pr[np.abs(DEL) > 0.05])))
            st = stats[nm]
            st["z_on_line"] = (st["contrast_on_line"] - st["null_mean"]) / st["null_std"] if st["null_std"] > 0 else None
        out["cuts"][cut] = dict(n_stars=int(m.sum()), resonances=stats)
        a = ax[i, 0]
        ims[0] = a.imshow(np.ma.masked_less_equal(H / H.max(), 0).T, origin="lower", aspect="auto", cmap="Greys", norm=LogNorm(1e-3, 1),
                          extent=[LZB[0], LZB[-1], JRB[0], JRB[-1]])
        # separatrix bands (steady bar, pendulum approximation; action_space_separatrix_bands_adopted_model.py): the resonance line
        # shifted by +-(m, l) dJ_s along lines of constant fast action (Chiba et al. 2021)
        for nm, l_, m_ in SB_RES:
            rows_ = SB[nm]
            if not len(rows_):
                continue
            rows_ = rows_[np.isfinite(rows_[:, 4])]
            lo = np.column_stack([(rows_[:, 1] - m_ * rows_[:, 4]) / L0, (rows_[:, 0] - l_ * rows_[:, 4]) / L0])
            hi = np.column_stack([(rows_[:, 1] + m_ * rows_[:, 4]) / L0, (rows_[:, 0] + l_ * rows_[:, 4]) / L0])
            col_ = dict((n_, c_) for n_, _, c_ in K.RES)[nm]
            for e in (lo, hi):                                            # maximum excursion of trapped orbits (Chiba et al. style)
                a.plot(e[:, 0], e[:, 1], "--", color=col_, lw=1.3)
        a2 = ax[i, 1]
        ims[1] = a2.imshow(con.T, origin="lower", aspect="auto", cmap="RdBu_r", vmin=-0.06, vmax=0.06, extent=[LZB[0], LZB[-1], JRB[0], JRB[-1]])
        a2.axhline(0.06, color="0.4", ls=":", lw=1.0)
        for aa in (a, a2):
            for nm, rv, col in K.RES:
                ok = np.isfinite(lines[nm]) & ((JRC > 0.02) if nm == "i4:1R" else True)
                aa.plot(lines[nm][ok], JRC[ok], "-", color=col, lw=2.0, label=nm if (i == 0 and aa is a) else None)
                oke = ok & np.isfinite(lerr[nm][0]) & np.isfinite(lerr[nm][2])
                if aa is a:                                               # measured Omega_b 16-84%: shaded on the density
                    aa.fill_betweenx(JRC[oke], lerr[nm][2][oke], lerr[nm][0][oke], color=col, alpha=0.22, lw=0)
                else:                                                     # thin edges on the contrast map (fills would bias the colours)
                    for e_ in (0, 2):
                        aa.plot(lerr[nm][e_][oke], JRC[oke], "-", color=col, lw=0.9)
            aa.set(xlim=(0.2, 1.8), ylim=(0, 0.12), xlabel=r"$L_z / L_{z,0}$", ylabel=r"$J_R / L_{z,0}$")
            aa.text(0.02, 0.96, f"$\\varpi/\\sigma_\\varpi$ > {cut}: {int(m.sum()):,} stars", transform=aa.transAxes, va="top", fontsize=12,
                    bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="0.6", lw=0.6, alpha=0.9))
        a3 = ax[i, 2]
        for nm, rv, col in K.RES:
            if nm in prof:
                a3.plot(DEL, prof[nm], "-", color=col, lw=2.0, label=f"{nm} (z = {stats[nm]['z_on_line']:+.1f})")
        a3.axvline(0, color=INK, lw=1)
        a3.axhline(0, color="0.5", lw=0.8)
        ny = 0
        for nm, rv, col in K.RES:                                         # line shift across the measured Omega_b 16-84%
            if nm in prof and shift_err.get(nm):
                yy = 0.96 - 0.045 * ny
                a3.plot(shift_err[nm], [yy, yy], "-", color=col, lw=3.0, solid_capstyle="butt", transform=a3.get_xaxis_transform())
                a3.plot([0], [yy], "|", color=col, ms=10, mew=2, transform=a3.get_xaxis_transform())
                ny += 1
        a3.set(xlabel=r"shift of the resonance line, $\Delta L_z / L_{z,0}$", ylabel=r"mean contrast along the line ($J_R/L_{z,0}$ < 0.06)",
               xlim=(DEL[0], DEL[-1]))
        a3.set_ylim(top=a3.get_ylim()[1] + 0.45 * (a3.get_ylim()[1] - a3.get_ylim()[0]))   # room for the error bars at the top
        a3.legend(fontsize=9.5, loc="lower left")
        print(f"parallax/error > {cut}: {int(m.sum()):,} stars; " + "; ".join(
            f"{nm}: on-line {st['contrast_on_line']:+.4f} (null {st['null_mean']:+.4f} +- {st['null_std']:.4f}, z {st['z_on_line']:+.1f}), "
            f"best shift within 0.03: {st['best_offset_within_0p03']:+.3f}" for nm, st in stats.items()), flush=True)
    ax[0, 0].legend(loc="upper right", fontsize=10, ncol=2)
    ax[0, 0].set_title("radius-weighted density; dashed: separatrix (maximum libration), steady bar;\n"
                       f"shaded: the resonance at the measured $\\Omega_b$ 16–84% ({oms[0]:.1f}–{oms[2]:.1f})", fontsize=13)
    ax[0, 1].set_title("contrast (unsharp mask); thin lines: $\\Omega_b$ 16–84%;\ndotted: $J_R$ limit of the test", fontsize=13)
    ax[0, 2].set_title("contrast along each line vs a shifted line;\nbars at the top: line shift over the measured $\\Omega_b$ 16–84%", fontsize=13)
    fig.colorbar(ims[0], ax=ax[:, 0], location="bottom", shrink=0.8, aspect=35, pad=0.01, label="density / max")
    fig.colorbar(ims[1], ax=ax[:, 1], location="bottom", shrink=0.8, aspect=35, pad=0.01,
                 label=r"$\log_{10} n - \log_{10}(n \ast G)$")
    fig.suptitle(f"Gaia DR4, 4 < R < 12 kpc: action-space ridges vs the adopted model's resonances ($v_c(R_0)$ = {vc0:.1f}, "
                 f"$\\Omega_b$ = {Om:.2f} km s$^{{-1}}$ kpc$^{{-1}}$, $L_{{z,0}}$ = {L0:.0f} kpc km s$^{{-1}}$)", fontsize=14)
    savefig(fig, "gaia_dr4_action_space_ridges_vs_adopted_model_resonances_parallax_cuts")
    json.dump(out, open(RESULTS_DIR / "action_space_ridges_vs_adopted_model_resonances.json", "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
