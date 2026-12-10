"""Remake of Kawata et al. (2021, MNRAS 508, 728; arXiv:2012.05890) "Galactic bar resonances inferred from kinematically hot stars in
Gaia EDR3" with Gaia DR4 and the resonances of our two FINAL bar fits (user, 2026-12-09: "For the solar neighbourhood, check if you
can make the plots in Kawata et al. 2021 to explain all the signatures we see").

Their recipe (Sect. 3): Gaia RVS stars, RUWE < 1.4, parallax/error > 4, distance 1 / parallax (zero-point corrected); R0 8.178 kpc,
z_sun 20.8 pc; actions and frequencies with AGAMA in an axisymmetric potential, normalised by L_z,0 = R0 v_c(R0) (and Omega_0 =
v_c(R0) / R0); stars at 4 < R < 12 kpc weighted so that the weighted number per radius is constant (64 radial bins, w = max N / N(R)).
Figures: (Fig. 5) L_z - J_R, radius-weighted, with resonance lines; (Fig. 6) KDE of L_z for 0.03 < J_R / L_z,0 < 0.1 (hot) and
0.01 < J_R / L_z,0 < 0.02 (cold), Epanechnikov kernel 0.03 L_z,0, with resonance bands; (Fig. 7) L_z - J_z of the hot stars and the KDE
of L_z for 0.005 < J_z / L_z,0 < 0.02. Resonances Omega_b = Omega_phi + (l/m) Omega_R: inner 4:1 (l/m = -1/4), CR (0), 4:1 (1/4),
OLR (1/2), 4:3 (3/4), 1:1 (1). Their finding: peaks at i4:1R, 4:1R, OLR, 4:3R and a DIP at CR for Omega_b ~ 1.16 Omega_0 (~34), or
(CR, 4:1R, OLR, 4:3R, 1:1R) for 1.45 Omega_0 (~42), in MWPotential2014.
Here: Gaia DR4 RV sample (gaia_dr4_rv_sample_query.py: DR4 RV and (parallax - tentative_parallax_bias)/error > 5, so our cut is > 5,
not 4), all_source_astrometry, RUWE < 1.4; the standard solar frame (R0 8.178, v_sun (11.1, 247.4, 7.25), z_sun 20.8 pc); the radius
weighting is applied by DRAWING at most N_PER_BIN stars per radial bin and giving each bin the same total weight (statistically the same
as Kawata's w = max N / N(R), and it keeps the action computation affordable). Potentials: the azimuthally averaged member of each
family; Omega_b = our final fits (Hunter+24 32.94, Sormani+22 35.04 km/s/kpc).
Resonance bands for a J_R range: the L_z where the binned median of r = (Omega_b - Omega_phi) / Omega_R crosses l/m, between the two
ends of the J_R range (the lines have negative slopes).
Usage: python kawata2021_action_space_resonances_gaia_dr4.py --extract   (two passes over the parquet chunks; actions in both potentials)
       python kawata2021_action_space_resonances_gaia_dr4.py --plot
Output: $MIRA_DR4_RUNS/kawata2021_action_space/sample.npz; figures/kawata2021_style_*_<model>_final_fit.png;
        results/kawata2021_action_space_resonances_gaia_dr4.txt
"""
import argparse
import os
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
import agama

import observe
import resonance_check_gaia_dr4 as rc
import solar_neighbourhood_resonances_test_particles as tp
from common import RESULTS_DIR, set_style, savefig, INK, INK_2

agama.setUnits(mass=1, length=1, velocity=1)
OUT = Path(os.environ.get("MIRA_DR4_RUNS", Path.home() / "mira_dr4_runs")) / "kawata2021_action_space"
R_EDGES = np.linspace(4.0, 12.0, 65)                     # Kawata: 64 radial bins over 4 < R < 12
N_PER_BIN = 150_000
COLS = ["ra", "dec", "parallax", "tentative_parallax_bias", "parallax_error", "pmra", "pmdec", "radial_velocity", "ruwe", "astrometry_origin"]
RES = [("i4:1R", -0.25, "#3b6fb6"), ("CR", 0.0, "#2bb3c0"), ("4:1R", 0.25, "#e8892b"), ("OLR", 0.5, "#c0392b"), ("4:3R", 0.75, "#2a9d5c"),
       ("1:1R", 1.0, "#7f7f7f")]


def chunk_xv(p, return_poe=False):
    d = pq.read_table(p, columns=COLS).to_pandas()
    pc = d.parallax - d.tentative_parallax_bias
    m = (d.astrometry_origin == "all_source_astrometry") & (d.ruwe < 1.4) & (pc / d.parallax_error > 5) & (pc > 0)
    d, pc = d[m], pc[m].values
    l, b, pml, pmb = agama.transformCelestialCoords(agama.fromICRStoGalactic, np.radians(d.ra.values), np.radians(d.dec.values),
                                                   d.pmra.values, d.pmdec.values)
    observe.FRAME = dict(galcen_distance=rc.STANDARD_FRAME["R0"], z_sun=rc.Z_SUN, galcen_v_sun=rc.STANDARD_FRAME["vsun"])
    xv = np.column_stack(observe.to_galactocentric(np.degrees(l), np.degrees(b), 1.0 / pc, pml, pmb, d.radial_velocity.values))
    poe = (pc / d.parallax_error.values).astype(np.float32)
    ok = np.isfinite(xv).all(1)
    return (xv[ok], poe[ok]) if return_poe else xv[ok]


def extract():
    OUT.mkdir(parents=True, exist_ok=True)
    parts = sorted(rc.DIR.glob("chunk_*.parquet"))
    counts = np.zeros(len(R_EDGES) - 1)
    for p in parts:                                               # pass 1: stars per radial bin
        xv = chunk_xv(p)
        counts += np.histogram(np.hypot(xv[:, 0], xv[:, 1]), bins=R_EDGES)[0]
    prob = np.minimum(1.0, N_PER_BIN / np.maximum(counts, 1))
    print("pass 1: stars per bin min / median / max", counts.min(), np.median(counts), counts.max(), flush=True)
    rng = np.random.default_rng(11)
    keep, keep_poe = [], []
    for p in parts:                                               # pass 2: draw at most N_PER_BIN per bin
        xv, poe = chunk_xv(p, return_poe=True)
        R = np.hypot(xv[:, 0], xv[:, 1])
        ib = np.digitize(R, R_EDGES) - 1
        ok = (ib >= 0) & (ib < len(counts))
        sel = ok & (rng.random(len(R)) < prob[np.clip(ib, 0, len(counts) - 1)])
        keep.append(xv[sel])
        keep_poe.append(poe[sel])
    xv = np.vstack(keep)
    poe = np.concatenate(keep_poe)                                 # parallax S/N, for stricter cuts (draw is uniform in poe within a bin)
    R = np.hypot(xv[:, 0], xv[:, 1])
    ib = np.digitize(R, R_EDGES) - 1
    n_drawn = np.bincount(ib, minlength=len(counts)).astype(float)
    w = 1.0 / n_drawn[ib]                                          # each radial bin carries the same total weight (Kawata)
    out = dict(xv=xv.astype(np.float32), w=w, counts=counts, n_drawn=n_drawn, poe=poe)
    for k in tp.FITS:
        pot = tp.axi_potential(k)
        af = agama.ActionFinder(pot)
        act, fr = af(xv, actions=True, frequencies=True)
        out[f"Jr_{k}"], out[f"Jz_{k}"], out[f"Lz_{k}"] = act[:, 0], act[:, 1], -act[:, 2]     # prograde L_z > 0
        out[f"OmR_{k}"], out[f"Omphi_{k}"] = fr[:, 0], -fr[:, 2]
        out[f"vc0_{k}"] = float(np.sqrt(-pot.force([rc.STANDARD_FRAME["R0"], 0, 0])[0] * rc.STANDARD_FRAME["R0"]))
        print(f"{k}: actions for {len(xv):,} stars", flush=True)
    np.savez(OUT / "sample.npz", **out)
    print(f"saved {len(xv):,} stars (of {counts.sum():,.0f} at 4 < R < 12) -> {OUT / 'sample.npz'}", flush=True)


def epanechnikov_kde(x, w, grid, h):
    out = np.zeros_like(grid)
    for i in range(0, len(x), 200000):
        u = (grid[:, None] - x[None, i:i + 200000]) / h
        out += (np.clip(1 - u ** 2, 0, None) * w[None, i:i + 200000]).sum(1)
    return out * 0.75 / h / w.sum()


def resonance_Lz(Lz, Jr, r, w, lzb, jrb, rv):
    """L_z where the binned median of r crosses rv, per J_R bin (nan if no crossing)."""
    out = np.full(len(jrb) - 1, np.nan)
    for j in range(len(jrb) - 1):
        m = (Jr >= jrb[j]) & (Jr < jrb[j + 1]) & np.isfinite(r)
        if m.sum() < 200:
            continue
        idx = np.digitize(Lz[m], lzb) - 1
        med = np.array([np.median(r[m][idx == i]) if (idx == i).sum() >= 20 else np.nan for i in range(len(lzb) - 1)])
        lc = 0.5 * (lzb[1:] + lzb[:-1])
        s = np.flatnonzero(np.isfinite(med[:-1]) & np.isfinite(med[1:]) & (np.sign(med[:-1] - rv) != np.sign(med[1:] - rv)))
        if len(s):
            i = s[0]
            out[j] = lc[i] + (rv - med[i]) * (lc[i + 1] - lc[i]) / (med[i + 1] - med[i])
    return out


def resonance_Lz_nearest(Lz, Jr, r, lzb, jrb, rv, ref):
    """As resonance_Lz, but per J_R bin the crossing NEAREST to ref (the median-Omega_b line) instead of the first one: the median of r
    can cross a value more than once (e.g. near the data's inner edge), and the first crossing then belongs to a different structure."""
    out = np.full(len(jrb) - 1, np.nan)
    lc = 0.5 * (lzb[1:] + lzb[:-1])
    for j in range(len(jrb) - 1):
        if not np.isfinite(ref[j]):
            continue
        m = (Jr >= jrb[j]) & (Jr < jrb[j + 1]) & np.isfinite(r)
        if m.sum() < 200:
            continue
        idx = np.digitize(Lz[m], lzb) - 1
        med = np.array([np.median(r[m][idx == i]) if (idx == i).sum() >= 20 else np.nan for i in range(len(lzb) - 1)])
        s = np.flatnonzero(np.isfinite(med[:-1]) & np.isfinite(med[1:]) & (np.sign(med[:-1] - rv) != np.sign(med[1:] - rv)))
        if len(s):
            c = lc[s] + (rv - med[s]) * (lc[s + 1] - lc[s]) / (med[s + 1] - med[s])
            out[j] = c[np.argmin(np.abs(c - ref[j]))]
    return out


def resonance_lines_with_error(Lz, Jr, OmPhi, OmR, w, lzb, jrb, omegas):
    """{resonance: array (len(omegas), n_JR)}: the resonance L_z per J_R bin at each Omega_b in omegas (the 16/50/84% of the fit,
    tp.omega_interval) -- the measurement error drawn as a band on every resonance plot (user, 2026-12-09). The median line is
    resonance_Lz (unchanged); each edge line takes, per J_R bin, the crossing nearest to the median line; an edge further from it than
    max(0.05, 3 x the expected shift L_z |dOmega| / Omega) (L_z,res ~ 1 / Omega_b) is an edge artefact and is masked (a fixed 0.1 cut
    removed Sormani+22's genuine lower CR edge: its 16% value is 3.2 below the median, a ~0.09 L_z,0 shift)."""
    mid = len(omegas) // 2
    rs = [(Om - OmPhi) / OmR for Om in omegas]
    out = {}
    for nm, rv, _ in RES:
        ref = resonance_Lz(Lz, Jr, rs[mid], w, lzb, jrb, rv)
        v = np.array([ref if i == mid else resonance_Lz_nearest(Lz, Jr, rs[i], lzb, jrb, rv, ref) for i in range(len(omegas))])
        for i in range(len(omegas)):
            if i != mid:
                thr = np.maximum(0.05, 3.0 * np.abs(ref) * abs(omegas[i] - omegas[mid]) / omegas[mid])
                v[i][~np.isfinite(ref) | (np.abs(v[i] - ref) > thr)] = np.nan
        out[nm] = v
    return out


def plot():
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    set_style()
    z = np.load(OUT / "sample.npz")
    w = z["w"]
    lines = []
    for k in tp.FITS:
        if f"Lz_{k}" not in z.files:
            continue
        Om = tp.fit(k)["Omega"]
        oms = tp.omega_interval(k)                                     # 16 / 50 / 84 % of the fit
        vc0 = float(z[f"vc0_{k}"])
        R0 = rc.STANDARD_FRAME["R0"]
        L0, Om0 = R0 * vc0, vc0 / R0
        Lz, Jr, Jz = z[f"Lz_{k}"] / L0, z[f"Jr_{k}"] / L0, z[f"Jz_{k}"] / L0
        lzb, jrb = np.linspace(0.2, 1.8, 161), np.linspace(0, 0.12, 49)
        res_err = resonance_lines_with_error(Lz, Jr, z[f"Omphi_{k}"], z[f"OmR_{k}"], w, lzb, jrb, oms)
        res_lines = {nm: v[1] for nm, v in res_err.items()}
        jc = 0.5 * (jrb[1:] + jrb[:-1])
        # ---- Fig. 5: L_z - J_R, radius weighted ----
        fig, ax = plt.subplots(1, 1, figsize=(9, 6.2), layout="constrained")
        H = np.histogram2d(Lz, Jr, bins=(lzb, jrb), weights=w)[0]
        im = ax.imshow(np.ma.masked_less_equal(H / H.max(), 0).T, origin="lower", aspect="auto", cmap="Greys", norm=LogNorm(1e-3, 1),
                       extent=[lzb[0], lzb[-1], jrb[0], jrb[-1]])
        fig.colorbar(im, ax=ax, label="radius-weighted density / max")
        for nm, rv, col in RES:
            ax.plot(res_lines[nm], jc, "-", color=col, lw=2.0, label=nm)
            ok = np.isfinite(res_err[nm][0]) & np.isfinite(res_err[nm][2])
            ax.fill_betweenx(jc[ok], res_err[nm][2][ok], res_err[nm][0][ok], color=col, alpha=0.22, lw=0)
        ax.set(xlabel=r"$L_z / L_{z,0}$", ylabel=r"$J_R / L_{z,0}$", xlim=(0.2, 1.8), ylim=(0, 0.12))
        ax.legend(loc="upper right", fontsize=11)
        ax.set_title(f"Gaia DR4, 4 < R < 12 kpc, radius-weighted; {tp.FITS[k]['label']} final fit, $\\Omega_b$ = {Om:.1f} = {Om / Om0:.2f} $\\Omega_0$\n"
                     f"shaded: the resonance at the measured $\\Omega_b$ 16–84% ({oms[0]:.1f}–{oms[2]:.1f})", fontsize=12)
        savefig(fig, f"kawata2021_style_angular_momentum_radial_action_gaia_dr4_{k}_final_fit")
        plt.close(fig)
        # ---- Fig. 6 and 7: L_z KDEs of hot / cold stars, and L_z - J_z of hot stars ----
        grid = np.linspace(0.2, 1.8, 801)
        sels = [("hot: $0.03 < J_R/L_{z,0} < 0.1$", (Jr > 0.03) & (Jr < 0.1)),
                ("cold: $0.01 < J_R/L_{z,0} < 0.02$", (Jr > 0.01) & (Jr < 0.02)),
                ("hot and $0.005 < J_z/L_{z,0} < 0.02$", (Jr > 0.03) & (Jr < 0.1) & (Jz > 0.005) & (Jz < 0.02))]
        fig, ax = plt.subplots(len(sels) + 1, 1, figsize=(10, 4.0 * (len(sels) + 1)), layout="constrained",
                               gridspec_kw=dict(height_ratios=[1] * len(sels) + [1.3]))
        for a, (lab, m) in zip(ax, sels):
            kde = epanechnikov_kde(Lz[m], w[m], grid, 0.03)
            a.plot(grid, kde, color=INK, lw=2.0)
            jr_lo, jr_hi = (0.03, 0.1) if "hot" in lab else (0.01, 0.02)
            mband = (jc > jr_lo) & (jc < jr_hi)
            for nm, rv, col in RES:
                v = res_lines[nm][mband]
                v = v[np.isfinite(v)]
                ve = res_err[nm][[0, 2]][:, mband]
                ve = ve[np.isfinite(ve)]
                if len(ve):
                    a.axvspan(ve.min(), ve.max(), color=col, alpha=0.10, lw=0)
                if len(v):
                    a.axvspan(v.min(), v.max(), color=col, alpha=0.25, lw=0)
                    lines.append(f"{k} {lab.split(':')[0]}: {nm} band L_z/L_z0 {v.min():.3f}-{v.max():.3f}; with the Omega_b 16-84% "
                                 f"{np.min(np.append(ve, v)):.3f}-{np.max(np.append(ve, v)):.3f}")
            pk = grid[1:-1][(kde[1:-1] > kde[:-2]) & (kde[1:-1] > kde[2:])]
            dp = grid[1:-1][(kde[1:-1] < kde[:-2]) & (kde[1:-1] < kde[2:])]
            lines.append(f"{k} {lab}: {int(m.sum()):,} stars; KDE peaks at L_z/L_z0 {np.round(pk, 3).tolist()}; dips at {np.round(dp, 3).tolist()}")
            a.set(xlim=(0.2, 1.8), ylabel="weighted KDE", xlabel=r"$L_z / L_{z,0}$")
            a.set_title(lab, fontsize=12)
        for nm, rv, col in RES:
            ax[0].axvspan(np.nan, np.nan, color=col, alpha=0.25, label=nm)
        ax[0].legend(loc="upper right", ncol=3, fontsize=10)
        m = (Jr > 0.03) & (Jr < 0.1)
        jzb = np.linspace(0, 0.05, 51)
        Hz = np.histogram2d(Lz[m], Jz[m], bins=(lzb, jzb), weights=w[m])[0]
        im = ax[-1].imshow(np.ma.masked_less_equal(Hz / Hz.max(), 0).T, origin="lower", aspect="auto", cmap="Greys", norm=LogNorm(1e-3, 1),
                           extent=[lzb[0], lzb[-1], jzb[0], jzb[-1]])
        ax[-1].axhspan(0.005, 0.02, color="#e377c2", alpha=0.15, lw=0)
        fig.colorbar(im, ax=ax[-1], label="radius-weighted density / max", location="right")
        ax[-1].set(xlim=(0.2, 1.8), xlabel=r"$L_z / L_{z,0}$", ylabel=r"$J_z / L_{z,0}$")
        ax[-1].set_title(r"hot stars ($0.03 < J_R/L_{z,0} < 0.1$); pink: the $J_z$ range of the panel above", fontsize=12)
        fig.suptitle(f"As Kawata et al. (2021) Figs. 6-7: Gaia DR4, {tp.FITS[k]['label']} final fit, $\\Omega_b$ = {Om:.1f} km s$^{{-1}}$ kpc$^{{-1}}$ "
                     f"= {Om / Om0:.2f} $\\Omega_0$ ($L_{{z,0}}$ = {L0:.0f} kpc km s$^{{-1}}$)\ndark: resonance band over the $J_R$ range at the median "
                     f"$\\Omega_b$; light: extended by the measured $\\Omega_b$ 16–84% ({oms[0]:.1f}–{oms[2]:.1f})", fontsize=13)
        savefig(fig, f"kawata2021_style_angular_momentum_distribution_of_hot_stars_gaia_dr4_{k}_final_fit")
        plt.close(fig)
    with open(RESULTS_DIR / "kawata2021_action_space_resonances_gaia_dr4.txt", "w") as fo:
        for s in lines:
            print(s)
            fo.write(s + "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--extract", action="store_true")
    ap.add_argument("--plot", action="store_true")
    a = ap.parse_args()
    if a.extract:
        extract()
    if a.plot:
        plot()


if __name__ == "__main__":
    main()
