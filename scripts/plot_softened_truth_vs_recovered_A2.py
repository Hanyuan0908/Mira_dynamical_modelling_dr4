"""The bar strength the Auriga stars actually felt: A2/A0(R) of the SOFTENED potential, against the recovery. (2026-11-30)

The trial potentials are unsoftened expansions of the particles, but Arepo integrated the stars with softened gravity
(epsilon = 0.369 kpc, spline kernel of radius h = 2.8 epsilon), and Arepo's bar potential is 15-40% weaker inside
1.5 kpc (check_auriga_bar_potential_vs_arepo.py); a family rebuilt with that softening matches Arepo's at all radii
(build_softened_auriga_family.py, au17). The softened potential is exactly the Newtonian potential of the
kernel-smoothed mass, so its density is the particle mass convolved with the kernel. Here:
  softened truth   A2/A0 of the midplane density: star + gas particle mass binned on a 0.05-kpc grid (|z| < 1.2 kpc)
                   and convolved with the spline kernel by FFT, plus the model's spherical halo (dm.ini) and black hole,
                   i.e. the same total as the "truth" of the A2/A0 figure but with the baryons softened;
  model truth      A2/A0 of the trial family at bar_frac = S = 1 (unsoftened, as in the A2/A0 figure);
  recovered        the 16-84% band and median of the trial family at 300 T1-posterior draws (geometric 20-ring grid),
                   from plot_test2_g16_recovery_figures.py (results/test2_g16_axifix_bar_strength_profiles_
                   geometric20_grid.npz).
Check: for au17 the grid-convolution truth is compared with the density of the rebuilt softened family
(mock/au17_potential_softened_test).

Usage: python plot_softened_truth_vs_recovered_A2.py [--galaxies au5 au9 ...]
Output: results/softened_truth_A2_profiles.csv; figures/bar_strength_bias/auriga_A2_softened_truth_vs_recovered.png
"""
import argparse

import numpy as np
import pandas as pd
import h5py
import agama
import matplotlib.pyplot as plt

import auriga as au
from common import MOCK_DIR, RESULTS_DIR, set_style, savefig, INK, INK_2, INK_MUTED
from check_auriga_bar_potential_vs_arepo import SSD
from plot_bar_strength_profile_recovery import R_GRID, N_PHI, _RR, _PP, _PTS

EPS = 0.369
H = 2.8 * EPS
DX = 0.05
XMAX, ZMAX = 9.2, 1.2
ORANGE, ORANGE_DARK = "#d95926", "#8f3412"


def kernel_grid():
    n = int(np.ceil(H / DX))
    a = np.arange(-n, n + 1) * DX
    X, Y, Z = np.meshgrid(a, a, a, indexing="ij")
    q = np.sqrt(X ** 2 + Y ** 2 + Z ** 2) / H
    w = np.where(q < 0.5, 1 - 6 * q ** 2 + 6 * q ** 3, np.where(q < 1, 2 * (1 - q) ** 3, 0.0))
    return w / w.sum()


def softened_midplane(pos, mass):
    """Kernel-smoothed mass density [Msun/kpc^3] on the z = 0 plane of a (x, y) grid, and the grid edges."""
    nx, nz = int(round(2 * XMAX / DX)), 2 * int(round(ZMAX / DX)) + 1
    ex = np.linspace(-XMAX, XMAX, nx + 1)
    ez = (np.arange(nz + 1) - nz / 2) * DX
    k = (np.abs(pos[:, 0]) < XMAX) & (np.abs(pos[:, 1]) < XMAX) & (np.abs(pos[:, 2]) < ez[-1])
    m3, _ = np.histogramdd(pos[k], bins=(ex, ex, ez), weights=mass[k])
    from scipy.signal import fftconvolve
    sm = fftconvolve(m3, kernel_grid(), mode="same") / DX ** 3
    return sm[:, :, nz // 2], 0.5 * (ex[:-1] + ex[1:])


def a2_from_plane(rho_plane, centres, extra):
    from scipy.interpolate import RegularGridInterpolator
    f = RegularGridInterpolator((centres, centres), rho_plane, bounds_error=False, fill_value=np.nan)
    rho = f(_PTS[:, :2]).reshape(_RR.shape) + extra
    a0 = rho.mean(axis=1)
    return 2 * np.abs((rho * np.exp(-2j * _PP)).mean(axis=1)) / a0


def softened_truth(g):
    halo = int(g[2:])
    with h5py.File(MOCK_DIR / f"{g}_stars_mwframe.hdf5", "r") as f:
        fr = {k: f.attrs[k] for k in ("centre_box_kpc", "rotation")}
        ps = np.column_stack([f[k][:].astype(np.float64) for k in "xyz"])
        ms = f["mass"][:].astype(np.float64)
    snap = SSD / f"halo_{halo}" / "snapdir_127"
    gas = au.read_particles(snap, 0, ["Masses"], fr["centre_box_kpc"], 15.0, au.read_header(snap))
    pg = gas["Coordinates"].astype(np.float64) @ fr["rotation"].T
    plane, c = softened_midplane(np.vstack([ps, pg]), np.r_[ms, gas["Masses"].astype(np.float64)])
    pd_ = MOCK_DIR / f"{g}_potential"
    fixed = agama.Potential(agama.Potential(str(pd_ / "dm.ini")), agama.Potential(str(pd_ / "bh.ini")))
    return a2_from_plane(plane, c, fixed.density(_PTS).reshape(_RR.shape))


def family_a2(pot_dir, g):
    pot = agama.Potential(*[agama.Potential(str(pot_dir / n)) for n in ("dm.ini", "bh.ini", f"Au{g[2:]}_baryon_full.ini")])
    rho = pot.density(_PTS).reshape(_RR.shape)
    return 2 * np.abs((rho * np.exp(-2j * _PP)).mean(axis=1)) / rho.mean(axis=1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--galaxies", nargs="+", default=None)
    args = ap.parse_args()
    agama.setUnits(mass=1, length=1, velocity=1)
    z = np.load(RESULTS_DIR / "test2_g16_axifix_bar_strength_profiles_geometric20_grid.npz")
    done = sorted({k.rsplit("_", 1)[0] for k in z.files if k.startswith("au")}, key=lambda s: int(s[2:]))
    gals = args.galaxies or done
    if "au17" in gals and (MOCK_DIR / "au17_potential_softened_test").exists():
        a_grid = softened_truth("au17")
        a_fam = family_a2(MOCK_DIR / "au17_potential_softened_test", "au17")
        k1, k2 = np.nanargmax(a_grid), np.nanargmax(a_fam)
        print(f"check au17: softened truth by grid convolution peak {a_grid[k1]:.3f} at {R_GRID[k1]:.1f} kpc; rebuilt "
              f"softened family {a_fam[k2]:.3f} at {R_GRID[k2]:.1f} kpc; max |difference| over 0.3-8 kpc "
              f"{np.nanmax(np.abs(a_grid - a_fam)):.3f}", flush=True)
    rows, curves = [], {}
    fit = (R_GRID >= 1) & (R_GRID <= 6)
    for g in gals:
        soft = softened_truth(g)
        q, tr = z[f"{g}_q"], z[f"{g}_truth"]
        curves[g] = (soft, tr, q)
        ks, kt, km = np.nanargmax(soft), np.nanargmax(tr), np.nanargmax(q[1])
        r = dict(galaxy=g, peak_truth_unsoftened=tr[kt], R_peak_unsoftened=R_GRID[kt], peak_truth_softened=soft[ks],
                 R_peak_softened=R_GRID[ks], peak_recovered=q[1][km], R_peak_recovered=R_GRID[km],
                 err_vs_unsoftened_pct=100 * (q[1][km] / tr[kt] - 1), err_vs_softened_pct=100 * (q[1][km] / soft[ks] - 1),
                 inside_vs_unsoftened=np.mean((q[0][fit] <= tr[fit]) & (tr[fit] <= q[2][fit])),
                 inside_vs_softened=np.mean((q[0][fit] <= soft[fit]) & (soft[fit] <= q[2][fit])))
        rows.append(r)
        print(f"{g:5s} peak A2/A0: truth unsoftened {r['peak_truth_unsoftened']:.3f} at {r['R_peak_unsoftened']:.1f}, "
              f"softened {r['peak_truth_softened']:.3f} at {r['R_peak_softened']:.1f}, recovered {r['peak_recovered']:.3f} "
              f"at {r['R_peak_recovered']:.1f} kpc -> error {r['err_vs_unsoftened_pct']:+.0f}% vs unsoftened, "
              f"{r['err_vs_softened_pct']:+.0f}% vs softened; truth inside the band over 1-6 kpc: "
              f"{100 * r['inside_vs_unsoftened']:.0f}% -> {100 * r['inside_vs_softened']:.0f}%", flush=True)
    t = pd.DataFrame(rows)
    t.to_csv(RESULTS_DIR / "softened_truth_A2_profiles.csv", index=False)
    print(f"mean peak error: {t.err_vs_unsoftened_pct.mean():+.1f}% vs unsoftened, {t.err_vs_softened_pct.mean():+.1f}% "
          f"vs softened; truth inside the band over 1-6 kpc: {100 * t.inside_vs_unsoftened.mean():.0f}% -> "
          f"{100 * t.inside_vs_softened.mean():.0f}%")
    set_style()
    nc = 4
    nr = int(np.ceil(len(gals) / nc))
    fig, AX = plt.subplots(nr, nc, figsize=(3.6 * nc, 2.9 * nr + 1.0), sharex=True, squeeze=False)
    for i, g in enumerate(gals):
        ax = AX[i // nc][i % nc]
        soft, tr, q = curves[g]
        ax.fill_between(R_GRID, q[0], q[2], color=ORANGE, alpha=0.35, lw=0)
        ax.plot(R_GRID, q[1], color=ORANGE_DARK, lw=1.6)
        ax.plot(R_GRID, tr, color=INK_MUTED, lw=1.6, ls="--")
        ax.plot(R_GRID, soft, color=INK, lw=2.0)
        ax.axvline(6.0, color=INK_MUTED, lw=0.8, ls=(0, (2, 3)))
        r = t.set_index("galaxy").loc[g]
        ax.set_title(f"Auriga {g[2:]}", fontsize=10, color=INK)
        ax.text(0.97, 0.95, f"peak vs softened truth {r.err_vs_softened_pct:+.0f}%\n(vs unsoftened {r.err_vs_unsoftened_pct:+.0f}%)",
                transform=ax.transAxes, ha="right", va="top", fontsize=8, color=INK_2)
        ax.set(xlim=(R_GRID[0], R_GRID[-1]), ylim=(0, 1.12 * np.nanmax(np.r_[tr, soft, q[2]])))
        ax.tick_params(top=False, right=False, labelsize=8)
    for j in range(len(gals), nr * nc):
        AX[j // nc][j % nc].axis("off")
    for j in range(min(nc, len(gals))):
        last = AX[max(r_ for r_ in range(nr) if r_ * nc + j < len(gals))][j]
        last.set_xlabel("R [kpc]")
        last.xaxis.set_tick_params(labelbottom=True)
    for j in range(nr):
        AX[j][0].set_ylabel(r"$A_2/A_0$ (midplane density)")
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    fig.legend([Line2D([], [], color=INK, lw=2.0), Line2D([], [], color=INK_MUTED, lw=1.6, ls="--"),
                Patch(color=ORANGE, alpha=0.35), Line2D([], [], color=ORANGE_DARK, lw=1.6)],
               ["truth with Arepo's softening (what the stars felt)", "truth as modelled (unsoftened trial potential)",
                "recovered 16–84% (geometric 20-ring grid, T1)", "recovered median"],
               loc="upper center", ncol=2, fontsize=9.5, bbox_to_anchor=(0.5, 1.0))
    fig.suptitle(" ", fontsize=4)
    fig.tight_layout(rect=(0, 0, 1, 1 - 0.75 / (2.9 * nr + 1.0)))
    savefig(fig, "bar_strength_bias/auriga_A2_softened_truth_vs_recovered")


if __name__ == "__main__":
    main()
