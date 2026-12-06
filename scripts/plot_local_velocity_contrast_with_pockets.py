"""Local velocity space as a DENSITY CONTRAST with the resonance trapping regions of our fitted bars (user, 2026-12-06: "the pockets
are made by integrating test particles ... the background is the +-v_R asymmetry ... so the patterns are not the same thing. If we
just plot the v_R, v_phi space in the solar neighbourhood and take the contrast map, can we see them clearer and get them aligned?").

What is plotted:
  pockets  (resonance_separatrices_gaia_dr4.py): a regular grid of present-day velocities at the Sun, each integrated 4 Gyr in the
           fitted barred potential at constant Omega_b; a grid point is TRAPPED by a resonance if its slow angle librates. A pocket
           marks where a trapped orbit can be today -- not how many stars are there.
  density contrast  log10 n - log10 (n smoothed with a Gaussian of 15 km/s), n = Gaia DR4 counts in (v_R, L_z/R0), 5 km/s bins; the
           moving groups (trapped or otherwise) appear as positive contrast.
  antisymmetric part  n(v_R) - n(-v_R), positive part (as before; Dillamore et al. 2025).
Volumes (standard solar frame, from local_<model>.npz of resonance_check_gaia_dr4.py):
  Dillamore et al. volume: |R - R0| < 1 kpc, |phi - phi_sun| < pi/12, |z| < 2 kpc, parallax/error > 10   (30.8 M stars)
  classic local sample: heliocentric distance < 300 pc, parallax/error > 5 (from the d < 1.5 kpc disc sample)
Usage: python plot_local_velocity_contrast_with_pockets.py -> figures/gaia_dr4_local_velocity_space_density_contrast_with_trapping_regions.png
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from scipy.ndimage import gaussian_filter

import resonance_check_gaia_dr4 as rc
from resonance_separatrices_gaia_dr4 import RESONANCES
from common import RESULTS_DIR, set_style, savefig

COLS = {"CR": rc.RES[0][2], "4:1 OLR": rc.RES[2][2], "OLR": rc.RES[1][2], "1:1": rc.RES[3][2]}
DV = 5.0
BINS = (np.arange(-300, 300.01, DV), np.arange(-100, 380.01, DV))


def contrast(h, sig_kms=15.0):
    return np.log10(h + 1.0) - np.log10(gaussian_filter(h, sig_kms / DV) + 1.0)


def main():
    set_style()
    fig, ax = plt.subplots(2, 3, figsize=(24, 14.5), layout="constrained")
    for row, k in enumerate(rc.MODELS):
        mo = rc.MODELS[k]
        f = np.load(rc.DIR / f"local_{k}.npz")
        c = list(f["cols"])
        z = np.load(RESULTS_DIR / f"resonance_separatrices_gaia_dr4_{k}.npz")
        H, D = f["halo"], f["disc"]
        dsun = np.sqrt((D[:, 0] + mo["R0"]) ** 2 + D[:, 1] ** 2 + (D[:, 2] - rc.Z_SUN) ** 2)
        L = D[dsun < 0.3]
        h1, _, _ = np.histogram2d(H[:, c.index("vR")], H[:, c.index("Lz")] / mo["R0"], bins=BINS)
        h2, _, _ = np.histogram2d(L[:, c.index("vR")], L[:, c.index("Lz")] / mo["R0"], bins=BINS)
        ext = [BINS[0][0], BINS[0][-1], BINS[1][0], BINS[1][-1]]
        panels = [(contrast(h1), h1, f"density contrast, Dillamore et al. volume ({len(H):,} stars)"),
                  (contrast(h2), h2, f"density contrast, within 300 pc ({len(L):,} stars)"),
                  (None, h1, "antisymmetric part n(v_R) − n(−v_R), Dillamore et al. volume")]
        for col, (img, h, title) in enumerate(panels):
            a = ax[row, col]
            if img is not None:
                im = a.imshow(np.ma.masked_where(h < 3, img).T, origin="lower", extent=ext, aspect="auto", cmap="RdBu_r", vmin=-0.25, vmax=0.25)
                fig.colorbar(im, ax=a, shrink=0.85, label="log10 n − log10 (n ∗ Gaussian 15 km/s)")
            else:
                A = np.clip(rc.antisym(h), 0, None)
                im = a.imshow(np.ma.masked_equal(A, 0).T, origin="lower", extent=ext, aspect="auto", cmap="Greys", norm=LogNorm(1, max(A.max(), 2)))
                fig.colorbar(im, ax=a, shrink=0.85, label="n(v_R) − n(−v_R), positive part")
            VR, VP = np.meshgrid(z["vR"], z["vphi"], indexing="ij")
            for name in RESONANCES:
                key = name.replace(":", "to").replace(" ", "_")
                a.contour(VR, VP, z[key].astype(float), levels=[0.5], colors=[COLS[name]], linewidths=1.5)
                a.plot([], [], color=COLS[name], label=f"{name} trapping region")
            a.set(xlabel="v_R [km/s]", ylabel="L_z / R0 [km/s] (= v_φ at the Sun)", xlim=(BINS[0][0], BINS[0][-1]), ylim=(BINS[1][0], BINS[1][-1]))
            a.set_title(f"{mo['label']}: Ω_b = {mo['Omega']:g}\n{title}", fontsize=9.5)
            a.legend(frameon=False, fontsize=7.5, loc="lower left")
    fig.suptitle("Gaia DR4 local velocity space, standard solar frame: density contrast and v_R asymmetry, with the trapping regions of our fitted bars "
                 "(regular velocity grid at the Sun, 4 Gyr in the barred potential, constant Ω_b; trapped = slow angle librates)", fontsize=11, x=0.01, ha="left")
    savefig(fig, "gaia_dr4_local_velocity_space_density_contrast_with_trapping_regions")


if __name__ == "__main__":
    main()


def zoom_disc():
    """Second figure, zoomed on the disc moving groups within 300 pc with fine bins (2 km/s): log density, a small-scale contrast
    (Gaussian 6 km/s, so the velocity ellipsoid's steep edges do not dominate) and the antisymmetric part, with the pockets."""
    global DV
    set_style()
    dv = 2.0
    bins = (np.arange(-160, 160.01, dv), np.arange(120, 330.01, dv))
    ext = [bins[0][0], bins[0][-1], bins[1][0], bins[1][-1]]
    fig, ax = plt.subplots(2, 3, figsize=(24, 14), layout="constrained")
    for row, k in enumerate(rc.MODELS):
        mo = rc.MODELS[k]
        f = np.load(rc.DIR / f"local_{k}.npz")
        c = list(f["cols"])
        z = np.load(RESULTS_DIR / f"resonance_separatrices_gaia_dr4_{k}.npz")
        D = f["disc"]
        dsun = np.sqrt((D[:, 0] + mo["R0"]) ** 2 + D[:, 1] ** 2 + (D[:, 2] - rc.Z_SUN) ** 2)
        L = D[dsun < 0.3]
        h, _, _ = np.histogram2d(L[:, c.index("vR")], L[:, c.index("Lz")] / mo["R0"], bins=bins)
        con = np.log10(h + 1.0) - np.log10(gaussian_filter(h, 6.0 / dv) + 1.0)
        A = rc.antisym(h)
        imgs = [(np.ma.masked_equal(h, 0), "Greys", LogNorm(1, h.max()), "stars per 2 × 2 km/s", "log density"),
                (np.ma.masked_where(h < 3, con), "RdBu_r", None, "log10 n − log10 (n ∗ Gaussian 6 km/s)", "small-scale density contrast"),
                (np.ma.masked_where(h + h[::-1, :] < 10, A / np.sqrt(np.maximum(h + h[::-1, :], 1))), "RdBu_r", None,
                 "[n(v_R) − n(−v_R)] / √(n(v_R) + n(−v_R))  (Poisson z)", "v_R asymmetry (red: excess at this v_R)")]
        for col, (img, cmap, norm, lab, title) in enumerate(imgs):
            a = ax[row, col]
            kw = dict(norm=norm) if norm is not None else dict(vmin=-0.12 if col == 1 else -8, vmax=0.12 if col == 1 else 8)
            im = a.imshow(img.T, origin="lower", extent=ext, aspect="auto", cmap=cmap, **kw)
            fig.colorbar(im, ax=a, shrink=0.85, label=lab)
            VR, VP = np.meshgrid(z["vR"], z["vphi"], indexing="ij")
            for name in RESONANCES:
                key = name.replace(":", "to").replace(" ", "_")
                a.contour(VR, VP, z[key].astype(float), levels=[0.5], colors=[COLS[name]], linewidths=1.6)
                a.plot([], [], color=COLS[name], label=f"{name} trapping region")
            a.set(xlabel="v_R [km/s]", ylabel="L_z / R0 [km/s] (= v_φ at the Sun)", xlim=ext[:2], ylim=ext[2:])
            a.set_title(f"{mo['label']}: Ω_b = {mo['Omega']:g}\n{title}, within 300 pc ({len(L):,} stars)", fontsize=9.5)
            a.legend(frameon=False, fontsize=7.5, loc="upper left")
    fig.suptitle("Gaia DR4 disc moving groups within 300 pc (standard solar frame, 2 km/s bins) with the trapping regions of our fitted bars",
                 fontsize=11, x=0.01, ha="left")
    savefig(fig, "gaia_dr4_disc_moving_groups_300pc_with_trapping_regions")


if __name__ == "__main__":
    zoom_disc()
