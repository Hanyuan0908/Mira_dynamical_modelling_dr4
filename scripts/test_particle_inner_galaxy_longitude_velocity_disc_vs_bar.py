"""Expected longitude - radial velocity (l - RV) plane of the inner Galaxy seen from the Sun: a pure disc population against a
disc + bar population, from a small test-particle simulation (user, 2026-12-08: "Run a fast simulation to show me the expected l-RV plane of
a pure disk population and a disk+bar population at the inner Galaxy viewed at the Sun with bar oriented like the Milky Way. Just run small
scale test-particle simulation").

Potential: the project's Milky Way family, Sormani+22 (spherical halo), through potential_family.make_potential(galaxy="sormani22"):
  fixed + baryon_axi + bar_frac(t) [baryon_full rotated by psi(t) - baryon_axi], S = 1, psi(t) = psi0 + OMEGA_B t.
  The bar is the published one (bar_frac 1, S 1); OMEGA_B = 35 km/s/kpc (our DR4 Mira posterior median, 34.9; Sormani+22 use 37.5).
Tracers: N disc particles sampled in equilibrium in the axisymmetrised potential (bar_frac = 0) from agama's QuasiIsothermal DF: R_disk 2.6 kpc,
  H_disk 0.3 kpc, sigma_R = SIGR0 exp(-R / R_SIGR).
  pure disc : the initial conditions (an equilibrium of the axisymmetric potential), each turned by N_SNAP random angles about z (exact for an
              axisymmetric equilibrium; multiplies the samples like the snapshot stack of the barred case).
  disc + bar: the same particles integrated while the bar grows smoothly (Dehnen 2000 polynomial) from 0 over T_GROW, then at full strength;
              N_SNAP snapshots over the last T_STACK, each turned so the bar is BAR_DEG from the Sun - GC line with its near end at l > 0.
Frame (this script): rotation counterclockwise seen from +z (L_z > 0, OMEGA_B > 0), Sun at (-R0, 0, Z_SUN), so l = 90 deg is -y, the bar's
  far end at x > 0, y > 0 (l < 0). R0 8.178 kpc, Sun's velocity relative to the GC (U, V, W) = (11.1, v_c(R0) + 12.24, 7.25) km/s with the
  model's own v_c(R0) (the standard frame's peculiar motion; Schoenrich+10). RV = heliocentric line-of-sight velocity.
Selection plotted: Galactocentric R < R_INNER kpc, |z| < 3 kpc (as the Mira maps), |l| <= 40 deg.
Outputs:
  data/test_particles_sormani22_inner_galaxy_longitude_velocity.npz  (l, b, RV, R, z of the selected samples, both populations)
  figures/test_particles_sormani22_inner_galaxy_longitude_velocity_pure_disc_vs_disc_and_bar.{png,pdf}
symmetry (user, 2026-12-08: "So is l-RV curve also symmetric about l even if there is a bar? If we limit to the near-side of the bar, will we
  see an asymmetry ..."): <v_GSR>(+l) against -<v_GSR>(-l) in 2-deg |l| bins, all samples / near side (x < 0) / far side (x > 0); v_GSR
  removes the Sun's motion (heliocentric RV is not antisymmetric even for a disc: -2 U cos l). The pure disc is the null test.
  -> figures/test_particles_sormani22_inner_galaxy_galactocentric_velocity_vs_longitude_symmetry_near_and_far_side.{png,pdf}
Run: python scripts/test_particle_inner_galaxy_longitude_velocity_disc_vs_bar.py run [--n N] | plot | symmetry
"""
import argparse
import time

import agama
import numpy as np
import matplotlib.pyplot as plt

from common import DATA_DIR, INK, INK_2, ACCENT, CMAP_SEQ_W, set_style, savefig
from potential_family import make_potential, load_axi, TIME_UNIT_GYR, ORBIT_KW

agama.setUnits(mass=1, length=1, velocity=1)
GAL = "sormani22"
OMEGA_B, BAR_DEG = 35.0, 27.0
R0, Z_SUN, U_SUN, V_PEC, W_SUN = 8.178, 0.0208, 11.1, 12.24, 7.25
SIGR0, R_SIGR = 100.0, 10.0
T_GROW, T_TOT, T_STACK = 1.0 / TIME_UNIT_GYR, 2.0 / TIME_UNIT_GYR, 1.0 / TIME_UNIT_GYR   # 1 Gyr growth, 2 Gyr in all, stack the last 1 Gyr
N_SNAP, CHUNK = 20, 20_000
R_INNER, ZMAX, LMAX = 5.0, 3.0, 40.0
NCOL_MIN = 2000                                               # 1-deg longitude columns with fewer samples (|l| > ~35 deg) are left blank
OUT = DATA_DIR / "test_particles_sormani22_inner_galaxy_longitude_velocity.npz"
FIG = "test_particles_sormani22_inner_galaxy_longitude_velocity_pure_disc_vs_disc_and_bar"


def growth(t):
    xi = np.clip(2 * t / T_GROW - 1, -1, 1)
    return 3 / 16 * xi ** 5 - 5 / 8 * xi ** 3 + 15 / 16 * xi + 0.5


def barred_potential():
    ts = np.linspace(0, T_TOT, 1001)
    psi0 = np.radians(BAR_DEG) - OMEGA_B * T_TOT                     # the bar ends at BAR_DEG (it is turned per snapshot anyway)
    return make_potential(bar_frac=growth(ts), S=1.0, Omega_b=OMEGA_B, bartime=ts, phi_b=psi0 + OMEGA_B * ts, galaxy=GAL), psi0


def rotate(xv, ang):
    c, s = np.cos(ang), np.sin(ang)
    out = np.array(xv, float, copy=True)
    for i in (0, 3):
        out[:, i], out[:, i + 1] = c * xv[:, i] - s * xv[:, i + 1], s * xv[:, i] + c * xv[:, i + 1]
    return out


def observe(xv, vsun):
    """l, b [deg], heliocentric RV [km/s], R, z of Galactocentric phase-space points (this script's frame)."""
    d = xv[:, :3] - np.array([-R0, 0.0, Z_SUN])
    dist = np.linalg.norm(d, axis=1)
    l = np.degrees(np.arctan2(-d[:, 1], d[:, 0]))
    b = np.degrees(np.arcsin(d[:, 2] / dist))
    rv = np.sum((xv[:, 3:] - vsun) * d, axis=1) / dist
    return np.column_stack([l, b, rv, np.hypot(xv[:, 0], xv[:, 1]), xv[:, 2]])


def select(o):
    return o[(o[:, 3] < R_INNER) & (np.abs(o[:, 4]) < ZMAX) & (np.abs(o[:, 0]) <= LMAX)]


def check_frame(pot_axi):
    """Bar along x in the file; the rotation modifier turns it counterclockwise: print the potential along the axes for a 27 deg turn."""
    p = make_potential(bar_frac=1.0, S=1.0, Omega_b=0.0, phi0=np.radians(BAR_DEG), galaxy=GAL)
    ang = np.radians([0, BAR_DEG, 90, BAR_DEG + 90])
    ph = p.potential(np.column_stack([2.5 * np.cos(ang), 2.5 * np.sin(ang), 0 * ang]))
    print("frame check, potential at R = 2.5 kpc for the bar turned by +27 deg, at angles 0, 27, 90, 117 deg: " +
          ", ".join(f"{v:.0f}" for v in ph) + " (deepest should be 27 deg: the bar major axis)")
    vc = np.sqrt(R0 * -pot_axi.force([R0, 0, 0])[0])
    return vc


def run(n):
    pot_axi = load_axi(GAL)
    vc0 = check_frame(pot_axi)
    vsun = np.array([U_SUN, -(vc0 + V_PEC), W_SUN])
    print(f"model v_c(R0 = {R0}) = {vc0:.1f} km/s; Sun's velocity (U toward GC, V, W) = ({U_SUN}, {vc0 + V_PEC:.1f}, {W_SUN})")
    t0 = time.time()
    df = agama.DistributionFunction(type="QuasiIsothermal", potential=pot_axi, Sigma0=1.0, Rdisk=2.6, Hdisk=0.3, sigmar0=SIGR0, Rsigmar=R_SIGR)
    ic, _ = agama.GalaxyModel(pot_axi, df).sample(n)
    Rr = np.hypot(ic[:, 0], ic[:, 1])
    vR = (ic[:, 0] * ic[:, 3] + ic[:, 1] * ic[:, 4]) / Rr
    print(f"sampled {n:,} disc tracers in {time.time() - t0:.0f} s; initial sigma_R at R 1-3 kpc {np.std(vR[(Rr > 1) & (Rr < 3)]):.0f} km/s, "
          f"R 7-9 {np.std(vR[(Rr > 7) & (Rr < 9)]):.0f}; share at R < {R_INNER:g} kpc {np.mean(Rr < R_INNER):.2f}")
    rng = np.random.default_rng(1)
    disc = np.vstack([select(observe(rotate(ic, a), vsun)) for a in rng.uniform(0, 2 * np.pi, N_SNAP)])
    pot, psi0 = barred_potential()
    t_snap = T_TOT - T_STACK + np.linspace(0, T_STACK, N_SNAP)
    bar, sig_bar = [], []
    t0 = time.time()
    for i in range(0, n, CHUNK):
        o = agama.orbit(potential=pot, ic=ic[i:i + CHUNK], time=T_TOT, timestart=0.0, trajsize=201, **ORBIT_KW)
        times = np.asarray(o[0][0])
        traj = np.stack([oo[1] for oo in o])                              # (n, 201, 6)
        for tk in t_snap:
            k = int(np.argmin(np.abs(times - tk)))
            xv = rotate(traj[:, k], np.radians(BAR_DEG) - (psi0 + OMEGA_B * times[k]))
            bar.append(select(observe(xv, vsun)))
        print(f"  integrated {min(i + CHUNK, n):,} / {n:,} ({time.time() - t0:.0f} s)", flush=True)
    bar = np.vstack(bar)
    np.savez_compressed(OUT, disc=disc.astype(np.float32), bar=bar.astype(np.float32), vsun=vsun, vc0=vc0, n=n)
    print(f"samples (R < {R_INNER:g}, |z| < {ZMAX:g}, |l| <= {LMAX:g}): pure disc {len(disc):,}, disc + bar {len(bar):,}; wrote {OUT}")


def plot():
    f = np.load(OUT)
    disc, bar = f["disc"].astype(float), f["bar"].astype(float)
    el = np.arange(-LMAX, LMAX + 1e-9, 1.0)
    ev = np.arange(-320, 320 + 1e-9, 8.0)
    lc = 0.5 * (el[1:] + el[:-1])

    def cond(s):
        h = np.histogram2d(s[:, 0], s[:, 2], bins=[el, ev])[0]
        return h / np.maximum(h.sum(1, keepdims=True), 1) / np.diff(ev)[0]           # p(RV | l), per km/s

    def mean_curve(s):
        i = np.digitize(s[:, 0], el) - 1
        m = np.array([np.mean(s[i == k, 2]) for k in range(len(lc))])
        sd = np.array([np.std(s[i == k, 2]) for k in range(len(lc))])
        return m, sd

    Pd, Pb = cond(disc), cond(bar)
    with np.errstate(invalid="ignore"):
        md, sd_d = mean_curve(disc)
        mb, sd_b = mean_curve(bar)
    nd, nb = np.histogram(disc[:, 0], el)[0], np.histogram(bar[:, 0], el)[0]
    good = (nd >= NCOL_MIN) & (nb >= NCOL_MIN)                  # R < R_INNER leaves few samples at |l| > ~35 deg
    D = np.where((Pd > 0) | (Pb > 0), Pb - Pd, np.nan)
    for a_ in (Pd, Pb, D):
        a_[~good] = np.nan
    md[~good], mb[~good] = np.nan, np.nan
    Pd, Pb, D = 1e3 * Pd, 1e3 * Pb, 1e3 * D
    print(f"{OUT.name}: pure disc {len(disc):,} samples, disc + bar {len(bar):,} (from {int(f['n']):,} tracers x {N_SNAP} snapshots); "
          f"v_c(R0) {float(f['vc0']):.1f} km/s")
    print("  l [deg]   mean RV disc / disc+bar   sd RV disc / disc+bar   [km/s]")
    for L in [30, 20, 10, 5, 0, -5, -10, -20, -30]:
        k = int(np.argmin(np.abs(lc - L)))
        print(f"  {lc[k]:+6.1f}   {md[k]:+7.1f} / {mb[k]:+7.1f}        {sd_d[k]:6.1f} / {sd_b[k]:6.1f}")
    vsun = f["vsun"]
    print(f"  columns shown: |l| with >= {NCOL_MIN} samples in both: {lc[good].min():+.1f} to {lc[good].max():+.1f} deg")
    for lab, s in [("pure disc", disc), ("disc + bar", bar)]:
        m = np.abs(s[:, 0]) < 10
        L, B = np.radians(s[:, 0]), np.radians(s[:, 1])
        vgsr = s[:, 2] + vsun[0] * np.cos(B) * np.cos(L) - vsun[1] * np.cos(B) * np.sin(L) + vsun[2] * np.sin(B)   # RV + v_sun . n
        opp = [np.mean(np.sign(vgsr[(np.abs(s[:, 0]) > lo) & (np.abs(s[:, 0]) < hi)]) == -np.sign(s[(np.abs(s[:, 0]) > lo) & (np.abs(s[:, 0]) < hi), 0]))
               for lo, hi in [(1, 5), (5, 10), (10, 20)]]
        print(f"  {lab}: |l| < 10 deg: mean RV {s[m, 2].mean():+.1f}, sd {s[m, 2].std():.1f}; share with |RV| > 200 km/s {np.mean(np.abs(s[m, 2]) > 200):.3f}; "
              f"share moving against rotation along the line of sight (v_GSR sign opposite to l) at |l| 1-5 / 5-10 / 10-20 deg: "
              + " / ".join(f"{v:.3f}" for v in opp))

    set_style()
    fig, axs = plt.subplots(1, 3, figsize=(10.8, 3.9), sharex=True, sharey=True, constrained_layout=True)
    vmax = np.nanpercentile(np.concatenate([Pd[Pd > 0], Pb[Pb > 0]]), 99.5)
    for ax, P, m, other, tag, title in [(axs[0], Pd, md, None, "(a)", "pure disc"), (axs[1], Pb, mb, md, "(b)", "disc + bar")]:
        im = ax.pcolormesh(el, ev, P.T, cmap=CMAP_SEQ_W, vmin=0, vmax=vmax, rasterized=True, shading="flat")
        ax.plot(lc, m, color=INK, lw=1.4, label=r"mean RV")
        if other is not None:
            ax.plot(lc, other, color=INK, lw=1.2, ls=(0, (4, 2)), label="mean RV, pure disc")
        ax.set_title(title, fontsize=13)
        ax.text(0.04, 0.96, tag, transform=ax.transAxes, ha="left", va="top", fontsize=13, fontweight="bold", color=INK,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.7))
    axs[1].legend(loc="lower left", frameon=False, fontsize=10)
    cb = fig.colorbar(im, ax=axs[:2], location="bottom", aspect=40, pad=0.02, shrink=0.6)
    cb.set_label(r"$p(\mathrm{RV}\,|\,\ell)$ [$10^{-3}$ per km s$^{-1}$]")
    dl = np.nanpercentile(np.abs(D), 99.5)
    im2 = axs[2].pcolormesh(el, ev, D.T, cmap="coolwarm", vmin=-dl, vmax=dl, rasterized=True, shading="flat")
    axs[2].set_title("disc + bar minus pure disc", fontsize=13)
    axs[2].text(0.04, 0.96, "(c)", transform=axs[2].transAxes, ha="left", va="top", fontsize=13, fontweight="bold", color=INK,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.7))
    cb2 = fig.colorbar(im2, ax=axs[2], location="bottom", aspect=20, pad=0.02)
    cb2.set_label(r"$\Delta\, p(\mathrm{RV}\,|\,\ell)$ [$10^{-3}$ per km s$^{-1}$]")
    for ax in axs:
        ax.set_xlim(LMAX, -LMAX)
        ax.set_ylim(ev[0], ev[-1])
        ax.axhline(0, color=INK_2, lw=0.6, ls=":")
        ax.axvline(0, color=INK_2, lw=0.6, ls=":")
        ax.set_xlabel(r"$\ell$ [deg]")
    axs[0].set_ylabel(r"heliocentric RV [km s$^{-1}$]")
    p = savefig(fig, FIG)
    fig.savefig(p.with_suffix(".pdf"))
    print(f"saved {p.with_suffix('.pdf').name}")


FIG_SYM = "test_particles_sormani22_inner_galaxy_galactocentric_velocity_vs_longitude_symmetry_near_and_far_side"
NBIN_MIN = 500


def galactocentric_rv_and_side(s, vsun):
    """v_GSR = RV + v_sun . n, and the Galactocentric x of each sample (x < 0: nearer than the GC). The saved samples hold l, b, RV, R, z,
    not the distance: D = d cos b = R0 cos l -+ sqrt(R^2 - R0^2 sin^2 l) (near / far root), and the root whose z = Z_SUN + D tan b matches
    the saved z is taken. Returns v_GSR, x, the chosen root's |z mismatch|, and a flag for ambiguous samples (the two roots' z within 1e-4 kpc
    of each other while the roots differ by > 0.2 kpc)."""
    L, B = np.radians(s[:, 0]), np.radians(s[:, 1])
    vgsr = s[:, 2] + vsun[0] * np.cos(B) * np.cos(L) - vsun[1] * np.cos(B) * np.sin(L) + vsun[2] * np.sin(B)
    root = np.sqrt(np.maximum(s[:, 3] ** 2 - (R0 * np.sin(L)) ** 2, 0))
    Dn, Df = R0 * np.cos(L) - root, R0 * np.cos(L) + root
    zn, zf = Z_SUN + Dn * np.tan(B), Z_SUN + Df * np.tan(B)
    far = np.abs(zf - s[:, 4]) < np.abs(zn - s[:, 4])
    D = np.where(far, Df, Dn)
    mis = np.abs(np.where(far, zf, zn) - s[:, 4])
    amb = (np.abs(zf - zn) < 1e-4) & (Df - Dn > 0.2)
    return vgsr, -R0 + D * np.cos(L), mis, amb


def symmetry():
    """Is <v_GSR>(l) antisymmetric, <v_GSR>(l) = -<v_GSR>(-l)? All samples, near side (x < 0) and far side (x > 0); the pure disc is the null
    test (antisymmetric by construction in every one of these selections, mirror symmetry y -> -y)."""
    f = np.load(OUT)
    vsun = f["vsun"]
    eb = np.arange(1.0, 33.0 + 1e-9, 2.0)
    lb = 0.5 * (eb[1:] + eb[:-1])
    res = {}
    for key in ["disc", "bar"]:
        s = f[key].astype(float)
        vg, x, mis, amb = galactocentric_rv_and_side(s, vsun)
        print(f"{key}: distance from (R, l) checked against z: median |z mismatch| {np.median(mis[~amb]):.1e} kpc, 99.9% {np.percentile(mis[~amb], 99.9):.1e}; "
              f"ambiguous (dropped) {np.mean(amb):.4f}; near side (x < 0) share {np.mean(x[~amb] < 0):.3f}")
        s, vg, x = s[~amb], vg[~amb], x[~amb]
        for side, m in [("all", np.ones(len(s), bool)), ("near side (x < 0)", x < 0), ("far side (x > 0)", x > 0)]:
            out = []
            for lo, hi in zip(eb[:-1], eb[1:]):
                p_ = m & (s[:, 0] > lo) & (s[:, 0] <= hi)
                q_ = m & (s[:, 0] < -lo) & (s[:, 0] >= -hi)
                out.append([vg[p_].mean(), vg[q_].mean(), vg[p_].std(), vg[q_].std(), p_.sum(), q_.sum()])
            out = np.array(out)
            out[np.minimum(out[:, 4], out[:, 5]) < NBIN_MIN, :4] = np.nan          # too few samples (far side at |l| > ~30 deg)
            res[(key, side)] = out
    print("\n<v_GSR> at +l and -l, S = <v>(+l) + <v>(-l) (0 if antisymmetric), and sd at +l / -l [km/s]:")
    for side in ["all", "near side (x < 0)", "far side (x > 0)"]:
        print(f"  {side}:")
        print("     |l|   disc: v(+l)  v(-l)     S    sd+/sd-    |  disc+bar: v(+l)  v(-l)     S    sd+/sd-   (n+ / n-)")
        for k, L in enumerate(lb):
            if L not in (2, 4, 6, 8, 10, 14, 20, 26, 32):
                continue
            d, b = res[("disc", side)][k], res[("bar", side)][k]
            print(f"    {L:4.0f}   {d[0]:+7.1f} {d[1]:+7.1f} {d[0] + d[1]:+6.1f}  {d[2]:5.1f}/{d[3]:5.1f}  |  {b[0]:+7.1f} {b[1]:+7.1f} {b[0] + b[1]:+6.1f}  "
                  f"{b[2]:5.1f}/{b[3]:5.1f}   ({int(b[4]):,} / {int(b[5]):,})")
        Sd = res[("disc", side)][:, 0] + res[("disc", side)][:, 1]
        Sb = res[("bar", side)][:, 0] + res[("bar", side)][:, 1]
        print(f"    rms of S over the |l| bins with >= {NBIN_MIN} samples on each side: pure disc {np.sqrt(np.nanmean(Sd ** 2)):.1f} (null), "
              f"disc + bar {np.sqrt(np.nanmean(Sb ** 2)):.1f}; max |S| disc + bar {np.nanmax(np.abs(Sb)):.1f} at |l| {lb[np.nanargmax(np.abs(Sb))]:.0f}")

    set_style()
    sides = ["all", "near side (x < 0)", "far side (x > 0)"]
    titles = ["all distances", r"near side ($x < 0$)", r"far side ($x > 0$)"]
    C_DISC, C_BAR = "#2f6fbf", ACCENT
    fig, axs = plt.subplots(2, 3, figsize=(10.8, 6.2), sharex=True, sharey="row", constrained_layout=True,
                            gridspec_kw=dict(height_ratios=[1.6, 1]))
    for j, (side, ti) in enumerate(zip(sides, titles)):
        for key, col, lab in [("disc", C_DISC, "pure disc"), ("bar", C_BAR, "disc + bar")]:
            r = res[(key, side)]
            axs[0, j].plot(lb, r[:, 0], color=col, lw=1.6, label=rf"{lab}: $\langle v_{{\rm GSR}}\rangle(+\ell)$")
            axs[0, j].plot(lb, -r[:, 1], color=col, lw=1.6, ls=(0, (4, 2)), label=rf"{lab}: $-\langle v_{{\rm GSR}}\rangle(-\ell)$")
            axs[1, j].plot(lb, r[:, 0] + r[:, 1], color=col, lw=1.6, marker="o", ms=3.5, label=lab)
        axs[1, j].axhline(0, color=INK_2, lw=0.6, ls=":")
        axs[0, j].set_title(ti, fontsize=13)
        axs[1, j].set_xlabel(r"$|\ell|$ [deg]")
        for i, tag in enumerate("abcdef"[j::3]):
            xa, ha = (0.04, "left") if i == 0 else (0.96, "right")     # bottom row: top right (the far-side curve starts at the top left)
            axs[i, j].text(xa, 0.95, f"({tag})", transform=axs[i, j].transAxes, ha=ha, va="top", fontsize=13, fontweight="bold", color=INK)
    axs[0, 0].set_ylabel(r"$\langle v_{\rm GSR}\rangle$ [km s$^{-1}$]")
    axs[1, 0].set_ylabel(r"$\langle v_{\rm GSR}\rangle(+\ell) + \langle v_{\rm GSR}\rangle(-\ell)$" + "\n" + r"[km s$^{-1}$]")
    axs[0, 0].legend(loc="lower right", frameon=False, fontsize=9)
    axs[1, 0].legend(loc="lower left", frameon=False, fontsize=10)
    axs[0, 0].set_xlim(0, 34)
    p = savefig(fig, FIG_SYM)
    fig.savefig(p.with_suffix(".pdf"))
    print(f"saved {p.with_suffix('.pdf').name}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["run", "plot", "symmetry"])
    ap.add_argument("--n", type=int, default=200_000, help="number of disc tracers")
    a = ap.parse_args()
    if a.step == "run":
        run(a.n)
        plot()
    elif a.step == "symmetry":
        symmetry()
    else:
        plot()


if __name__ == "__main__":
    main()
