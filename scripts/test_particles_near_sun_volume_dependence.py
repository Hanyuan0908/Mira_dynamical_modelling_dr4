"""Do the bar's E - L_z kinematic features change when only particles near the Sun are used? (user, 2026-12-07: "If we primarily focus on
particles near the Sun, will the kinematic feature change?")

Data: test particles in McMillan17 + Dehnen bar (Omega_b 33; test_particle_bar_resonances_mcmillan17.py). d < 5 kpc: the first stack (50
snapshots, the Sun only). d < 3 and < 1.5 kpc: the near-Sun stack (100 snapshots; the Sun and the bar-symmetric point (+R0, 0), equivalent
for an m = 2 bar), from the column of distances. Each volume also for the no-bar control.
Printed per volume: halo <v_r> in the boxes A (0 < L_z < 600, -180 < E < -160) and B (900 < L_z < 1600, -168 < E < -152) chosen by eye
earlier (compare_halo_vr_patches_test_particles_vs_gaia_dr4.py; Gaia DR4 [M/H] < -1 within 1.5 kpc: A -17.0 +- 1.9, B +10.9 +- 0.6,
B - A +27.9 +- 2.0), and the disc <v_r> rms per E - L_z bin.
Also printed (disc): the sign changes of <v_r> along E in L_z slices with exactly the method used for the Gaia DR4 data, and <v_r> in
10e3-wide strips just above and below the CR line (700 < L_z < 1600).
Figure: rows d < 5, 3, 1.5 kpc; columns halo and disc <v_r> with the bar; resonance lines as before.
  figures/test_particles_mcmillan17_dehnen_bar_omega33_mean_vr_energy_vs_angular_momentum_by_distance_from_sun.png
Run: python scripts/test_particles_near_sun_volume_dependence.py
"""
import agama
import numpy as np
import matplotlib.pyplot as plt

from common import INK, INK_2, set_style, savefig
from test_particle_bar_resonances_mcmillan17 import STACKED, STACKED_NEAR, POT_FILE, OM_B, RES_LINES, resonance_contours

agama.setUnits(length=1, velocity=1, mass=1)
BOXES = {"A": (0, 600, -180e3, -160e3), "B": (900, 1600, -168e3, -152e3)}
E_LO, E_HI, L_LO, L_HI = -220e3, -120e3, -2900, 3300


def volumes():
    far, near = np.load(STACKED), np.load(STACKED_NEAR)
    out = {}
    for case in ["bar", "control"]:
        f = far[case].astype(float)
        out[("5", case)] = f[:, :4]
        n = near[case].astype(float)
        for D in ["3", "1.5"]:
            m = np.minimum(n[:, 5], n[:, 6]) < float(D)
            out[(D, case)] = n[m, :4]
    return out


def box(a):
    res = {}
    for k, (l0, l1, e0, e1) in BOXES.items():
        m = (a[:, 1] > l0) & (a[:, 1] < l1) & (a[:, 0] > e0) & (a[:, 0] < e1)
        res[k] = (a[m, 2].mean(), a[m, 2].std() / np.sqrt(max(m.sum(), 1)), int(m.sum()))
    return res


def vr_map(a, dl, de, nmin=10):
    eL, eE = np.arange(L_LO, L_HI + dl, dl), np.arange(E_LO, E_HI + de, de)
    n = np.histogram2d(a[:, 1], a[:, 0], bins=[eL, eE])[0]
    s = np.histogram2d(a[:, 1], a[:, 0], bins=[eL, eE], weights=a[:, 2])[0]
    with np.errstate(invalid="ignore", divide="ignore"):
        mv = np.where(n >= nmin, s / n, np.nan)
    return eL, eE, n, mv


def main():
    V = volumes()
    print("halo <v_r> in boxes A / B and B - A (km/s), and disc <v_r> rms per 25 x 0.5e3 bin:")
    for D in ["5", "3", "1.5"]:
        for case in ["bar", "control"]:
            a = V[(D, case)]
            h, d = a[a[:, 3] == 1], a[a[:, 3] == 0]
            r = box(h)
            _, _, n, mv = vr_map(d, 25, 0.5e3)
            f = np.isfinite(mv)
            rms = np.sqrt(np.sum(n[f] * mv[f] ** 2) / n[f].sum())
            print(f"  d < {D} kpc, {case:7s}: halo {len(h):,}, disc {len(d):,} samples | A {r['A'][0]:+.1f} +- {r['A'][1]:.1f} [{r['A'][2]:,}], "
                  f"B {r['B'][0]:+.1f} +- {r['B'][1]:.1f} [{r['B'][2]:,}], B - A {r['B'][0] - r['A'][0]:+.1f} +- {np.hypot(r['A'][1], r['B'][1]):.1f} | "
                  f"disc rms {rms:.1f}, |<v_r>| > 5 in {100 * np.mean(np.abs(mv[f]) > 5):.1f}% of {int(f.sum())} bins")
    print("  Gaia DR4 [M/H] < -1, d < 1.5 kpc (earlier): A -17.0 +- 1.9, B +10.9 +- 0.6, B - A +27.9 +- 2.0")

    mw = agama.Potential(POT_FILE)
    grids, Rg, vc2, phig = resonance_contours(mw, E_LO, E_HI)
    Lc, Ec = Rg * np.sqrt(vc2), 0.5 * vc2 + phig

    # disc: sign changes of <v_r> along E in L_z slices, exactly as for the Gaia DR4 data (plot_gaia_dr4_solar_neighbourhood_...:
    # 1e3 bins, >= 200 per bin, |<v_r>| > 3 on both sides), and <v_r> just above / below the CR line (10e3-wide strips, 700 < L_z < 1600)
    LL, EE, OR, OP = grids[1]
    fig_ = plt.figure()
    cs = fig_.add_subplot().contour(LL, EE, OP - OM_B, levels=[0])
    seg = max([s_ for s_ in cs.allsegs[0] if len(s_) > 5], key=len)
    plt.close(fig_)
    seg = seg[np.argsort(seg[:, 0])]
    e_cr = lambda L: np.interp(L, seg[:, 0], seg[:, 1], left=np.nan, right=np.nan)
    print("\ndisc <v_r> sign changes along E (10^3 km^2/s^2), same method as for the DR4 data; Gaia DR4 (all stars, d < 1.5 kpc): "
          "L_z 1000: -160.0, -159.0; 1500: -149.0; 2000: -141.0, -139.0")
    for D in ["5", "3", "1.5"]:
        for case in ["bar", "control"]:
            d = V[(D, case)]
            d = d[d[:, 3] == 0]
            txt = []
            for Lq in [1000, 1500, 2000]:
                m = np.abs(d[:, 1] - Lq) < 50
                eE = np.arange(E_LO, E_HI + 1e3, 1e3)
                nn = np.histogram(d[m, 0], bins=eE)[0]
                ss = np.histogram(d[m, 0], bins=eE, weights=d[m, 2])[0]
                ec = 0.5 * (eE[1:] + eE[:-1])
                with np.errstate(invalid="ignore", divide="ignore"):
                    mv = np.where(nn >= 200, ss / nn, np.nan)
                cr = [0.5 * (ec[i] + ec[i + 1]) / 1e3 for i in range(len(ec) - 1) if np.isfinite(mv[i]) and np.isfinite(mv[i + 1])
                      and np.sign(mv[i]) != np.sign(mv[i + 1]) and min(abs(mv[i]), abs(mv[i + 1])) > 3]
                txt.append(f"L_z {Lq}: {[round(c_, 1) for c_ in cr]} (CR line {e_cr(Lq) / 1e3:.1f})")
            m = (d[:, 1] > 700) & (d[:, 1] < 1600)
            dE = d[m, 0] - e_cr(d[m, 1])
            up, dn = (dE > 0) & (dE < 10e3), (dE < 0) & (dE > -10e3)
            vr = d[m, 2]
            print(f"  d < {D} kpc, {case:7s}: " + "; ".join(txt) + f" | <v_r> 0-10e3 above CR {vr[up].mean():+.1f} +- {vr[up].std() / np.sqrt(up.sum()):.1f} "
                  f"[{int(up.sum()):,}], 0-10e3 below CR {vr[dn].mean():+.1f} +- {vr[dn].std() / np.sqrt(dn.sum()):.1f} [{int(dn.sum()):,}]")
    set_style()
    fig, axs = plt.subplots(3, 2, figsize=(12.5, 15.0), sharex=True, sharey=True)
    for r_, D in enumerate(["5", "3", "1.5"]):
        a = V[(D, "bar")]
        for c, (lab, pp, dl, de) in enumerate([("halo tracers", 1, 50, 1e3), ("disc tracers", 0, 25, 0.5e3)]):
            sel = a[a[:, 3] == pp]
            eL, eE, n, mv = vr_map(sel, dl, de)
            ax = axs[r_, c]
            im = ax.pcolormesh(eL, eE / 1e3, mv.T, cmap="bwr", vmin=-20, vmax=20, rasterized=True)
            ax.set_title(f"{lab}, d < {D} kpc (bar): {len(sel):,} samples", fontsize=10, loc="left")
            for xv_ in (-500, 500):
                ax.axvline(xv_, color=INK, lw=0.8, ls="--")
            ax.axvline(0, color=INK, lw=0.8, ls=":")
            ok = (Lc < L_HI) & (Ec < E_HI)
            ax.plot(Lc[ok], Ec[ok] / 1e3, color=INK_2, lw=0.8)
            ax.plot(-Lc[ok], Ec[ok] / 1e3, color=INK_2, lw=0.8)
            for name, lm in RES_LINES:
                for g, (LL, EE, OR, OP) in enumerate(grids):
                    cs = ax.contour(LL, EE / 1e3, OP + lm * OR - OM_B, levels=[0], colors=[INK], linewidths=1.0)
                    if r_ == 0 and c == 0 and g == 1:
                        segs = [s_ for s_ in cs.allsegs[0] if len(s_) > 5]
                        if segs:
                            sg = max(segs, key=len)
                            ax.annotate(name, sg[np.argmax(sg[:, 0])], textcoords="offset points", xytext=(-2, 3), ha="right", fontsize=8,
                                        color=INK, bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.75))
            for k, (l0, l1, e0, e1) in BOXES.items():
                if c == 0:
                    ax.add_patch(plt.Rectangle((l0, e0 / 1e3), l1 - l0, (e1 - e0) / 1e3, fill=False, ec=INK, lw=1.0, ls="-"))
                    ax.annotate(k, (l0, e1 / 1e3), textcoords="offset points", xytext=(2, -10), fontsize=9, color=INK)
            ax.set_xlim(L_LO, L_HI)
            ax.set_ylim(E_LO / 1e3, E_HI / 1e3)
        axs[r_, 0].set_ylabel(r"$E$ [10$^3$ km$^2$/s$^2$; McMillan17]")
    for c in range(2):
        axs[2, c].set_xlabel(r"$L_z$ [kpc km/s]")
    fig.colorbar(im, ax=axs, fraction=0.02, pad=0.01, label=r"$\langle v_r \rangle$ [km/s]")
    fig.text(0.01, 0.003, "Test particles, McMillan17 + Dehnen bar (Ω_b 33 km/s/kpc), stacked bar-frame snapshots; d < 3 and 1.5 kpc use the Sun and the "
             "equivalent point opposite it.\nBoxes A, B: the halo patches compared with Gaia DR4 [M/H] < −1. Black: resonance lines; grey: circular orbits.",
             fontsize=8, color=INK_2)
    savefig(fig, "test_particles_mcmillan17_dehnen_bar_omega33_mean_vr_energy_vs_angular_momentum_by_distance_from_sun")


if __name__ == "__main__":
    main()
