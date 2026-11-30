"""Is the Auriga trial potential's BAR right? Compared with the Arepo z = 0 snapshot itself. (user, 2026-11-30)

The G < 16 re-run underestimates A2/A0 by ~30% in six of seven Auriga galaxies, and the "true" peak A2/A0 of their
trial potentials' midplane density reaches 0.86-1.09, which the user finds implausibly strong. Two checks per halo,
in the MW-like frame of mock/au<N>_stars_mwframe.hdf5 (its centre, bulk velocity and rotation):

1. Potential. The snapshot stores Arepo's own gravitational potential for every particle (PartType4 'Potential').
   At the star particles (no wind) with |z| < 0.5 kpc, per 0.5-kpc ring from 0.5 to 6 kpc:
     model non-axisymmetric part  = Phi_model(x) - Phi_model_axi(x)
     Arepo non-axisymmetric part  = Phi_arepo(x) - Phi_model_axi(x) - (its ring mean)
   with Phi_model = dm + bh + Au<N>_baryon_full (the trial family at bar_frac = S = 1) and Phi_model_axi = dm + bh +
   Au<N>_baryon_axi. The least-squares slope of the Arepo part on the model part is the ratio of the bar potential
   the stars actually sat in to the model's (1 = right; the real, non-spherical halo is in the Arepo part only).
   Units check: the ring-mean Phi_arepo against the ring-mean Phi_model, relative to the 3-kpc ring (slope 1).
2. Density. A2/A0 per 0.25-kpc ring of (a) the star + gas particles' mass in the slab |z| < 0.25 kpc, and (b) the
   model's baryon density (Au<N>_baryon_full) sampled in the same slab, mass-weighted the same way; and the
   peak A2/A0 of the model's TOTAL midplane density (z = 0, spherical halo included), the quantity in the A2/A0
   profile figure.

Usage: python check_auriga_bar_potential_vs_arepo.py --halos 17 10 9 18
Output: results/auriga_bar_potential_vs_arepo.csv (per halo and ring); figures/bar_strength_bias/
        auriga_bar_potential_and_density_vs_arepo.png
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import h5py
import agama
import matplotlib.pyplot as plt

import auriga as au
from common import MOCK_DIR, RESULTS_DIR, set_style, savefig, INK, INK_2, BLUE_RAMP, ACCENT

SSD = Path("/run/media/hanzhang/Extreme SSD/Auriga_simulation")
RMAX = 10.0
POT_EDGES = np.arange(0.5, 6.01, 0.5)
DEN_EDGES = np.arange(0.0, 8.01, 0.25)


def m2(x, y, w, edges):
    R, ph = np.hypot(x, y), np.arctan2(y, x)
    out = np.full(len(edges) - 1, np.nan)
    for i, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
        k = (R >= lo) & (R < hi)
        if k.sum() > 50:
            out[i] = 2 * abs(np.sum(w[k] * np.exp(-2j * ph[k]))) / np.sum(w[k])
    return out


def one(halo, suffix=""):
    agama.setUnits(mass=1, length=1, velocity=1)
    snap = SSD / f"halo_{halo}" / "snapdir_127"
    hdr = au.read_header(snap)
    with h5py.File(MOCK_DIR / f"au{halo}_stars_mwframe.hdf5", "r") as f:
        fr = {k: f.attrs[k] for k in ("centre_box_kpc", "vcentre_kms", "rotation")}
    st = au.read_particles(snap, 4, ["Masses", "Potential", "GFM_StellarFormationTime"], fr["centre_box_kpc"], RMAX, hdr)
    keep = st["GFM_StellarFormationTime"] > 0                                 # no wind particles
    xs = st["Coordinates"][keep].astype(np.float64) @ fr["rotation"].T
    ms, phs = st["Masses"][keep].astype(np.float64), st["Potential"][keep].astype(np.float64)
    gas = au.read_particles(snap, 0, ["Masses"], fr["centre_box_kpc"], RMAX, hdr)
    xg = gas["Coordinates"].astype(np.float64) @ fr["rotation"].T
    mg = gas["Masses"].astype(np.float64)

    pd_ = MOCK_DIR / f"au{halo}_potential{suffix}"
    dmbh = [agama.Potential(str(pd_ / "dm.ini")), agama.Potential(str(pd_ / "bh.ini"))]
    bfull = agama.Potential(str(pd_ / f"Au{halo}_baryon_full.ini"))
    baxi = agama.Potential(str(pd_ / f"Au{halo}_baryon_axi.ini"))
    full, axi = agama.Potential(*dmbh, bfull), agama.Potential(*dmbh, baxi)

    rows = []
    R, z = np.hypot(xs[:, 0], xs[:, 1]), xs[:, 2]
    sel = (np.abs(z) < 0.5) & (R >= POT_EDGES[0]) & (R < POT_EDGES[-1])
    p_full, p_axi = full.potential(xs[sel]), axi.potential(xs[sel])
    na_model = p_full - p_axi
    resid = phs[sel] - p_axi
    Rs = R[sel]
    ref = (Rs >= 3.0) & (Rs < 3.5)
    for lo, hi in zip(POT_EDGES[:-1], POT_EDGES[1:]):
        k = (Rs >= lo) & (Rs < hi)
        a, b = resid[k] - resid[k].mean(), na_model[k] - na_model[k].mean()
        rows.append(dict(halo=halo, check="potential", R_lo=lo, R_hi=hi, n=int(k.sum()),
                         slope_arepo_on_model=float(np.sum(a * b) / np.sum(b * b)), corr_arepo_model=float(np.corrcoef(a, b)[0, 1]),
                         rms_model_nonaxi=float(b.std()), rms_arepo_nonaxi=float(a.std()),
                         ringmean_arepo_minus_ref=float(phs[sel][k].mean() - phs[sel][ref].mean()),
                         ringmean_model_minus_ref=float(p_full[k].mean() - p_full[ref].mean())))
    # density A2/A0 in the slab |z| < 0.25 kpc: particles (stars + gas) vs the model's baryon density, same weighting
    xb = np.vstack([xs, xg])
    mb = np.r_[ms, mg]
    slab = np.abs(xb[:, 2]) < 0.25
    a2_part = m2(xb[slab, 0], xb[slab, 1], mb[slab], DEN_EDGES)
    rng = np.random.default_rng(0)
    n = 400000
    Rq = np.sqrt(rng.uniform(0, DEN_EDGES[-1] ** 2, n))
    pq = rng.uniform(0, 2 * np.pi, n)
    zq = rng.uniform(-0.25, 0.25, n)
    q = np.column_stack([Rq * np.cos(pq), Rq * np.sin(pq), zq])
    a2_model = m2(q[:, 0], q[:, 1], bfull.density(q), DEN_EDGES)
    edges_mid = np.arange(0.3, 8.0 + 1e-9, 0.2)
    ph = np.linspace(0, 2 * np.pi, 64, endpoint=False)
    RR, PP = np.meshgrid(edges_mid, ph, indexing="ij")
    rho = full.density(np.column_stack([(RR * np.cos(PP)).ravel(), (RR * np.sin(PP)).ravel(), np.zeros(RR.size)]))
    rho = rho.reshape(RR.shape)
    a2_mid_total = 2 * np.abs((rho * np.exp(-2j * PP)).mean(1)) / rho.mean(1)
    for i, (lo, hi) in enumerate(zip(DEN_EDGES[:-1], DEN_EDGES[1:])):
        rows.append(dict(halo=halo, check="density_slab_0.25", R_lo=lo, R_hi=hi, A2A0_particles=a2_part[i],
                         A2A0_model_baryons=a2_model[i]))
    rows.append(dict(halo=halo, check="model_total_midplane_peak", A2A0_model_total_midplane_peak=float(np.nanmax(a2_mid_total)),
                     R_lo=float(edges_mid[np.nanargmax(a2_mid_total)])))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--halos", type=int, nargs="+", default=[17, 10, 9, 18])
    ap.add_argument("--pot-suffix", default="", help="compare mock/au<N>_potential<suffix> instead (e.g. _softened_test)")
    args = ap.parse_args()
    rows = []
    for h in args.halos:
        r = one(h, args.pot_suffix)
        rows += r
        t = pd.DataFrame(r)
        p = t[t.check == "potential"]
        d = t[t.check == "density_slab_0.25"]
        pk = t[t.check == "model_total_midplane_peak"].iloc[0]
        kp, km = int(np.nanargmax(d.A2A0_particles)), int(np.nanargmax(d.A2A0_model_baryons))
        print(f"au{h}: bar potential, Arepo/model slope per ring 0.5-6 kpc: "
              + " ".join(f"{s:.2f}" for s in p.slope_arepo_on_model) + "   corr " + " ".join(f"{c:.2f}" for c in p.corr_arepo_model), flush=True)
        print(f"      units check, ring-mean Phi relative to 3 kpc, Arepo/model: "
              + " ".join(f"{a / b:.3f}" if abs(b) > 1e3 else "  -  " for a, b in zip(p.ringmean_arepo_minus_ref, p.ringmean_model_minus_ref)), flush=True)
        print(f"      slab |z|<0.25 A2/A0 peak: particles {d.A2A0_particles.iloc[kp]:.3f} at {d.R_lo.iloc[kp] + 0.125:.2f} kpc, "
              f"model baryons {d.A2A0_model_baryons.iloc[km]:.3f} at {d.R_lo.iloc[km] + 0.125:.2f} kpc; model TOTAL midplane "
              f"peak {pk.A2A0_model_total_midplane_peak:.3f} at {pk.R_lo:.1f} kpc", flush=True)
    t = pd.DataFrame(rows)
    t.to_csv(RESULTS_DIR / f"auriga_bar_potential_vs_arepo{args.pot_suffix}.csv", index=False)
    set_style()
    fig, AX = plt.subplots(2, len(args.halos), figsize=(3.6 * len(args.halos), 6.4), squeeze=False)
    for j, h in enumerate(args.halos):
        p = t[(t.halo == h) & (t.check == "potential")]
        d = t[(t.halo == h) & (t.check == "density_slab_0.25")]
        Rm = 0.5 * (p.R_lo + p.R_hi)
        ax = AX[0][j]
        ax.plot(Rm, p.slope_arepo_on_model, "o-", color=INK, label="Arepo / model")
        ax.axhline(1, color=INK_2, ls=":", lw=0.8)
        ax.set(ylim=(0, 1.6), xlabel="R [kpc]", title=f"Au{h}: non-axisymmetric potential")
        if j == 0:
            ax.set_ylabel("Arepo / model (slope per ring)")
        ax = AX[1][j]
        Rd = 0.5 * (d.R_lo + d.R_hi)
        ax.plot(Rd, d.A2A0_particles, "-", color=INK, lw=1.8, label="star + gas particles")
        ax.plot(Rd, d.A2A0_model_baryons, "--", color=ACCENT, lw=1.6, label="model baryon density")
        ax.set(xlabel="R [kpc]", title=f"Au{h}: A2/A0, slab |z| < 0.25 kpc")
        if j == 0:
            ax.set_ylabel("A2/A0")
            ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    savefig(fig, f"bar_strength_bias/auriga_bar_potential_and_density_vs_arepo{args.pot_suffix}")


if __name__ == "__main__":
    main()
