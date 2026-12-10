"""Make the adopted model follow a given Milky Way rotation curve OUTSIDE the region the Miras constrain (user, 2026-12-10: "Let's adopt
the most up-to-date rotation curve of the MW. See how much the literature agrees, and which one agrees the resonances the best with our
pattern speed").

The adopted model (Hunter+24 x v_c 1.026) is kept unchanged inside R_IN = 6 kpc (the Mira likelihood uses R < 6 kpc); a smooth spherical
correction potential Phi_c(r) is added so that, in the plane,
    v_c,new(R)^2 = v_c,adopted(R)^2 + w(R) [v_target(R)^2 - v_c,adopted(R)^2],
with w(R) = 0 for R < 6, a smooth (cosine) ramp to 1 at R_FULL = 7.5 kpc, and 1 beyond; beyond the target's fitted range the ratio
v_new / v_adopted is held at its value at the range's edge. Phi_c(r) = integral of Delta v^2(r') / r' dr' (spherical, so d Phi_c / dr = Delta v^2 / r
exactly). The bar term is untouched.
Target curve: a weighted cubic fit to the tabulated v_c(R) over the curve's range within 4.5-20 kpc (weights 1 / max(error, 1 km/s)).
Frame: curves can be used as published, or shifted to our standard frame (R0 8.178, v_phi,sun 247.4): v(R) -> v(R - dR0) + dv, with
dR0 = 8.178 - R0_paper, dv = 247.4 - v_phi,sun,paper (first-order: the circular speed from Jeans modelling moves with the assumed solar
azimuthal velocity; radii shift with R0).
Usage (library): corr, info = make_correction(target_fn); tp.OUTER_CORRECTION = corr
"""
import numpy as np
import agama

import solar_neighbourhood_resonances_test_particles as tp

agama.setUnits(mass=1, length=1, velocity=1)
KEY = "hunter24_vcfit"
R_IN, R_FULL = 6.0, 7.5
STD_R0, STD_VPHI = 8.178, 247.4


def load_csv(path):
    rows = []
    for line in open(path):
        if line.startswith("#") or not line.strip() or line.lower().startswith("r_kpc"):
            continue
        p = [x.strip() for x in line.split(",")]
        R, v = float(p[0]), float(p[1])
        lo = float(p[2]) if len(p) > 2 and p[2] else np.nan
        hi = float(p[3]) if len(p) > 3 and p[3] else np.nan
        rows.append((R, v, lo, hi))
    a = np.array(rows)
    return a[:, 0], a[:, 1], np.nanmean(a[:, 2:4], axis=1) if a.shape[1] > 2 else np.full(len(a), np.nan)


def bin_points(R, v, width=0.5, nmin=5):
    """Per-object tables (e.g. Mroz et al. 2019: 773 Cepheids) -> median v_c in 0.5 kpc bins, error 1.2533 sigma / sqrt(n)."""
    e = np.arange(np.floor(R.min()), R.max() + width, width)
    out = []
    for lo, hi in zip(e[:-1], e[1:]):
        m = (R >= lo) & (R < hi)
        if m.sum() >= nmin:
            out.append((np.median(R[m]), np.median(v[m]), 1.2533 * np.std(v[m]) / np.sqrt(m.sum())))
    a = np.array(out)
    return a[:, 0], a[:, 1], a[:, 2]


def fit_curve(R, v, err, dR0=0.0, dv=0.0, deg=3):
    if len(R) > 200:                                                     # per-object table: bin first
        R, v, err = bin_points(R, v)
    R = R + dR0
    v = v + dv
    m = (R >= 4.5) & (R <= 20.0) & np.isfinite(v)
    w = 1.0 / np.maximum(np.where(np.isfinite(err[m]), err[m], 5.0), 1.0)
    c = np.polyfit(R[m], v[m], min(deg, m.sum() - 1), w=w)
    lo, hi = float(R[m].min()), float(R[m].max())
    return (lambda r: np.polyval(c, np.clip(np.asarray(r, float), lo, hi))), (lo, hi)


def adopted_vc(R):
    saved, tp.OUTER_CORRECTION = tp.OUTER_CORRECTION, None
    axi = tp.axi_potential(KEY)
    tp.OUTER_CORRECTION = saved
    R = np.atleast_1d(np.asarray(R, float))
    return np.sqrt(-R * axi.force(np.column_stack([R, 0 * R, 0 * R]))[:, 0])


def make_correction(target, rng, r_in=None, r_full=None):
    """target: v_c function (km/s) valid over rng = (R_lo, R_hi). Returns (AGAMA potential, info). The blend runs from r_in to r_full
    (defaults R_IN, R_FULL; for a curve starting beyond R_FULL use r_in = R_lo - 1.5, r_full = R_lo)."""
    r_in = R_IN if r_in is None else r_in
    r_full = R_FULL if r_full is None else r_full
    r = np.geomspace(0.05, 400.0, 6000)
    va = adopted_vc(r)
    hi = min(rng[1], 20.0)
    ratio_hi = float(target(hi) / adopted_vc(hi)[0])
    # inside the curve's range: v_target^2 - v_adopted^2; beyond it the RATIO v_new / v_adopted is held (a held Delta v^2 made the circular
    # angular momentum non-monotonic at ~37 kpc for a steeply falling adopted curve: ActionFinder failed, 2026-12-10)
    dv2 = np.where(r <= hi, target(np.clip(r, None, hi)) ** 2 - va ** 2, va ** 2 * (ratio_hi ** 2 - 1.0))
    w = np.where(r < r_in, 0.0, np.where(r > r_full, 1.0, 0.5 - 0.5 * np.cos(np.pi * (r - r_in) / (r_full - r_in))))
    dv2 = w * dv2
    phi = np.concatenate([[0.0], np.cumsum(0.5 * (dv2[1:] / r[1:] + dv2[:-1] / r[:-1]) * np.diff(r))])
    lr = np.log(r)

    def fn(xyz):
        rad = np.maximum(np.sqrt(np.sum(np.asarray(xyz) ** 2, axis=1)), r[0])
        return np.interp(np.log(rad), lr, phi)
    pot = agama.Potential(type="Multipole", potential=fn, lmax=0, symmetry="spherical", rmin=0.1, rmax=300.0, gridSizeR=120)
    Rchk = np.array([6.0, 7.0, 8.178, 9.0, 10.0, 11.0, 12.0, 14.0])
    vnew = np.sqrt(np.maximum(adopted_vc(Rchk) ** 2 - Rchk * pot.force(np.column_stack([Rchk, 0 * Rchk, 0 * Rchk]))[:, 0], 0))
    info = dict(R=Rchk.tolist(), v_adopted=adopted_vc(Rchk).round(2).tolist(), v_target=target(np.clip(Rchk, rng[0], hi)).round(2).tolist(),
                v_new=vnew.round(2).tolist())
    return pot, info


if __name__ == "__main__":                                              # self-test with a synthetic declining curve
    tgt = lambda R: 234.8 - 2.0 * (np.asarray(R) - 8.178)
    pot, info = make_correction(tgt, (5.0, 20.0))
    print(info)
