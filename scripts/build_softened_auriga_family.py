"""An Auriga trial family with Arepo's gravitational softening, as a test of the bar-strength bias. (2026-11-30)

check_auriga_bar_potential_vs_arepo.py found, in all 13 Auriga galaxies, that the non-axisymmetric potential Arepo's
stars actually sat in is 15-40% weaker than the trial family's inside R ~ 1.5 kpc (and its central well ~10% shallower),
while the particles' and the model's densities agree. Hypothesis: the trial potential is the UNSOFTENED potential of
the particles, but the simulation integrated its stars with softened gravity (Auriga level 4: Plummer-equivalent
epsilon = 369 pc physical for stars and DM, and at least that for gas; Grand et al. 2017).

Arepo/Gadget's softened potential is exactly the Newtonian potential of the mass smoothed with the cubic-spline kernel
of radius h = 2.8 epsilon. So: every star and gas particle inside the CylSpline grid is replaced by K copies of mass
m/K drawn from that kernel, and stars.ini / gas.ini are rebuilt from them with the same CylSpline grid as
build_auriga_potential.py. dm.ini (spherical, where softening does not change m = 2) and bh.ini (already a Plummer of
scale epsilon) are copied. The family files are then made by potential_family.build_files, into a separate folder
mock/au<N>_potential_softened_test (the run's own folder is not touched).
Gas cells use epsilon too (their adaptive softening has 369 pc as its floor; an approximation for large cells).

Usage: python build_softened_auriga_family.py --halo 17 [--copies 8]
"""
import argparse
import shutil

import numpy as np
import h5py
import agama

import auriga as au
import galaxies
import potential_family as pf
from common import MOCK_DIR
from check_auriga_bar_potential_vs_arepo import SSD

EPS = 0.369                       # kpc, Plummer-equivalent softening at z = 0 (Auriga level 4)
CYL = dict(type="CylSpline", symmetry="none", mmax=8, gridSizeR=30, gridSizez=30, Rmin=0.15, Rmax=50.0,
           zmin=0.1, zmax=50.0)


def kernel_radii(n, h, rng):
    """Radii drawn from the mass profile of the Gadget cubic-spline kernel of radius h."""
    q = np.linspace(0, 1, 4001)
    w = np.where(q < 0.5, 1 - 6 * q ** 2 + 6 * q ** 3, 2 * (1 - q) ** 3)
    m = np.cumsum(4 * np.pi * q ** 2 * w)
    m /= m[-1]
    return h * np.interp(rng.random(n), m, q)


def smear(pos, mass, copies, rng):
    n = len(mass)
    r = kernel_radii(n * copies, 2.8 * EPS, rng)
    u = rng.normal(size=(n * copies, 3))
    u /= np.linalg.norm(u, axis=1)[:, None]
    return np.repeat(pos, copies, axis=0) + r[:, None] * u, np.repeat(mass / copies, copies)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--halo", type=int, default=17)
    ap.add_argument("--copies", type=int, default=8)
    args = ap.parse_args()
    agama.setUnits(mass=1, length=1, velocity=1)
    rng = np.random.default_rng(42)
    g = f"au{args.halo}"
    src = MOCK_DIR / f"{g}_potential"
    out = MOCK_DIR / f"{g}_potential_softened_test"
    out.mkdir(exist_ok=True)
    for f in ("dm.ini", "bh.ini"):
        shutil.copy(src / f, out / f)
    with h5py.File(MOCK_DIR / f"{g}_stars_mwframe.hdf5", "r") as f:
        fr = {k: f.attrs[k] for k in ("centre_box_kpc", "vcentre_kms", "rotation")}
        ps = np.column_stack([f[k][:].astype(np.float64) for k in "xyz"])
        ms = f["mass"][:].astype(np.float64)
    snap = SSD / f"halo_{args.halo}" / "snapdir_127"
    gas = au.read_particles(snap, 0, ["Masses"], fr["centre_box_kpc"], 500.0, au.read_header(snap))
    pg = gas["Coordinates"].astype(np.float64) @ fr["rotation"].T
    mg = gas["Masses"].astype(np.float64)
    for name, p, m in (("stars", ps, ms), ("gas", pg, mg)):
        inside = (np.hypot(p[:, 0], p[:, 1]) < CYL["Rmax"]) & (np.abs(p[:, 2]) < CYL["zmax"])
        sp, sm = smear(p[inside], m[inside], args.copies, rng)
        keep = (np.hypot(sp[:, 0], sp[:, 1]) < CYL["Rmax"]) & (np.abs(sp[:, 2]) < CYL["zmax"])
        agama.Potential(particles=(sp[keep], sm[keep]), **CYL).export(str(out / f"{name}.ini"))
        print(f"{name}: {inside.sum():,} particles x {args.copies} copies -> {out.name}/{name}.ini", flush=True)
    galaxies.galaxy(g)
    galaxies.GALAXIES[g]["pot_dir"] = out
    pf.build_files(g)
    print(f"family files built in {out}; check_family {pf.check_family(g):.2e}")


if __name__ == "__main__":
    main()
