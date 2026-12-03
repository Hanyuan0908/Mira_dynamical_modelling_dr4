"""The Gaia DR4 Mira sample, written in the mock-file format so that every pipeline script reads it unchanged
(user, 2026-12-03). Mirrors make_osarg_data.py.

Input: data/gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv (52,665 Miras; DR4 astrometry, systemic
line-of-sight velocities v0 from the DR4 epoch RVs, distance moduli dm from the Sanders (2023) Milky Way PL relation).
Cuts:
  - in_galactic_6d_sample == True (the catalogue's clean Galactic 6D sample: 49,371; it already excludes the LMC
    aperture, globular-cluster members and distant halo stars);
  - dm_err < 0.4 mag (the same distance-quality cut as the OSARG sample and the DR3 Mira mock target);
  - observed R < 8 kpc (the pipeline's modelling volume, as for every mock and OSARG).
Representative distance error: the MEDIAN dm_err of the sample before the R cut, stored as the file's sigma_DM (the
single number the pipeline smears the library with); per-star values in DM_err.
Positions and velocities: recomputed here from (l, b, d = 10^(dm/5 + 1) pc, pm_l*, pm_b, v0) with
observe.to_galactocentric (R0 8.122 kpc, z_sun 20.8 pc, v_sun (12.9, 245.6, 7.78) km/s: the frame of every mock), and
checked against the catalogue's own x..vz columns and against astropy.
Usage: python make_dr4_mira_data.py [--catalogue data/<csv> --out <name>.hdf5]
       default: the LMC Wesenheit-0.686 catalogue -> mock/gaia_dr4_mira_lmcw0686_observed_R8.hdf5 (2026-12-03, night; the
       Sanders 2023 MW-relation version and its libraries were deleted at the user's request)
"""
import hashlib
import os
import time

import numpy as np
import pandas as pd
import h5py
import astropy.units as u
from astropy.coordinates import SkyCoord, Galactocentric, CartesianDifferential

from common import ROOT, MOCK_DIR, rel, R0_KPC, Z_SUN_KPC, V_SUN_KMS
import observe

SRC = ROOT / "data" / "gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation.csv"
OUT = MOCK_DIR / "gaia_dr4_mira_lmcw0686_observed_R8.hdf5"
SIGMA_M_MAX = 0.4
R_MAX = 8.0


def main():
    global SRC, OUT
    import argparse
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--catalogue", default=None, help="CSV under data/ (default: the LMC Wesenheit-0.686 catalogue)")
    ap.add_argument("--out", default=None, help="output file name in mock/")
    a = ap.parse_args()
    if a.catalogue: SRC = ROOT / a.catalogue
    if a.out: OUT = MOCK_DIR / a.out
    d = pd.read_csv(SRC, low_memory=False)
    gal = d.in_galactic_6d_sample.astype(str) == "True"
    cut1 = gal & (d.dm_err < SIGMA_M_MAX) & np.isfinite(d.dm) & np.isfinite(d.v0)
    s = d[cut1].reset_index(drop=True)
    print(f"{rel(SRC)}: {len(d):,} Miras; in_galactic_6d_sample: {gal.sum():,}; and dm_err < {SIGMA_M_MAX}: {cut1.sum():,}")
    dist = 10 ** (s.dm.values / 5 + 1) / 1000.0
    print(f"distance from dm vs the catalogue's d_kpc: max relative difference {np.max(np.abs(dist / s.d_kpc - 1)):.1e}")
    # proper motions in Galactic coordinates: check the catalogue's pml/pmb against astropy for 3000 stars
    c = SkyCoord(ra=s.ra.values[:3000] * u.deg, dec=s.dec.values[:3000] * u.deg, pm_ra_cosdec=s.pmra.values[:3000] * u.mas / u.yr,
                 pm_dec=s.pmdec.values[:3000] * u.mas / u.yr, frame="icrs").galactic
    print(f"pm_l* and pm_b vs astropy (3000 stars): max |diff| {np.max(np.abs(c.pm_l_cosb.value - s.pml.values[:3000])):.1e}, "
          f"{np.max(np.abs(c.pm_b.value - s.pmb.values[:3000])):.1e} mas/yr")
    l, b, pml, pmb, vlos = s.l.values, s.b.values, s.pml.values, s.pmb.values, s.v0.values
    x, y, z, vx, vy, vz = observe.to_galactocentric(l, b, dist, pml, pmb, vlos)
    cat = s[["x", "y", "z", "vx", "vy", "vz"]].values
    mine = np.column_stack([x, y, z, vx, vy, vz])
    print(f"recomputed vs the catalogue's x..vz: max |dx| {np.max(np.abs(mine[:, :3] - cat[:, :3])):.1e} kpc, "
          f"max |dv| {np.max(np.abs(mine[:, 3:] - cat[:, 3:])):.1e} km/s")
    n = 2000
    ga = SkyCoord(l=l[:n] * u.deg, b=b[:n] * u.deg, distance=dist[:n] * u.kpc, pm_l_cosb=pml[:n] * u.mas / u.yr,
                  pm_b=pmb[:n] * u.mas / u.yr, radial_velocity=vlos[:n] * u.km / u.s, frame="galactic").transform_to(
        Galactocentric(galcen_distance=R0_KPC * u.kpc, z_sun=Z_SUN_KPC * u.kpc,
                       galcen_v_sun=CartesianDifferential(V_SUN_KMS * u.km / u.s)))
    dv = np.max(np.abs(np.column_stack([ga.v_x.value, ga.v_y.value, ga.v_z.value]) - mine[:n, 3:]))
    dx = np.max(np.abs(np.column_stack([ga.x.value, ga.y.value, ga.z.value]) - mine[:n, :3]))
    print(f"AGAMA vs astropy Galactocentric ({n} stars): max |dx| {dx:.1e} kpc, max |dv| {dv:.1e} km/s")
    sigma_dm = float(np.median(s.dm_err))
    print(f"sigma_DM = median dm_err = {sigma_dm:.4f} mag ({100 * np.log(10) / 5 * sigma_dm:.2f}% in distance); "
          f"16-84% {np.percentile(s.dm_err, 16):.3f}-{np.percentile(s.dm_err, 84):.3f}")
    R = np.hypot(x, y)
    k = R < R_MAX
    print(f"observed R < {R_MAX:g} kpc: {k.sum():,} stars (R < 6: {(R < 6).sum():,})")
    with h5py.File(OUT, "w") as f:
        for name, a in (("x", x), ("y", y), ("z", z), ("vx", vx), ("vy", vy), ("vz", vz), ("l", l), ("b", b), ("d", dist),
                        ("pml", pml), ("pmb", pmb), ("vlos", vlos), ("DM_err", s.dm_err.values), ("DM_obs", s.dm.values),
                        ("vlos_err", s.e_v0.values), ("period", s.period_used.values)):
            f[name] = np.asarray(a, float)[k]
        f["source_id"] = np.asarray(s.source_id.values)[k]
        f.attrs["sigma_DM"] = sigma_dm
        f.attrs["R_max_obs"] = R_MAX
        f.attrs["source"] = str(rel(SRC))
        f.attrs["source_md5"] = hashlib.md5(open(SRC, "rb").read()).hexdigest()
        f.attrs["source_mtime"] = time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(os.path.getmtime(SRC)))
        f.attrs["cuts"] = f"in_galactic_6d_sample, dm_err < {SIGMA_M_MAX}, finite dm and v0, observed R < {R_MAX:g} kpc"
        f.attrs["sigma_DM_definition"] = "median dm_err of the sample before the R cut"
    print(f"wrote {rel(OUT)}: {k.sum():,} stars, sigma_DM = {sigma_dm:.4f}; catalogue md5 {f.attrs['source_md5'] if False else hashlib.md5(open(SRC, 'rb').read()).hexdigest()}, "
          f"modified {time.strftime('%Y-%m-%d %H:%M:%S', time.localtime(os.path.getmtime(SRC)))}")
    Rk, vphi, Lz = R[k], -(x * vy - y * vx)[k] / R[k], (x * vy - y * vx)[k]
    for lo in (2, 4, 6):
        m = (Rk > lo) & (Rk < lo + 2) & (np.abs(z[k]) < 1)
        print(f"  {lo}-{lo + 2} kpc, |z| < 1: {m.sum():6d} stars, median v_phi {np.median(vphi[m]):6.1f} km/s (clockwise positive), "
              f"L_z < 0 for {100 * np.mean(Lz[m] < 0):.1f}%")


if __name__ == "__main__":
    main()
