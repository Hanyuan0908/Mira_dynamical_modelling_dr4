"""Numbers for the paper's Sect. 2.3: the bar signatures of the DR4 Mira kinematic maps against the Zhang et al. (2024a) OSARG sample and
against a barred N-body simulation observed with our distance errors (user, 2026-12-17: "compare the kinematic maps with the previous
literatures, like Bovy 2019, Hey 2023, Vislosky 2024, Zhang 2024 etc and also simulation results").

One estimator for every sample, per star (test_dr4_mira_vR_quadrupole_vs_osarg.m2): least squares of v_R on (1, cos 2phi, sin 2phi,
cos 4phi, sin 4phi) at 1 < R < 4 kpc, |z| < 1 kpc; m = 2 amplitude and the node (45 deg behind the maximum; the bar's major axis for a
bar); 200 bootstraps; all stars, near side (x < 0), far side (x > 0). Also <|v_R|/v_xy> (panel d of the maps, v_xy the in-plane speed):
the same least squares, A2/A0 and the angle of its maximum.
Samples:
  DR4 Miras   the new Galactic 6D sample (catalogue + DR4-readmitted, in_galactic_6d_sample; 52,690), and its log P <= 2.6 part;
  OSARG       Zhang et al. (2024a) LA-LPVs with DR3 RVs (mock/osarg_zhang2024_observed_R8.hdf5);
  N-body      the barred N-body (mock/nbody_stars_mwframe.hdf5, bar at 27 deg from the Sun-GC line, R0 8.122), 600,000 particles by
              mass: true positions, and observed with per-star distance-modulus errors drawn from the Mira 6D sample's dm_err
              (5 realisations; velocities re-derived from the true proper motions and line-of-sight velocities); no plane mask and
              |b| > 2 deg.
Bar angle convention: the node of the MW-like bar is negative (the near end at l > 0); the true N-body bar is at -27 deg.
Usage: python compare_mira_kinematic_maps_with_osarg_and_nbody.py
Output: results/compare_mira_kinematic_maps_with_osarg_and_nbody.{csv,txt}
"""
import h5py
import numpy as np
import pandas as pd

from common import MOCK_DIR, DATA_DIR, ROOT
from observe import to_galactic, to_galactocentric
from test_dr4_mira_vR_quadrupole_vs_osarg import m2

RNG = np.random.default_rng(20261217)
CAT = DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_lmc_wesenheit0686_relation_plus_dr4_readmitted.csv"
OUT = ROOT / "results" / "compare_mira_kinematic_maps_with_osarg_and_nbody"


def frac_m2(df, rlo=1, rhi=4, zcut=1.0):
    """<|v_R|/v_xy> m = 2: A2/A0 and the angle of the maximum [deg], per-star least squares."""
    x, y, z, vx, vy = (df[c].to_numpy() for c in ["x", "y", "z", "vx", "vy"])
    R = np.hypot(x, y)
    s = (np.abs(z) < zcut) & (R > rlo) & (R < rhi)
    x, y, vx, vy, R = x[s], y[s], vx[s], vy[s], R[s]
    phi = np.arctan2(y, x)
    vR = (x * vx + y * vy) / R
    f = np.abs(vR) / np.hypot(vx, vy)
    X = np.column_stack([np.ones_like(phi), np.cos(2 * phi), np.sin(2 * phi), np.cos(4 * phi), np.sin(4 * phi)])
    a = np.linalg.lstsq(X, f, rcond=None)[0]
    return np.hypot(a[1], a[2]) / a[0], (0.5 * np.degrees(np.arctan2(a[2], a[1])) + 90) % 180 - 90


def row(lab, df, nboot=200):
    qa, qn, qf = m2(df, 1, 4, nboot), m2(df[df["x"] < 0], 1, 4, nboot), m2(df[df["x"] > 0], 1, 4, nboot)
    a2, ang = frac_m2(df)
    return dict(sample=lab, N=qa["N"], amp=qa["amp"], amp_err=qa["amp_err"], node=qa["node"], node_err=qa["node_err"],
                near=qn["amp"], near_err=qn["amp_err"], near_node=qn["node"], far=qf["amp"], far_err=qf["amp_err"], far_node=qf["node"],
                far_over_near=qf["amp"] / qn["amp"], frac_A2_A0=a2, frac_angle=ang)


def main():
    rows = []
    c = pd.read_csv(CAT, low_memory=False, usecols=["x", "y", "z", "vx", "vy", "vz", "dm_err", "logp", "in_galactic_6d_sample"])
    c = c[c.in_galactic_6d_sample.astype(bool)]
    assert len(c) == 52690, len(c)
    rows.append(row("DR4 Miras, all (new sample)", c))
    rows.append(row("DR4 Miras, log P <= 2.6", c[c.logp <= 2.6]))
    with h5py.File(MOCK_DIR / "osarg_zhang2024_observed_R8.hdf5", "r") as f:
        o = pd.DataFrame({k: f[k][:].astype(np.float64) for k in ["x", "y", "z", "vx", "vy", "vz"]})
    rows.append(row("OSARG, Zhang+2024a (DR3)", o))
    with h5py.File(MOCK_DIR / "nbody_stars_mwframe.hdf5", "r") as f:
        mass = f["mass"][:]
        idx = np.sort(RNG.choice(len(mass), 600000, replace=False, p=mass / mass.sum()))
        x, y, z, vx, vy, vz = (f[k][:][idx].astype(np.float64) for k in ["x", "y", "z", "vx", "vy", "vz"])
    rows.append(row("N-body, true positions", pd.DataFrame({"x": x, "y": y, "z": z, "vx": vx, "vy": vy})))
    obs = to_galactic(x, y, z, vx, vy, vz)
    dme = c.dm_err.dropna().to_numpy()
    for lab, bmin in [("N-body, Mira distance errors", 0.0), ("N-body, Mira distance errors, |b| > 2 deg", 2.0)]:
        keep = np.abs(obs["b"]) > bmin
        rr = []
        for _ in range(5):
            d = obs["d"][keep] * 10 ** (0.2 * RNG.choice(dme, keep.sum()) * RNG.standard_normal(keep.sum()))
            X, Y, Z, VX, VY, VZ = to_galactocentric(obs["l"][keep], obs["b"][keep], d, obs["pml"][keep], obs["pmb"][keep], obs["vlos"][keep])
            rr.append(row(lab, pd.DataFrame({"x": X, "y": Y, "z": Z, "vx": VX, "vy": VY}), nboot=20))
        t = pd.DataFrame(rr)
        m = t.drop(columns="sample").mean().to_dict()
        s = t.drop(columns="sample").std().to_dict()
        m.update(sample=lab + " (mean of 5)", amp_err=s["amp"], node_err=s["node"], near_err=s["near"], far_err=s["far"])
        rows.append(m)
    t = pd.DataFrame(rows)
    t.to_csv(OUT.with_suffix(".csv"), index=False)
    L = [f"dm_err of the Mira 6D sample: median {np.median(dme):.3f} mag ({100 * np.log(10) / 5 * np.median(dme):.1f}%)",
         "v_R m = 2 at 1 < R < 4 kpc, |z| < 1 kpc (amplitude km/s, node deg; near x < 0, far x > 0); <|v_R|/v_xy> m = 2 A2/A0 and angle:"]
    for r in rows:
        L.append(f"  {r['sample']}: N {r['N']:,.0f}; all {r['amp']:.1f} +- {r['amp_err']:.1f} at {r['node']:+.1f} +- {r['node_err']:.1f}; "
                 f"near {r['near']:.1f} +- {r['near_err']:.1f} at {r['near_node']:+.1f}; far {r['far']:.1f} +- {r['far_err']:.1f} at "
                 f"{r['far_node']:+.1f}; far/near {r['far_over_near']:.2f}; |v_R|/v_xy A2/A0 {r['frac_A2_A0']:.3f} at {r['frac_angle']:+.1f}")
    txt = "\n".join(L)
    OUT.with_suffix(".txt").write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
