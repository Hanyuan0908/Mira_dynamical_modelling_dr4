"""Value-added catalogue (VAC) of the Gaia DR4 RV sample: distances, 6D Galactocentric phase space, cylindrical velocities, energy,
angular momentum, actions and orbit extremes in the McMillan (2017) potential (user, 2026-12-08: "derive a value-added-catalogue for
the Gaia RV sample (all of them no matter distance quality as long as we derive it correctly) for the dynamical quantities: x, y, z,
vx, vy, vz, R, phi, vR, vphi, E, Lz, R_apo, R_peri, Z_max, JR, Jphi, Jz ... AGAMA and astropy using McMillan17"; decisions (user,
2026-12-08): v1 now for the stars computable from gaia_source and add the 6.0 M without bias / parallax / PM later; one orbit per star;
published RV errors).

Input: ~/mira_dr4_runs/gaia_dr4_rv_all/*chunk_*.parquet (84,325,724 rows; gaia_dr4_rv_complement_query.py). One output file per input
file, same name, in ~/mira_dr4_runs/gaia_dr4_rv_vac/chunks/ (row-aligned, every input row kept, vac_flag says what was computable).
Method:
  distances  gaia_dr4_distances.posterior: parallax - tentative_parallax_bias, error sqrt((1.10 sigma)^2 + (5 uas)^2), Bailer-Jones+21
             GGD prior; median / 16 % / 84 % / mode, and K_MC = 20 posterior draws per star.
  frame      astropy Galactocentric with common.py's Sun: R0 = 8.122 kpc, z_sun = 20.8 pc, v_sun = (12.9, 245.6, 7.78) km/s; the Sun at
             x = -R0, y towards l = 90 deg, z to the NGP (PROGRESS.md "Conventions"). R = hypot(x, y); phi = arctan2(y, x) [rad] (Sun at
             +-pi); vR = (x vx + y vy) / R; vphi = -(x vy - y vx) / R (positive along Galactic rotation); Lz = x vy - y vx (NEGATIVE for
             prograde orbits in this frame; AGAMA's Jphi = Lz, same sign).
  potential  AGAMA McMillan17.ini (units kpc, km/s, Msun). E = Phi + v^2/2 [km^2 s^-2]. Actions JR, Jz, Jphi [kpc km/s] with the Staeckel
             fudge (agama.ActionFinder, no interpolation); NaN for unbound (E >= 0).
  orbits     one orbit per star at the point estimate (posterior-median distance, catalogue PM and RV): 20 circular periods Tcirc(E),
             100 samples per period, dprkn8, accuracy 1e-5 (benchmark 2026-12-08: median errors < 0.1 %; 99th percentile 0.6 % in R_apo,
             3 % R_peri, 3.7 % z_max, 8 % r_peri vs a 40-period, 1e-10 reference). R_peri / R_apo = min / max CYLINDRICAL R; r_peri /
             r_apo = min / max SPHERICAL r; z_max = max |z|.
  Monte Carlo K_MC = 20 draws per star: distance from the posterior, (pmra, pmdec) bivariate normal with errors x1.10 and pmra_pmdec_corr,
             RV normal with radial_velocity_error as published. Columns <q>_p16 / _p50 / _p84 for x..Jz; phi percentiles unwrapped about the
             point value; actions' percentiles over bound draws only, f_unbound_mc = fraction of unbound draws.
  vac_flag   bits: 1 no tentative_parallax_bias (SEAPipe / crowded-field solutions), 2 no parallax, 4 no proper motion, 8 unbound at the
             point estimate (no actions, no orbit), 16 orbit integration failed. Rows with 1, 2 or 4 have only source_id and vac_flag.
Memory: ~2-2.5 GB per worker (files <= 1.2 M rows). Run with scripts/memory_guard.sh watch "gaia_dr4_rv_vac.py".
Usage: python gaia_dr4_rv_vac.py test                      (one small file -> vac/test/, timings and sanity checks)
       python gaia_dr4_rv_vac.py run --worker i --nworkers n
       python gaia_dr4_rv_vac.py finish                    (verify row alignment of all chunks, counts per flag, manifest.json)
       python gaia_dr4_rv_vac.py summary                   (consistency checks on every row -> results/gaia_dr4_rv_vac_summary.json)
"""
import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).parent))
from gaia_dr4_distances import Prior, posterior, healpix5, K_INFL, SIG_Z, RV_ALL, VAC     # noqa: E402
from common import R0_KPC, Z_SUN_KPC, V_SUN_KMS                                           # noqa: E402

K_MC = 20
OUT = VAC / "chunks"
COLS_IN = ["source_id", "ra", "dec", "parallax", "parallax_error", "tentative_parallax_bias", "pmra", "pmdec", "pmra_error",
           "pmdec_error", "pmra_pmdec_corr", "radial_velocity", "radial_velocity_error"]
MCQ = ["x", "y", "z", "vx", "vy", "vz", "R", "phi", "vR", "vphi", "E", "Lz", "JR", "Jphi", "Jz"]
ORB = ["R_peri", "R_apo", "r_peri", "r_apo", "z_max"]
ORB_NCIRC, ORB_PER, ORB_ACC, ORB_METHOD, ORB_BATCH = 20, 100, 1e-5, "dprkn8", 5000


def setup():
    import agama
    import astropy.units as u
    from astropy.coordinates import Galactocentric, CartesianDifferential
    agama.setUnits(length=1, velocity=1, mass=1)
    pot = agama.Potential(agama.__file__.replace("__init__.py", "data/McMillan17.ini"))
    gc = Galactocentric(galcen_distance=R0_KPC * u.kpc, z_sun=Z_SUN_KPC * u.kpc, galcen_v_sun=CartesianDifferential(V_SUN_KMS * u.km / u.s))
    return agama, pot, agama.ActionFinder(pot), gc


def to_gc_astropy(gc, ra, dec, d_kpc, pmra, pmdec, rv):
    """reference transform (astropy SkyCoord); ~70k stars/s"""
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    c = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, distance=d_kpc * u.kpc, pm_ra_cosdec=pmra * u.mas / u.yr, pm_dec=pmdec * u.mas / u.yr,
                 radial_velocity=rv * u.km / u.s, frame="icrs").transform_to(gc)
    return np.column_stack([c.x.to_value(u.kpc), c.y.to_value(u.kpc), c.z.to_value(u.kpc),
                            c.v_x.to_value(u.km / u.s), c.v_y.to_value(u.km / u.s), c.v_z.to_value(u.km / u.s)])


_AFF = {}


def _affine(gc):
    """astropy's ICRS -> Galactocentric map is affine: x_gc = A x_icrs + b, v_gc = A v_icrs + v0. A, b, v0 are read off astropy itself
    by transforming the barycentre and unit vectors (positions in kpc, velocities in km/s)."""
    if id(gc) not in _AFF:
        import astropy.units as u
        from astropy.coordinates import ICRS, CartesianRepresentation, CartesianDifferential
        e = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float).T
        c = ICRS(CartesianRepresentation(e * u.kpc, differentials=CartesianDifferential(e * u.km / u.s))).transform_to(gc)
        P = np.vstack([c.x.to_value(u.kpc), c.y.to_value(u.kpc), c.z.to_value(u.kpc)]).T
        V = np.vstack([c.v_x.to_value(u.km / u.s), c.v_y.to_value(u.km / u.s), c.v_z.to_value(u.km / u.s)]).T
        A, Av = (P[1:] - P[0]).T, (V[1:] - V[0]).T
        assert np.allclose(A, Av, atol=1e-12), "position and velocity rotations differ"
        k = (1 * u.mas / u.yr * u.kpc).to(u.km / u.s, u.dimensionless_angles()).value    # 4.74047...
        _AFF[id(gc)] = (A, P[0], V[0], k)
    return _AFF[id(gc)]


def to_gc(gc, ra, dec, d_kpc, pmra, pmdec, rv):
    """same as to_gc_astropy (checked to < 1e-9 kpc and km/s in `test`), with numpy only"""
    A, b, v0, k = _affine(gc)
    a, de = np.deg2rad(ra), np.deg2rad(dec)
    ca, sa, cd, sd = np.cos(a), np.sin(a), np.cos(de), np.sin(de)
    n = np.column_stack([cd * ca, cd * sa, sd])
    ea = np.column_stack([-sa, ca, np.zeros_like(a)])
    ed = np.column_stack([-sd * ca, -sd * sa, cd])
    pos = d_kpc[:, None] * n
    vel = rv[:, None] * n + (k * d_kpc)[:, None] * (pmra[:, None] * ea + pmdec[:, None] * ed)
    return np.hstack([pos @ A.T + b, vel @ A.T + v0])


def derived(w, pot, af):
    """w: (N, 6) -> dict of the 15 MCQ quantities"""
    x, y, z, vx, vy, vz = w.T
    R = np.hypot(x, y)
    Lz = x * vy - y * vx
    E = pot.potential(np.ascontiguousarray(w[:, :3])) + 0.5 * (vx ** 2 + vy ** 2 + vz ** 2)
    J = np.full((len(w), 3), np.nan)
    b = E < 0
    if b.any():
        J[b] = af(np.ascontiguousarray(w[b]))
    return dict(x=x, y=y, z=z, vx=vx, vy=vy, vz=vz, R=R, phi=np.arctan2(y, x), vR=(x * vx + y * vy) / R, vphi=-Lz / R, E=E, Lz=Lz,
                JR=J[:, 0], Jz=J[:, 1], Jphi=J[:, 2])


def nanpct(v, ps=(16, 50, 84)):
    """= np.nanpercentile(v, ps, axis=1) (linear interpolation), ~40x faster: sort (NaN last) and interpolate within each row's
    finite part; rows without finite values give NaN"""
    s = np.sort(v, axis=1)
    nb = np.isfinite(v).sum(1)
    out = np.full((len(ps), len(v)), np.nan)
    has = nb > 0
    r = np.flatnonzero(has)
    for j, p in enumerate(ps):
        pos = p / 100 * (nb[has] - 1)
        lo = np.floor(pos).astype(int)
        hi = np.minimum(lo + 1, nb[has] - 1)
        out[j, has] = s[r, lo] + (pos - lo) * (s[r, hi] - s[r, lo])
    return out


def orbit_extremes(agama, pot, w, E):
    out = np.full((len(w), 5), np.nan)
    for s in range(0, len(w), ORB_BATCH):
        ic, e = np.ascontiguousarray(w[s:s + ORB_BATCH]), E[s:s + ORB_BATCH]
        tc = pot.Tcirc(e)
        ok = np.isfinite(tc) & (tc > 0)
        if not ok.any():
            continue
        res = agama.orbit(potential=pot, ic=ic[ok], time=ORB_NCIRC * tc[ok], trajsize=ORB_NCIRC * ORB_PER + 1, accuracy=ORB_ACC,
                          method=ORB_METHOD)
        ext = np.full((ok.sum(), 5), np.nan)
        for k, (_, tr) in enumerate(res):
            if tr is None or len(tr) < 2:
                continue
            Rc = np.hypot(tr[:, 0], tr[:, 1])
            rs = np.sqrt(Rc ** 2 + tr[:, 2] ** 2)
            ext[k] = Rc.min(), Rc.max(), rs.min(), rs.max(), np.abs(tr[:, 2]).max()
        tmp = np.full((len(ic), 5), np.nan)
        tmp[ok] = ext
        out[s:s + ORB_BATCH] = tmp
    return out


def process(fn, ctx, prior, out_dir, seed, mc_batch=50000, log=print):
    agama, pot, af, gc = ctx
    t0 = time.time()
    d = pq.read_table(fn, columns=COLS_IN).to_pandas()
    N = len(d)
    flag = np.zeros(N, np.int16)
    flag |= np.where(d.tentative_parallax_bias.isna(), 1, 0).astype(np.int16)
    flag |= np.where(d.parallax.isna() | ~(d.parallax_error > 0), 2, 0).astype(np.int16)
    flag |= np.where(d.pmra.isna() | d.pmdec.isna(), 4, 0).astype(np.int16)
    ok = flag == 0
    io_ = np.flatnonzero(ok)
    cols = {"source_id": d.source_id.to_numpy(np.int64)}
    f32 = lambda: np.full(N, np.nan, np.float32)                                   # noqa: E731
    plx_c = (d.parallax - d.tentative_parallax_bias).to_numpy()
    sig = np.sqrt((K_INFL * d.parallax_error.to_numpy()) ** 2 + SIG_Z ** 2)
    rng = np.random.default_rng(seed)
    o = posterior(plx_c[io_], sig[io_], healpix5(cols["source_id"][io_]), prior, nsamp=K_MC, rng=rng)
    t_dist = time.time() - t0
    for k, v in (("parallax_corrected", plx_c), ("parallax_error_inflated", sig)):
        a = f32(); a[io_] = v[io_]; cols[k] = a
    for k, src in (("dist_p50", "r_med"), ("dist_p16", "r_lo"), ("dist_p84", "r_hi"), ("dist_mode", "r_mode")):
        a = f32(); a[io_] = o[src] / 1000; cols[k] = a                                    # kpc
    samples = o["samples"] / 1000                                                           # (n_ok, K) kpc
    del o
    # point estimate
    t1 = time.time()
    dd = d.iloc[io_]
    wp = to_gc(gc, dd.ra.to_numpy(), dd.dec.to_numpy(), cols["dist_p50"][io_].astype(float), dd.pmra.to_numpy(), dd.pmdec.to_numpy(),
               dd.radial_velocity.to_numpy())
    qp = derived(wp, pot, af)
    for k in MCQ:
        a = f32(); a[io_] = qp[k]; cols[k] = a
    unb = ~(qp["E"] < 0)
    flag[io_[unb]] |= 8
    t_point = time.time() - t1
    # Monte Carlo
    t2 = time.time()
    mc = {f"{k}_{p}": f32() for k in MCQ for p in ("p16", "p50", "p84")}
    fu = f32()
    e_ra, e_de = K_INFL * dd.pmra_error.to_numpy(), K_INFL * dd.pmdec_error.to_numpy()
    rho = np.clip(dd.pmra_pmdec_corr.fillna(0).to_numpy(), -0.999, 0.999)
    for s in range(0, len(io_), mc_batch):
        sl = slice(s, s + mc_batch)
        m = len(io_[sl])
        z1, z2, z3 = rng.standard_normal((3, m, K_MC))
        pa_ = dd.pmra.to_numpy()[sl, None] + e_ra[sl, None] * z1
        pd_ = dd.pmdec.to_numpy()[sl, None] + e_de[sl, None] * (rho[sl, None] * z1 + np.sqrt(1 - rho[sl, None] ** 2) * z2)
        rv_ = dd.radial_velocity.to_numpy()[sl, None] + dd.radial_velocity_error.to_numpy()[sl, None] * z3
        rep = lambda a: np.repeat(a[sl], K_MC)                                        # noqa: E731
        w = to_gc(gc, rep(dd.ra.to_numpy()), rep(dd.dec.to_numpy()), samples[sl].ravel().astype(float), pa_.ravel(), pd_.ravel(), rv_.ravel())
        q = derived(w, pot, af)
        del w
        for k in MCQ:
            v = q[k].reshape(m, K_MC)
            if k == "phi":                                                             # unwrap about the point value
                ph0 = qp["phi"][sl][:, None]
                v = ph0 + (v - ph0 + np.pi) % (2 * np.pi) - np.pi
            pc = nanpct(v)
            if k == "phi":
                pc = (pc + np.pi) % (2 * np.pi) - np.pi
            for j, p in enumerate(("p16", "p50", "p84")):
                mc[f"{k}_{p}"][io_[sl]] = pc[j]
        fu[io_[sl]] = np.mean(~(q["E"].reshape(m, K_MC) < 0), axis=1)
        del q
    cols.update(mc)
    cols["f_unbound_mc"] = fu
    t_mc = time.time() - t2
    # orbits at the point estimate
    t3 = time.time()
    ex = np.full((len(io_), 5), np.nan)
    b = ~unb
    ex[b] = orbit_extremes(agama, pot, wp[b], qp["E"][b])
    bad = b & ~np.isfinite(ex).all(1)
    flag[io_[bad]] |= 16
    for j, k in enumerate(ORB):
        a = f32(); a[io_] = ex[:, j]; cols[k] = a
    t_orb = time.time() - t3
    cols["vac_flag"] = flag
    order = ["source_id", "vac_flag", "parallax_corrected", "parallax_error_inflated", "dist_p50", "dist_p16", "dist_p84", "dist_mode"] \
        + MCQ + ORB + [f"{k}_{p}" for k in MCQ for p in ("p16", "p50", "p84")] + ["f_unbound_mc"]
    tab = pa.table({k: cols[k] for k in order})
    out = out_dir / fn.name
    pq.write_table(tab, out.with_suffix(".tmp"))
    out.with_suffix(".tmp").rename(out)
    tt = time.time() - t0
    log(f"{fn.name}: {N:,} rows, {len(io_):,} computed, {int(unb.sum()):,} unbound, {int(bad.sum())} orbit failures; "
        f"{tt:.0f} s (dist {t_dist:.0f}, point {t_point:.0f}, MC {t_mc:.0f}, orbits {t_orb:.0f}) {time.strftime('%H:%M:%S')}")
    return dict(rows=N, computed=len(io_), seconds=tt, dist=t_dist, point=t_point, mc=t_mc, orbits=t_orb)


def files():
    return sorted(RV_ALL.glob("*chunk_*.parquet"))


def test():
    """smallest input file; timings; sanity checks against known solar-neighbourhood numbers"""
    fs = sorted(files(), key=lambda f: f.stat().st_size)
    fn = [f for f in fs if pq.read_metadata(f).num_rows > 20000][0]
    out_dir = VAC / "test"
    out_dir.mkdir(parents=True, exist_ok=True)
    ctx, prior = setup(), Prior()
    rng = np.random.default_rng(5)                         # fast transform vs astropy, 200k random stars over the sky, 0.01-100 kpc
    nn = 200000
    args = (rng.uniform(0, 360, nn), np.rad2deg(np.arcsin(rng.uniform(-1, 1, nn))), 10 ** rng.uniform(-2, 2, nn),
            rng.normal(0, 50, nn), rng.normal(0, 50, nn), rng.normal(0, 200, nn))
    t = time.time(); wa = to_gc_astropy(ctx[3], *args); ta = time.time() - t
    t = time.time(); wf = to_gc(ctx[3], *args); tf = time.time() - t
    dmax = np.abs(wa - wf).max(0)
    print(f"transform check: max |numpy - astropy| x,y,z {dmax[:3].max():.1e} kpc, vx,vy,vz {dmax[3:].max():.1e} km/s; "
          f"astropy {nn / ta:,.0f} /s, numpy {nn / tf:,.0f} /s")
    assert dmax[:3].max() < 1e-9 and dmax[3:].max() < 1e-9
    r = process(fn, ctx, prior, out_dir, seed=0)
    v = pd.read_parquet(out_dir / fn.name)
    ok = v.vac_flag & 7 == 0
    near = ok & (v.dist_p84 - v.dist_p16 < 0.1 * v.dist_p50) & (v.dist_p50 < 0.5)
    print(json.dumps(r, indent=1))
    print(f"rows {len(v):,}; computed {ok.sum():,}; flags: " + ", ".join(f"{b}: {int((v.vac_flag & b > 0).sum()):,}" for b in (1, 2, 4, 8, 16)))
    print(f"near (< 0.5 kpc, <10 % dist err, N {near.sum():,}): median R {v.R[near].median():.3f}, |z| {v.z[near].abs().median():.3f} kpc; "
          f"median vphi {v.vphi[near].median():.1f}, vR {v.vR[near].median():.1f}, vz {v.vz[near].median():.1f} km/s; "
          f"median Lz {v.Lz[near].median():.0f}, Jphi {v.Jphi[near].median():.0f}; median JR {v.JR[near].median():.1f}, Jz {v.Jz[near].median():.2f}")
    b = (v.vac_flag == 0)
    print(f"  orbit sanity (all {b.sum():,} bound): R_peri <= R <= R_apo {np.mean((v.R_peri[b] <= v.R[b] * 1.0001) & (v.R[b] <= v.R_apo[b] * 1.0001)):.4f}; "
          f"z_max >= |z| {np.mean(v.z_max[b] >= v.z[b].abs() * 0.9999):.4f}; r_peri >= R_peri {np.mean(v.r_peri[b] >= v.R_peri[b] * 0.9999):.4f}; "
          f"r_apo >= R_apo {np.mean(v.r_apo[b] >= v.R_apo[b] * 0.9999):.4f}")
    ref = out_dir / "reference_astropy_previous_run.parquet"
    if ref.exists():                                       # the first test run used the astropy transform and the per-row quantiles
        w = pd.read_parquet(ref)
        assert (w.source_id.to_numpy() == v.source_id.to_numpy()).all()
        for k in ["dist_p50", "x", "vphi", "E", "JR", "Jz", "R_apo", "z_max", "x_p16", "vphi_p84", "phi_p16", "JR_p50", "Jz_p84", "E_p16"]:
            print(f"  vs the first run (astropy, nanpercentile): {k} max |rel diff| {np.nanmax(np.abs(v[k] / w[k] - 1)):.1e}, "
                  f"NaN mismatch {int((v[k].isna() != w[k].isna()).sum())}")
    print(f"  point vs MC p50 (all computed): median |ln(R/R_p50)| {np.nanmedian(np.abs(np.log(v.R[ok] / v.R_p50[ok]))):.2e}; "
          f"median |E - E_p50| / |E| {np.nanmedian(np.abs(v.E[ok] - v.E_p50[ok]) / np.abs(v.E[ok])):.2e}")
    print("  columns:", len(v.columns), list(v.columns)[:12], "...")


def free_memory():
    """macOS: (system-wide memory free percentage, kernel pressure level 1/2/4), as in scripts/memory_guard.sh"""
    import re
    import subprocess
    o = subprocess.run(["memory_pressure"], capture_output=True, text=True).stdout
    m = re.search(r"free percentage:\s*(\d+)%", o)
    lv = subprocess.run(["sysctl", "-n", "kern.memorystatus_vm_pressure_level"], capture_output=True, text=True).stdout.strip()
    return (int(m.group(1)) if m else 100), (int(lv) if lv.isdigit() else 1)


def run(worker, nworkers, min_free=40):
    OUT.mkdir(parents=True, exist_ok=True)
    fs = files()[worker::nworkers]
    todo = [f for f in fs if not (OUT / f.name).exists()]
    logf = open(VAC / f"run_worker{worker}.log", "a")

    def log(s):
        print(s, flush=True)
        logf.write(s + "\n"); logf.flush()
    log(f"=== worker {worker}/{nworkers} start {time.strftime('%Y-%m-%d %H:%M:%S')}: {len(todo)} of {len(fs)} files to do; "
        f"waits for >= {min_free} % free memory before each file")
    ctx, prior = setup(), Prior()
    for fn in todo:
        waited = 0
        while True:                                  # cooperative gate: never hold other jobs' memory gates (35 %) shut
            f, lv = free_memory()
            if f >= min_free and lv < 4:
                break
            if waited % 600 == 0:
                log(f"  waiting for memory: {f} % free (need {min_free}), pressure level {lv} {time.strftime('%H:%M:%S')}")
            time.sleep(60)
            waited += 60
        seed = int(fn.stem.split("_")[-1]) + (0 if fn.name.startswith("plx5") else 100000)
        process(fn, ctx, prior, OUT, seed=seed, log=log)
    log(f"=== worker {worker} done {time.strftime('%Y-%m-%d %H:%M:%S')}")


def finish():
    fs = files()
    outs = [OUT / f.name for f in fs]
    missing = [o.name for o in outs if not o.exists()]
    assert not missing, f"{len(missing)} chunks missing, e.g. {missing[:3]}"
    n, cnt, nbound = 0, {b: 0 for b in (1, 2, 4, 8, 16)}, 0
    for f, o in zip(fs, outs):
        a = pq.read_table(f, columns=["source_id"]).column(0).to_numpy()
        t = pq.read_table(o, columns=["source_id", "vac_flag"])
        assert (t.column(0).to_numpy() == a).all(), f"row order differs in {o.name}"
        fl = t.column(1).to_numpy()
        n += len(fl)
        for b in cnt:
            cnt[b] += int((fl & b > 0).sum())
        nbound += int(((fl & 7) == 0).sum())
    size = sum(o.stat().st_size for o in outs)
    man = dict(rows=n, computed=nbound, flag_counts={str(k): v for k, v in cnt.items()}, GB=size / 1e9, k_mc=K_MC, k_infl=K_INFL,
               sig_z_mas=SIG_Z, r0_kpc=R0_KPC, z_sun_kpc=Z_SUN_KPC, v_sun_kms=V_SUN_KMS, potential="AGAMA McMillan17.ini",
               orbits=dict(n_circular_periods=ORB_NCIRC, samples_per_period=ORB_PER, accuracy=ORB_ACC, method=ORB_METHOD),
               date=time.strftime("%Y-%m-%d"))
    json.dump(man, open(VAC / "manifest.json", "w"), indent=1)
    print(json.dumps(man, indent=1))


def summary():
    """consistency checks on every row of the finished VAC, distance-quality statistics, unbound-star RVs; writes
    results/gaia_dr4_rv_vac_summary.json. Reads one chunk at a time (< 1 GB)."""
    from common import RESULTS_DIR
    tol = 1e-4
    c = dict(rows=0, computed=0, bound=0, viol_R_in_peri_apo=0, viol_zmax=0, viol_rperi=0, viol_rapo=0, neg_actions=0, max_abs_jphi_minus_lz=0.0,
             viol_pct_order=0, unbound_rv_gt500=0, unbound=0, computed_rv_gt500=0, finite_orbit=0)
    fe, sn, rng = [], [], np.random.default_rng(0)
    for f in files():
        v = pd.read_parquet(OUT / f.name)
        rv = pq.read_table(f, columns=["radial_velocity"]).column(0).to_numpy(zero_copy_only=False)
        comp = (v.vac_flag & 7) == 0
        b = v.vac_flag == 0
        u = comp & ((v.vac_flag & 8) > 0)
        c["rows"] += len(v); c["computed"] += int(comp.sum()); c["bound"] += int(b.sum()); c["unbound"] += int(u.sum())
        c["unbound_rv_gt500"] += int((u & (np.abs(rv) > 500)).sum()); c["computed_rv_gt500"] += int((comp & (np.abs(rv) > 500)).sum())
        w = v[b]
        c["finite_orbit"] += int(np.isfinite(w[ORB].to_numpy()).all(1).sum())
        c["viol_R_in_peri_apo"] += int((~((w.R_peri <= w.R * (1 + tol)) & (w.R <= w.R_apo * (1 + tol)))).sum())
        c["viol_zmax"] += int((w.z_max < w.z.abs() * (1 - tol)).sum())
        c["viol_rperi"] += int((w.r_peri < w.R_peri * (1 - tol)).sum())
        c["viol_rapo"] += int((w.r_apo < w.R_apo * (1 - tol)).sum())
        c["neg_actions"] += int(((w.JR < 0) | (w.Jz < 0)).sum())
        c["max_abs_jphi_minus_lz"] = max(c["max_abs_jphi_minus_lz"], float(np.nanmax(np.abs(w.Jphi - w.Lz))) if len(w) else 0.0)
        for k in [q for q in MCQ if q != "phi"]:
            a, m_, z = v[f"{k}_p16"], v[f"{k}_p50"], v[f"{k}_p84"]
            ok = a.notna() & m_.notna() & z.notna()
            c["viol_pct_order"] += int((ok & ~((a <= m_ + 1e-6 * np.abs(m_)) & (m_ <= z + 1e-6 * np.abs(m_)))).sum())
        s = comp & (rng.random(len(v)) < 0.01)
        fe.append(((v.dist_p84 - v.dist_p16) / (2 * v.dist_p50))[s].to_numpy())
        n = b & (v.dist_p50 < 0.5) & ((v.dist_p84 - v.dist_p16) < 0.1 * v.dist_p50)
        sn.append(v.loc[n, ["vR", "vphi", "vz", "JR", "Jz", "z_max"]].to_numpy())
    fe, sn = np.concatenate(fe), np.concatenate(sn)
    c["fractional_distance_error_1pc_sample"] = {f"p{p}": float(np.percentile(fe, p)) for p in (10, 25, 50, 75, 90)}
    c["fraction_distance_error_lt"] = {str(t): float(np.mean(fe < t)) for t in (0.05, 0.1, 0.2, 0.5)}
    c["solar_neighbourhood_lt0.5kpc_err_lt10pc"] = dict(N=len(sn), **{f"median_{k}": float(np.median(sn[:, j])) for j, k in
                                                                    enumerate(["vR", "vphi", "vz", "JR", "Jz", "z_max"])})
    json.dump(c, open(RESULTS_DIR / "gaia_dr4_rv_vac_summary.json", "w"), indent=1)
    print(json.dumps(c, indent=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["test", "run", "finish", "summary"])
    ap.add_argument("--worker", type=int, default=0)
    ap.add_argument("--nworkers", type=int, default=1)
    a = ap.parse_args()
    if a.mode == "test":
        test()
    elif a.mode == "run":
        run(a.worker, a.nworkers)
    elif a.mode == "summary":
        summary()
    else:
        finish()


if __name__ == "__main__":
    main()
