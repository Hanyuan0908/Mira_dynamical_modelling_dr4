"""Does a more compact halo tracer population (more Aurora-like; user, 2026-12-11: "If we use a more compact radial profile, more similar to
Aurora, would we see a better strength matching between the CR and OLR?") change the halo chevrons of the (Omega_b, eta) grid runs?

Method: no new orbits.
- Test particles are massless, so another tracer DF is the same orbits reweighted by w = f_new(J0) / f_old(J0) at their initial actions
  J0 in the axisymmetric potential (Liouville).
- The initial conditions are regenerated exactly: tp.sample is reproducible, checked 2026-12-11, 50 particles integrated to a stored
  snapshot with zero difference. Every grid run shares them (400k cold, 400k hot, 400k halo).
- The halo DF (Dillamore et al. 2025: DoublePowerLaw, slopes 1 / 4, coefficients as tp.dfs) gets a smaller break action J0
  (500 = baseline). Its total weight is kept, so the halo has the same mass as the hot disc, as in the runs.
- Each variant's half-mass radius is reported from the weighted initial positions.
Measured as omega_eta_grid_two_target_scores.halo_scores:
- 0 < L_z < 500, |phi - phi_sun| < 15 deg, |z| < 2;
- scattered with the 'fig6' DR4 distance-error profile;
- CR / OLR chevron = weighted inward-fraction excess at R 7-9 (120-200 / 250-330 km/s);
- stream peaks (Dillamore recipe) from a weighted resample.
Also the population split at the baseline: hot disc alone, halo alone.
Usage: python halo_tracer_compactness_reweighting_chevrons.py [--replot]
Output: results/halo_tracer_compactness_reweighting_chevrons.json,
        figures/halo_tracer_compactness_reweighting_cr_olr_chevron_strengths_and_stream_offsets.png
"""
import json

import numpy as np
import agama

import solar_neighbourhood_resonances_test_particles as tp
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
import model_distance_error_scatter as MS
import omega_eta_grid_two_target_scores as G
from common import RESULTS_DIR, set_style, savefig, INK, ACCENT, BLUE_RAMP

KEY = "hunter24_vcfit"
J0S = (500.0, 350.0, 250.0, 150.0)
N = 400_000
RUNS = [(om, eta) for om in G.OMS for eta in G.ETAS]


def initial_weights():
    S = tp.sample(KEY, N, N)
    axi = tp.axi_potential(KEY)
    af = agama.ActionFinder(axi)
    J = af(S["halo"], actions=True)                                         # (J_r, J_z, J_phi)
    base = tp.dfs(axi)["halo"]
    f0 = base(J)
    r = np.sqrt(np.sum(S["halo"][:, :3] ** 2, 1))
    W, info = {}, {}
    for j0 in J0S:
        fn = agama.DistributionFunction(type="DoublePowerLaw", norm=1.0, J0=j0, slopeIn=1.0, slopeOut=4.0, coefJrIn=0.2, coefJzIn=2.5,
                                        coefJrOut=0.2, coefJzOut=2.5)
        w = fn(J) / np.maximum(f0, 1e-300)
        w *= len(w) / w.sum()                                               # same total halo weight (mass) as the baseline
        o = np.argsort(r)
        cw = np.cumsum(w[o]) / w.sum()
        info[j0] = dict(r_half=float(r[o][np.searchsorted(cw, 0.5)]), r_90=float(r[o][np.searchsorted(cw, 0.9)]),
                        ess_fraction=float(w.sum() ** 2 / np.sum(w ** 2) / len(w)))
        W[j0] = w
    return W, info


def measure(fn, wpid, dpk, rng, nboot=20):
    sim = np.load(tp.OUT / fn)
    rw, pop, pid = sim["rows"], sim["pop"], sim["pid"]
    Lz0 = rw[:, 0] * rw[:, 4]
    pre = (pop >= 1) & (Lz0 > -300) & (Lz0 < 800) & (np.abs(rw[:, 1]) < 20) & (np.abs(rw[:, 2]) < 2.5)
    sc, keep = MS.scatter_rows(rw[pre], "fig6")
    sc, pk, pp = sc[keep], pid[pre][keep], pop[pre][keep]
    Lz = sc[:, 0] * sc[:, 4]
    m = (Lz > 0) & (Lz < 500) & (np.abs(sc[:, 1]) < 15) & (np.abs(sc[:, 2]) < 2)
    R, v, pk, pp = sc[m, 0], sc[m, 3], pk[m], pp[m]
    Rc = np.array(dpk["R"])
    out = {}
    for lab, w in wpid.items():
        ww = w(pk, pp)
        res = {}
        for nm, v1, v2 in (("cr_box", 120, 200), ("olr_box", 250, 330)):
            mm = (R > 7) & (R < 9)
            neg = ww[mm & (v < -v1) & (v > -v2)].sum()
            pos = ww[mm & (v > v1) & (v < v2)].sum()
            res[nm] = float((neg - pos) / max(neg + pos, 1e-12))
        p = ww / ww.sum()
        idx = rng.choice(len(R), size=len(R), replace=True, p=p) if not np.allclose(ww, ww[0]) else np.arange(len(R))
        q = P.stream_peaks(R[idx], v[idx], pid=pk[idx], nboot=nboot)
        for k, use in (("iphicles", Rc <= 8.5), ("beret", np.ones(len(Rc), bool))):
            dd = (np.array(q[k], float) - np.array(dpk[k], float))[use]
            res[f"mean_{k}"] = float(np.nanmean(dd))
        res["n"] = int((ww > 0).sum())
        out[lab] = res
    return out


def compute():
    W, info = initial_weights()
    for j0 in J0S:
        print(f"halo J0 {j0:g}: half-mass radius {info[j0]['r_half']:.1f} kpc, r_90 {info[j0]['r_90']:.1f} kpc, effective sample "
              f"{info[j0]['ess_fraction']:.2f} of the particles", flush=True)
    off = 2 * N                                                              # halo pids follow cold and hot

    def wfun(j0=None, only=None):
        def f(pk, pp):
            w = np.ones(len(pk))
            if j0 is not None:
                h = pp == 2
                w[h] = W[j0][pk[h] - off]
            if only is not None:
                w[pp != only] = 0.0
            return w
        return f
    wpid = {f"J0 {j0:g}": wfun(j0) for j0 in J0S}
    wpid["hot disc alone"] = wfun(only=1)
    wpid["halo alone"] = wfun(only=2)
    C = np.load(P.CACHE)
    dpk = P.stream_peaks(C["f6_R"].astype(float), C["f6_vR"].astype(float), nboot=100)
    out = dict(DR4=dict(cr_box=0.277, olr_box=0.069), variants={f"{k:g}": v for k, v in info.items()}, runs={})
    rng = np.random.default_rng(7)
    for om, eta in RUNS:
        fn = G.run_file(om, eta)
        if not (tp.OUT / fn).exists():
            continue
        r = measure(fn, wpid, dpk, rng)
        out["runs"][f"{om:g}_{eta:g}"] = r
        print(f"Omega {om:6.3f} eta {eta:<6g}: " + " | ".join(f"{k}: CR {v['cr_box']:+.3f} OLR {v['olr_box']:+.3f} (ratio "
              f"{v['cr_box'] / v['olr_box'] if abs(v['olr_box']) > 1e-3 else np.nan:+.1f}) Iph {v['mean_iphicles']:+.0f} Ber {v['mean_beret']:+.0f}"
              for k, v in r.items()), flush=True)
    json.dump(out, open(RESULTS_DIR / "halo_tracer_compactness_reweighting_chevrons.json", "w"), indent=1, default=float)
    return out


def plot(out):
    import matplotlib.pyplot as plt
    set_style()
    info = {float(k): v for k, v in out["variants"].items()}
    fig, ax = plt.subplots(1, 5, figsize=(29, 6.0), layout="constrained")
    rh = [info[j0]["r_half"] for j0 in J0S]
    sel = [(31.0, 0.003), (32.914, 0.003), (32.914, 0.0015), (32.914, 0.0), (35.0, 0.003)]
    cols = [BLUE_RAMP[6], BLUE_RAMP[4], BLUE_RAMP[2], "0.45", ACCENT]
    mks = ["o", "s", "^", "D", "v"]
    for (om, eta), col, mk in zip(sel, cols, mks):
        key = f"{om:g}_{eta:g}"
        if key not in out["runs"]:
            continue
        r = out["runs"][key]
        lab = f"$\\Omega_b$ {om:g}, " + ("constant bar" if eta == 0 else f"η {eta:g}")
        for a, f in zip(ax, (lambda v: v["cr_box"], lambda v: v["olr_box"], lambda v: v["mean_iphicles"], lambda v: v["mean_beret"])):
            a.plot(rh, [f(r[f"J0 {j0:g}"]) for j0 in J0S], mk + "-", color=col, lw=1.8, ms=7, label=lab)
    for a, ref, yl, ttl in zip(ax, (0.277, 0.069, 0.0, 0.0),
                               ("CR chevron: inward-fraction excess (R 7–9)", "OLR chevron: inward-fraction excess (R 7–9)",
                                r"Iphicles: model − DR4 peak $v_R$ [km s$^{-1}$]", r"Beret: model − DR4 peak $v_R$ [km s$^{-1}$]"),
                               ("(a) CR chevron strength (dashed: DR4)", "(b) OLR chevron strength (dashed: DR4)",
                                "(c) CR stream position (0 = DR4)", "(d) OLR stream position (0 = DR4)")):
        a.axhline(ref, color=INK, ls="--", lw=1.3)
        a.set(xlabel="halo tracer half-mass radius [kpc] (smaller = more compact)", ylabel=yl, title=ttl)
        a.invert_xaxis()
    ax[1].legend(loc="center right", fontsize=10.5)
    a = ax[4]
    for (om, eta), col, mk in zip(sel, cols, mks):
        key = f"{om:g}_{eta:g}"
        if key not in out["runs"]:
            continue
        r = out["runs"][key]
        for lab, fc in (("hot disc alone", "white"), ("halo alone", col), ("J0 500", "0.85")):
            a.plot(r[lab]["olr_box"], r[lab]["cr_box"], mk, ms=10, mfc=fc, mec=col, mew=1.8)
        a.plot([r["hot disc alone"]["olr_box"], r["J0 500"]["olr_box"], r["halo alone"]["olr_box"]],
               [r["hot disc alone"]["cr_box"], r["J0 500"]["cr_box"], r["halo alone"]["cr_box"]], "-", color=col, lw=0.8)
    a.plot(0.069, 0.277, "*", ms=20, color=INK)
    a.annotate("Gaia DR4", (0.069, 0.277), xytext=(10, 4), textcoords="offset points", fontsize=11)
    xx = np.linspace(-0.1, 0.65, 10)
    a.plot(xx, 4.0 * xx, ":", color=INK, lw=1.0)
    a.text(0.05, 0.30, "CR / OLR = 4 (DR4)", fontsize=10, color="0.3", rotation=0)
    for lab, fc in (("hot disc alone", "white"), ("hot disc + halo (runs as made)", "0.85"), ("halo alone", "0.3")):
        a.plot([], [], "o", ms=9, mfc=fc, mec="0.3", mew=1.6, label=lab)
    a.legend(loc="upper right", fontsize=10.5)
    a.set(xlim=(-0.12, 0.65), ylim=(-0.02, 0.34), xlabel="OLR chevron strength", ylabel="CR chevron strength",
          title="(e) which population makes each chevron (colours: runs as in a–d)")
    fig.suptitle("Halo tracers made more compact by reweighting the same orbits (DoublePowerLaw break action J$_0$ 500 → 150; halo mass "
                 "fixed); hot disc + halo, 0 < L$_z$ < 500, scattered by the DR4 distance errors", fontsize=14)
    savefig(fig, "halo_tracer_compactness_reweighting_cr_olr_chevron_strengths_and_stream_offsets")


def main():
    import sys
    if "--replot" in sys.argv:
        plot(json.load(open(RESULTS_DIR / "halo_tracer_compactness_reweighting_chevrons.json")))
    else:
        plot(compute())


if __name__ == "__main__":
    main()
