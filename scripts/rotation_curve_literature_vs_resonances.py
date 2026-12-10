"""Which published Milky Way rotation curve makes the solar-neighbourhood resonance features agree best with OUR pattern speed
(Omega_b 32.91)? (user, 2026-12-10: "Let's adopt the most up-to-date rotation curve of the MW. See how much the literature agrees, and
which one agrees the resonances the best with our pattern speed")

Curves: tabulated v_c(R) collected from the papers (scratchpad rotation_curves/*.csv, summary.json; extracted from the papers' sources /
tables), copied to results/rotation_curves_literature/. Each is used (a) as published and (b) shifted to our standard frame (R0 8.178,
v_phi,sun 247.4): v(R) -> v(R - dR0) + dv with the paper's own R0 and solar azimuthal velocity (FRAMES below, from summary.json).
Model: the adopted bar (Omega_b 32.91, slowing eta 0.003, bar age as adopted) with the axisymmetric part unchanged inside 6 kpc and
following the curve beyond 7.5 kpc (rotation_curve_outer_correction.py).
Diagnostics (positions only; amplitudes not used, Decision (user) 2026-12-09):
  1. circular-orbit CR and OLR (R and L_z / R0);
  2. local A(v_phi) at the Sun (300 pc, cold disc sigma_R 40, backward integration) for the bar alone and the bar + the m = 2 spiral of
     #69: Hercules peak (max in 150-200), end of the outward region (first + -> - crossing above 200), Sirius/Horn trough (min in
     235-270), its upper edge (first - -> + crossing above the trough), OLR-region peak (max in 260-300); DR4: 169, 210, 250, 268, 271;
  3. halo streams: exact CR / OLR tracks at L_z 250 in the curve's potential + the offset calibrated on the adopted model's eta 0.003
     forward run (peak - its own track); mean (model - DR4) for Iphicles (R <= 8.5) and Beret.
Score: rms of the position offsets of the five local features (bar + #69) and the two halo means.
Usage: python rotation_curve_literature_vs_resonances.py [--published-local]
Output: figures/rotation_curves_literature_and_resonance_feature_offsets.png, results/rotation_curve_literature_vs_resonances.json
"""
import argparse
import json
import shutil
from pathlib import Path

import numpy as np
import agama

import solar_neighbourhood_resonances_test_particles as tp
import rotation_curve_outer_correction as RC
import spiral_arm_parameter_search_with_adopted_bar as SS
import spiral_arms_with_final_bar_local_and_disc_vR as S
import local_velocity_plane_bar_plus_spiral_vs_dr4 as LV
import resonance_check_stream_peaks_gaia_dr4 as sp
from common import RESULTS_DIR, set_style, savefig, INK, ACCENT, BLUE_RAMP

KEY = RC.KEY
SRC = Path("/private/tmp/claude-501/-Users-hanyuan-Library-CloudStorage-Dropbox-python-script-mira-dynamics-dr4/be1ebe1f-9e9f-4517-a109-85d3d5e46a8c/scratchpad/rotation_curves")
DST = RESULTS_DIR / "rotation_curves_literature"
FRAMES = {}          # short_name -> (R0_kpc, v_phi_sun_kms): filled from summary.json after checking (see main)
THETA = {"bar only": [0, 0, 0, 10, 20, 0, 0, 10], "bar + #69": [10.126, 0.144, 12.069, 14.085, 20, 0, 0, 10]}
VP = S.VP_G
DR4_FEAT = dict(hercules=169.0, end_outward=210.0, sirius=250.0, sirius_upper=268.0, olr_peak=271.0)
R_C = 0.5 * (sp.R_EDGES[1:] + sp.R_EDGES[:-1])


def feats(A):
    out = {}
    ok = np.isfinite(A)
    x, y = VP[ok], A[ok]

    def arg(lo, hi, f):
        m = (x > lo) & (x < hi)
        return float(x[m][f(y[m])]) if m.any() else np.nan
    out["hercules"] = arg(150, 200, np.argmax)
    cross_dn = [x[i] - y[i] * (x[i + 1] - x[i]) / (y[i + 1] - y[i]) for i in range(len(y) - 1) if x[i] > 200 and y[i] > 0 >= y[i + 1]]
    out["end_outward"] = float(cross_dn[0]) if cross_dn else np.nan
    out["sirius"] = arg(235, 270, np.argmin)
    m = (x > 235) & (x < 270)
    tr_ok = m.any() and y[m].min() < 0
    cross_up = [x[i] - y[i] * (x[i + 1] - x[i]) / (y[i + 1] - y[i]) for i in range(len(y) - 1)
                if tr_ok and x[i] > out["sirius"] and y[i] < 0 <= y[i + 1]]
    out["sirius_upper"] = float(cross_up[0]) if cross_up else np.nan
    out["olr_peak"] = arg(260, 300, np.argmax)
    if not tr_ok:
        out["sirius"] = np.nan
    return out


def resonances(axi, Om):
    R = np.linspace(3, 20, 3401)
    vc = np.sqrt(-R * axi.force(np.column_stack([R, 0 * R, 0 * R]))[:, 0])
    O = vc / R
    k = np.sqrt(R * np.gradient(O ** 2, R) + 4 * O ** 2)
    out = {}
    for nm, f in (("CR", O - Om), ("OLR", O + k / 2 - Om)):
        j = np.flatnonzero(np.sign(f[:-1]) != np.sign(f[1:]))[0]
        Rr = float(np.interp(0, [f[j + 1], f[j]], [R[j + 1], R[j]]))
        out[nm] = dict(R=Rr, Lz_over_R0=float(np.interp(Rr, R, vc) * Rr / tp.R0))
    return out


def ctx_now():
    axi, bar, pot, H, b = tp.potentials(KEY, "slowing")
    return dict(axi=axi, pot_bar=pot, H=H, b=b, af=agama.ActionFinder(axi), dfs={s: SS.cold_df(axi, s) for s in SS.SIGMAS})


def halo_tracks(axi, Om):
    af = agama.ActionFinder(axi)
    return {l: sp.track(axi, af, tp.R0, Om, r, R_C) for l, r in (("iphicles", 0.0), ("beret", 0.5))}


def evaluate(label, local=True):
    Om = tp.fit(KEY)["Omega"]
    axi = tp.axi_potential(KEY)
    r = dict(resonances=resonances(axi, Om), vc=[float(np.sqrt(-R * axi.force([R, 0, 0])[0])) for R in (6, 8.178, 10, 12)])
    tr = halo_tracks(axi, Om)
    r["halo_tracks"] = {k: v.tolist() for k, v in tr.items()}
    if local:
        ctx = ctx_now()
        for lab, th in THETA.items():
            A = S.prof(LV.model_f(np.array(th, float), ctx))
            r[f"profile::{lab}"] = A.tolist()
            r[f"features::{lab}"] = feats(A)
    print(f"{label}: v_c(6/8.18/10/12) {np.round(r['vc'], 1).tolist()}; CR L_z/R0 {r['resonances']['CR']['Lz_over_R0']:.1f}, OLR "
          f"{r['resonances']['OLR']['Lz_over_R0']:.1f}" + (f"; features bar+#69 {r['features::bar + #69']}" if local else ""), flush=True)
    return r


def main():
    import matplotlib.pyplot as plt
    ap = argparse.ArgumentParser()
    ap.add_argument("--published-local", action="store_true", help="also run the local features for the as-published variants")
    a = ap.parse_args()
    summ = json.load(open(SRC / "summary.json"))
    DST.mkdir(parents=True, exist_ok=True)
    for f in list(SRC.glob("*.csv")) + [SRC / "summary.json"]:
        shutil.copy(f, DST / f.name)
    frames = json.load(open(DST / "frames_checked.json"))           # written by hand after checking summary.json (R0, v_phi_sun per curve)
    curves = {}
    for name in frames:                                                # the checked list decides which curves are used
        p = DST / f"{name}.csv"
        if p.exists():
            curves[name] = RC.load_csv(p)
    print("curves:", list(curves), flush=True)
    out = dict(frames=frames, models={})
    tp.OUTER_CORRECTION = None
    base = evaluate("adopted (Hunter+24 x 1.026)")
    out["models"]["adopted"] = base
    # halo offset calibration on the adopted eta 0.003 forward run (peaks from halo_chevrons_deceleration_scan_vs_dr4)
    scan = json.load(open(RESULTS_DIR / "halo_chevrons_deceleration_scan_vs_dr4.json"))
    simpk, dpk = scan["η = 0.003"]["peaks"], scan["DR4"]["peaks"]
    delta = {l: np.array(simpk[l]) - np.array(base["halo_tracks"][l]) for l in ("iphicles", "beret")}
    use = {"iphicles": R_C <= 8.5, "beret": np.ones(len(R_C), bool)}

    def halo_offsets(r):
        res = {}
        for l in ("iphicles", "beret"):
            d = (np.array(r["halo_tracks"][l]) + delta[l] - np.array(dpk[l]))[use[l]]
            res[l] = float(np.nanmean(d))
        return res
    out["models"]["adopted"]["halo_mean_offset"] = halo_offsets(base)
    for name, (R, v, err) in curves.items():
        R0p, vph = frames[name]
        for variant, dR0, dv in (("published", 0.0, 0.0), ("our frame", RC.STD_R0 - R0p, RC.STD_VPHI - vph)):
            tgt, rng = RC.fit_curve(R, v, err, dR0, dv)
            corr, info = RC.make_correction(tgt, rng, r_in=max(RC.R_IN, rng[0] - 1.5), r_full=max(RC.R_FULL, rng[0]))
            tp.OUTER_CORRECTION = corr
            lab = f"{name} ({variant})"
            r = evaluate(lab, local=(variant == "our frame" or a.published_local))
            tp.OUTER_CORRECTION = None
            r.update(check=info, dR0=dR0, dv=dv, range=rng, halo_mean_offset=halo_offsets(r))
            out["models"][lab] = r
    # scores
    for lab, r in out["models"].items():
        offs = []
        if "features::bar + #69" in r:
            f = r["features::bar + #69"]
            r["feature_offsets"] = {k: (f[k] - DR4_FEAT[k]) if np.isfinite(f[k]) else None for k in DR4_FEAT}
            offs += [v for v in r["feature_offsets"].values() if v is not None]
        offs += list(r["halo_mean_offset"].values())
        r["rms_offset"] = float(np.sqrt(np.mean(np.square(offs)))) if offs else None
    json.dump(out, open(RESULTS_DIR / "rotation_curve_literature_vs_resonances.json", "w"), indent=1, default=float)
    rank = sorted([(r["rms_offset"], lab) for lab, r in out["models"].items() if r.get("rms_offset") is not None and "feature_offsets" in r])
    for s_, lab in rank:
        r = out["models"][lab]
        print(f"{lab:40s} rms {s_:5.1f} | features {r['feature_offsets']} | halo {np.round(list(r['halo_mean_offset'].values()), 1).tolist()} | "
              f"OLR L_z/R0 {r['resonances']['OLR']['Lz_over_R0']:.1f}", flush=True)
    plot(out, curves, frames)


SHORT = {"eilers2019": "Eilers+19", "mroz2019": "Mróz+19", "ablimit2020": "Ablimit+20", "zhou2023": "Zhou+23", "wang2023": "H.-F. Wang+23",
         "jiao2023": "Jiao+23", "poder2023": "Poder+23", "ou2024": "Ou+24", "feng2025": "Feng+25", "zavada2026": "Zavada+26",
         "jiao2026": "Jiao+26", "berlanas2026": "Berlanas+26"}


def short(lab):
    return "adopted (Hunter+24 × 1.026)" if lab == "adopted" else SHORT.get(lab.split("_")[0], lab)


def plot(out, curves, frames):
    import matplotlib.pyplot as plt
    set_style()
    fig = plt.figure(figsize=(22, 7.6), layout="constrained")
    gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.0, 1.15])
    ax = [fig.add_subplot(gs[0, k]) for k in range(3)]
    Rg = np.linspace(4, 16, 241)
    cols = plt.get_cmap("tab20")
    a = ax[0]
    for i, (name, (R, v, err)) in enumerate(curves.items()):
        R0p, vph = frames[name]
        dR0, dv = RC.STD_R0 - R0p, RC.STD_VPHI - vph
        if len(R) > 200:
            R, v, err = RC.bin_points(R, v)
        tgt, rng = RC.fit_curve(R, v, err, dR0, dv)
        c = cols(i % 20)
        m = (R + dR0 > 4) & (R + dR0 < 16)
        a.errorbar(R[m] + dR0, v[m] + dv, yerr=np.where(np.isfinite(err[m]), err[m], 0), fmt="o", ms=2.5, color=c, lw=0.6, alpha=0.6)
        rr = Rg[(Rg >= rng[0]) & (Rg <= min(rng[1], 16))]
        a.plot(rr, tgt(rr), "-", color=c, lw=2.0, label=short(name))
    a.plot(Rg, RC.adopted_vc(Rg), "-", color=INK, lw=3.0, label="our adopted model")
    a.axvspan(4, 6, color="0.85", alpha=0.6, lw=0)
    a.text(4.15, 252, "Mira-constrained\n(R < 6 kpc)", fontsize=9.5, color="0.35")
    a.set(xlabel="R [kpc]", ylabel=r"$v_c$ [km s$^{-1}$]", xlim=(4, 16), ylim=(205, 258),
          title=r"(a) published curves in our frame ($R_0$ 8.178, $v_{\phi,\odot}$ 247.4): data and cubic fits")
    a.legend(fontsize=9, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=4, frameon=False)
    rows = []
    for lab, r in out["models"].items():
        if "feature_offsets" not in r:
            continue
        f = r["feature_offsets"]
        disc = [f[k] for k in ("hercules", "sirius", "sirius_upper", "olr_peak") if f[k] is not None]
        halo = list(r["halo_mean_offset"].values())
        rows.append(dict(lab=lab, disc=float(np.sqrt(np.mean(np.square(disc)))), halo=float(np.sqrt(np.mean(np.square(halo)))), v10=r["vc"][2], f=f,
                         hm=halo))
    a = ax[1]
    sc = a.scatter([r["disc"] for r in rows], [r["halo"] for r in rows], c=[r["v10"] for r in rows], cmap="viridis", s=90, vmin=218, vmax=236,
                   edgecolor=INK, lw=0.6, zorder=3)
    offs = {"adopted": (-6, -13, "right"), "Berlanas+26": (4, 8, "left"), "H.-F. Wang+23": (7, 3, "left"), "Jiao+23": (7, -11, "left"),
            "Feng+25": (-6, -13, "right"), "Zhou+23": (7, 3, "left"), "Jiao+26": (7, 3, "left"), "Ablimit+20": (7, -11, "left")}
    for r in rows:
        nm = "adopted" if r["lab"] == "adopted" else short(r["lab"])
        dx, dy, ha = offs.get(nm, (6, 4, "left"))
        a.annotate("adopted" if nm == "adopted" else nm, (r["disc"], r["halo"]), xytext=(dx, dy), textcoords="offset points", fontsize=10, ha=ha,
                   fontweight="bold" if nm == "adopted" else "normal")
    a.set(xlabel=r"rms offset, 4 disc features [km s$^{-1}$]" + "\n(Hercules, Sirius trough, Sirius upper edge, OLR-region peak)",
          ylabel=r"rms offset, halo streams [km s$^{-1}$]" + "\n(Iphicles, Beret)", xlim=(0, 16), ylim=(0, 32),
          title=r"(b) disc vs halo: positions at $\Omega_b$ 32.91")
    fig.colorbar(sc, ax=a, label=r"$v_c$(10 kpc) [km s$^{-1}$]")
    a = ax[2]
    rows.sort(key=lambda r: r["disc"])
    y = np.arange(len(rows))
    keys = [("hercules", "Hercules peak", "o"), ("sirius", "Sirius trough", "s"), ("sirius_upper", "Sirius upper edge", "D"),
            ("olr_peak", "OLR-region peak", "^"), ("end_outward", "end of outward region (no model fixes it)", "x")]
    pal = [BLUE_RAMP[5], "#2a9d5c", "#8e44ad", ACCENT, "0.55"]
    for (k, lab, mk), c in zip(keys, pal):
        a.plot([r["f"][k] if r["f"][k] is not None else np.nan for r in rows], y, mk, color=c, ms=7, label=lab)
    a.plot([r["hm"][0] for r in rows], y + 0.18, "o", mfc="none", color=INK, ms=7, label="halo Iphicles (mean)")
    a.plot([r["hm"][1] for r in rows], y + 0.18, "s", mfc="none", color=INK, ms=7, label="halo Beret (mean)")
    a.axvline(0, color=INK, lw=1)
    a.set_yticks(y, [f"{short(r['lab'])} ({r['disc']:.1f} / {r['halo']:.1f})" for r in rows], fontsize=10)
    a.invert_yaxis()
    a.set(xlabel=r"model − DR4 position [km s$^{-1}$]", xlim=(-20, 45), title="(c) each feature (sorted by the disc rms; labels: disc / halo rms)")
    a.legend(fontsize=9, loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=3, frameon=False)
    fig.suptitle(r"Which Milky Way rotation curve fits the solar-neighbourhood resonances at our $\Omega_b$ = 32.91? Inner potential (R < 6 kpc) and bar as "
                 "adopted; outer curve replaced (backward integration at the Sun, bar + #69 spiral)", fontsize=13)
    savefig(fig, "rotation_curves_literature_and_resonance_feature_offsets")


if __name__ == "__main__":
    import sys
    if "--replot" in sys.argv:
        o = json.load(open(RESULTS_DIR / "rotation_curve_literature_vs_resonances.json"))
        fr = o["frames"]
        plot(o, {n: RC.load_csv(DST / f"{n}.csv") for n in fr if (DST / f"{n}.csv").exists()}, fr)
    else:
        main()
