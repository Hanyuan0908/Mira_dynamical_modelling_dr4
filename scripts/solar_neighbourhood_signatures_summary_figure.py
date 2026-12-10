"""One-figure summary of the solar-neighbourhood test of the adopted bar model (user, 2026-12-10: "Make one big figure and website to
summarise, what signatures are explained in our model and which signature can't be explained. It is time to combine the pieces of
information together to decide the next move").

Top: a scorecard of every local signature tested on 2026-12-09/10. Each row compares Gaia DR4 with two models:
- the adopted bar alone: v_c-rescaled Hunter+24, Omega_b 32.91, slowing with eta 0.003;
- the bar + a slow m = 2 spiral: #69 / #254, Omega_s 10.1 / 10.6.
Status follows Decision (user) 2026-12-10 (positions and signs count, amplitudes do not): YES, PARTLY, NO, NOT TESTED. Each number is read
from a results/ file or quoted from the PROGRESS.md entry given in the row's 'source' (results/solar_neighbourhood_signature_scorecard.json).

Bottom: nine evidence panels, re-plotted from saved results (no new runs):
- (a) local A(v_phi) at the Sun;
- (b) Sirius/Horn sign against the m = 2 pattern speed, both spiral searches;
- (c) DR4 only: Hercules and Sirius/Horn against vertical action;
- (d) feature positions against Omega_b;
- (e) <v_R>(L_z) along the Sun's azimuth;
- (f) v_R sign inside the CR / 4:1R / OLR bands;
- (g) halo-stream peak offsets against the deceleration rate;
- (h) halo chevron strengths against the deceleration rate;
- (i) disc against halo position offsets for 13 literature rotation curves.
Usage: python solar_neighbourhood_signatures_summary_figure.py [--web-panels DIR]   (DIR: also save each evidence panel as panel_<a..i>.png)
Output: figures/solar_neighbourhood_signatures_explained_and_unexplained_by_adopted_bar_and_spiral.png,
        results/solar_neighbourhood_signature_scorecard.json
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

from common import RESULTS_DIR, set_style, savefig, INK, ACCENT, BLUE_RAMP

RUNS = Path.home() / "mira_dr4_runs"
COL = {"bar only": "0.5", "bar + #69 spiral": ACCENT, "bar + #254 spiral": BLUE_RAMP[5]}
OM_MED, OM_LO, OM_HI = 32.914, 31.71, 34.04
STATUS = {"yes": ("#cfe8d2", "YES"), "partly": ("#f8e2b4", "PARTLY"), "no": ("#f4c7c1", "NO"), "nt": ("#e4e4e4", "NOT TESTED")}

FWD = json.load(open(RESULTS_DIR / "bar_plus_spiral_forward_comparisons.json"))
ETA = json.load(open(RESULTS_DIR / "halo_chevrons_deceleration_scan_vs_dr4_with_dr4_distance_errors.json"))
JZ = json.load(open(RESULTS_DIR / "local_vR_signatures_by_vertical_action_gaia_dr4.json"))
RCJ = json.load(open(RESULTS_DIR / "rotation_curve_literature_vs_resonances.json"))
FEAT = json.load(open(RESULTS_DIR / "pattern_speed_scan_bar_plus_spiral_local_features.json"))
PROF = np.load(RESULTS_DIR / "pattern_speed_scan_bar_plus_spiral_local_profiles.npz")


def f3(x):
    return f"{x:.2f}"


def band(lab, b):
    return FWD["models"][lab]["band_inward"][b]["f_in_band"] if lab != "DR4" else FWD["DR4"]["band_inward"][b]["f_in_band"]


def scorecard():
    M = FWD["models"]
    b, s69, s254 = M["bar only"], M["bar + #69 spiral"], M["bar + #254 spiral"]
    e = {k: ETA[k] for k in ("constant bar", "η = 0.001", "η = 0.002", "η = 0.003")}
    jz = JZ["local"]
    P = "PROGRESS.md 2026-12-"
    rows = [
        ("Local velocity plane at the Sun (cold disc, within 300 pc unless stated)",),
        ("Hercules: outward excess, $v_\\phi$ 140–210", "peak at $v_\\phi$ 169, A +0.23",
         ("yes", "peak 169, A +0.24 (slowing bar; a constant bar puts it at 214)"), ("yes", "peak 169"),
         P + "09 (afternoon) adopted model; " + P + "10 pattern-speed scan"),
        ("Sirius/Horn: inward excess, $v_\\phi$ 240–265", "box mean A −0.29, trough 250",
         ("no", "A +0.08; no $\\Omega_b$ in 26–45 makes it inward"),
         ("yes", "A −0.30, trough 250 (#69); forward runs −0.12 / −0.15"),
         P + "09 scan; " + P + "10 spiral search + forward check"),
        ("Inward band at $v_\\phi$ 210–225", "sign change at 210, minimum 217 (A −0.11)",
         ("no", "outward throughout, no sign change"), ("no", "outward up to 237; no dip at 217"), P + "10 feature positions"),
        ("Outward peak near the bar's OLR", "peak at 271",
         ("partly", "sign right, position 283 (+12 km/s)"), ("partly", "sign right, position 286 (+15 km/s)"), P + "10 feature positions"),
        ("Island signs in the 1 kpc $v_R$–$v_\\phi$ plane", "islands with |A| > 0.1",
         ("partly", "65% agree; DR4's inward islands only 7%"), ("partly", "84% agree; DR4's inward islands 59–60%"),
         P + "10 (afternoon) 1 kpc plane"),
        ("Disc beyond the Sun: actions and $\\langle v_R \\rangle$ (R 4–13 kpc)",),
        ("Hot-star $L_z$ peaks (Kawata+21 test)", "peaks 0.36, 1.05, 1.46; dip 0.78 $L_{z,0}$",
         ("partly", "in the i4:1R, 4:1R, 4:3R bands, CR dip; no OLR peak; weak test"), ("nt", "—"),
         P + "09 (afternoon) adopted model"),
        ("$v_R$ sign in the CR band", f"inward fraction {f3(band('DR4', 'CR'))}",
         ("no", f"{f3(band('bar only', 'CR'))} (too outward)"),
         ("no", f"{f3(band('bar + #69 spiral', 'CR'))} / {f3(band('bar + #254 spiral', 'CR'))}"), P + "10 (evening) test 2"),
        ("$v_R$ sign in the 4:1R band", f"{f3(band('DR4', '4:1R'))} (inward)",
         ("no", f"{f3(band('bar only', '4:1R'))} (outward)"),
         ("partly", f"{f3(band('bar + #69 spiral', '4:1R'))} / {f3(band('bar + #254 spiral', '4:1R'))}; profile shape corr "
                    f"{s69['band_inward']['4:1R']['shape_corr_with_DR4']:+.2f} / {s254['band_inward']['4:1R']['shape_corr_with_DR4']:+.2f}"),
         P + "10 (evening) test 2"),
        ("$v_R$ sign in the OLR band", f"{f3(band('DR4', 'OLR'))} (outward)",
         ("no", f"{f3(band('bar only', 'OLR'))} (inward)"),
         ("no", f"{f3(band('bar + #69 spiral', 'OLR'))} / {f3(band('bar + #254 spiral', 'OLR'))} (inward)"), P + "10 (evening) test 2"),
        ("$\\langle v_R \\rangle(L_z)$ wave along $\\phi_\\odot$", "sign changes 1720, 1854, 1906, 2173",
         ("no", f"corr {b['vR_Lz_corr']:+.2f}; {b['vR_Lz_mean_offset']:+.1f} km/s too outward"),
         ("no", f"corr {s69['vR_Lz_corr']:+.2f} / {s254['vR_Lz_corr']:+.2f}; {s69['vR_Lz_mean_offset']:+.1f} / "
                f"{s254['vR_Lz_mean_offset']:+.1f} km/s"), P + "10 (evening) correction to test 2"),
        ("Disc median $v_R$ map (R 6–11, ±20°)", "≈ 0 at R 8; −2 to −5 at R 9",
         ("no", "rms 7.7 km/s (DR4 errors 0.2–1 km/s)"), ("no", "Sirius-inward models: rms 12.4 (best 6.0)"),
         P + "09 spirals; " + P + "10 focused search"),
        ("Halo ($0 < L_z < 500$) and the outer potential",),
        ("Halo stream positions (Iphicles CR, Beret OLR)", "DR4 = Dillamore+25 DR3 fit to 1–4 km/s",
         ("no", f"η 0.001–0.003: Beret {e['η = 0.001']['mean_offset_beret']:+.0f} to {e['η = 0.003']['mean_offset_beret']:+.0f} km/s; "
                "constant bar ≈ 0, weak chevrons"),
         ("no", f"unchanged: Beret {s69['halo_mean_beret']:+.1f} / {s254['halo_mean_beret']:+.1f} km/s"),
         P + "09 (night) η scan; " + P + "10 test 2"),
        ("Chevron strengths, CR / OLR box", f"{ETA['DR4']['cr_box']:+.2f} / {ETA['DR4']['olr_box']:+.2f}",
         ("no", f"η > 0: {e['η = 0.001']['cr_box']:+.2f}…{e['η = 0.002']['cr_box']:+.2f} / {e['η = 0.001']['olr_box']:+.2f}…"
                f"{e['η = 0.003']['olr_box']:+.2f}; constant {e['constant bar']['cr_box']:+.2f} / {e['constant bar']['olr_box']:+.2f}"),
         ("no", f"{s69['cr_box']:+.2f} / {s69['olr_box']:+.2f} and {s254['cr_box']:+.2f} / {s254['olr_box']:+.2f}"),
         P + "09 (night) η scan; " + P + "10 test 2"),
        ("Inner chevrons (R 4–7)", "+0.07 / +0.08", ("no", "none (Hunter+24 run −0.00 / −0.01; adopted: none seen)"), ("nt", "—"), P + "09 Hunter+24 slowing bar"),
        ("One outer rotation curve for disc and halo", "13 published curves",
         ("no", "disc wants $v_c$(10 / 12 kpc) ≈ 227.5 / 223.5 (−2%); halo wants ≥ adopted"),
         ("no", "same tension (curves tested with bar + #69)"), P + "10 (evening) rotation curves"),
    ]
    out = []
    for r in rows:
        if len(r) == 1:
            out.append(dict(group=r[0]))
        else:
            out.append(dict(signature=r[0], dr4=r[1], bar=dict(status=r[2][0], text=r[2][1]), spiral=dict(status=r[3][0], text=r[3][1]),
                            source=r[4]))
    return out


def draw_scorecard(ax, rows):
    from matplotlib.patches import Rectangle
    ax.set_axis_off()
    n = len(rows) + 1
    ax.set_xlim(0, 1)
    ax.set_ylim(n, 0)
    xs = [0.0, 0.2, 0.375, 0.685, 1.0]
    heads = ["Signature", "Gaia DR4", r"Adopted bar alone ($\Omega_b$ 32.91, slowing)", r"Bar + slow m = 2 spiral ($\Omega_s$ ≈ 10–11)"]
    for x0, h in zip(xs, heads):
        ax.text(x0 + 0.005, 0.5, h, va="center", fontsize=14, fontweight="bold")
    ax.plot([0, 1], [1, 1], color=INK, lw=1.2)
    for i, r in enumerate(rows):
        y = i + 1
        if "group" in r:
            ax.add_patch(Rectangle((0, y), 1, 1, color="#eef1f5", zorder=0))
            ax.text(0.005, y + 0.5, r["group"], va="center", fontsize=13.5, fontweight="bold", color="#1f3a5f")
            continue
        ax.text(xs[0] + 0.005, y + 0.5, r["signature"], va="center", fontsize=12.5)
        ax.text(xs[1] + 0.005, y + 0.5, r["dr4"], va="center", fontsize=12.5)
        for k, key in enumerate(("bar", "spiral")):
            col, tag = STATUS[r[key]["status"]]
            x0, x1 = xs[2 + k], xs[3 + k]
            ax.add_patch(Rectangle((x0 + 0.002, y + 0.06), x1 - x0 - 0.004, 0.88, color=col, zorder=0))
            ax.text(x0 + 0.008, y + 0.5, tag, va="center", fontsize=11, fontweight="bold")
            if r[key]["status"] != "nt":
                ax.text(x0 + 0.048, y + 0.5, r[key]["text"], va="center", fontsize=12.5)
        ax.plot([0, 1], [y + 1, y + 1], color="0.85", lw=0.6)


def panel_local(a):
    v = PROF["vphi"]
    a.plot(v, PROF["dr4"], color=INK, lw=2.6, label="Gaia DR4 (300 pc)")
    a.plot(v, PROF["bar_only_32.91"], color=COL["bar only"], lw=1.8, label="adopted bar alone")
    a.plot(v, PROF["bar_+_spiral_69_32.91"], color=COL["bar + #69 spiral"], lw=1.8, label="bar + #69 spiral (m = 2)")
    a.axhline(0, color="0.6", lw=0.8)
    for x, lab in ((169, "Hercules\n169"), (217, "inward\nband 217"), (250, "Sirius/Horn\n250"), (271, "OLR-side\npeak 271")):
        a.axvline(x, color="0.35", ls=":", lw=1.1)
        a.text(x, 0.72, lab, ha="center", va="top", fontsize=10.5, color="0.25")
    a.set(xlim=(140, 300), ylim=(-0.75, 0.78), xlabel=r"$v_\phi$ [km s$^{-1}$]", ylabel=r"A = [n($v_R$>0) − n($v_R$<0)] / n",
          title="(a) Local $v_R$ asymmetry at the Sun (cold disc; backward integration)")
    a.legend(loc="lower left", fontsize=10.5)


def panel_spiral(a):
    for f, lab, c, s in ((RUNS / "spiral_arm_parameter_search_adopted_bar" / "evals.csv", "broad search, m = 2 + m = 3 (642)", "0.6", 12),
                         (RUNS / "spiral_arm_focused_m2_search_adopted_bar" / "evals.csv", "focused search, m = 2 only (256)", BLUE_RAMP[4], 16)):
        d = pd.read_csv(f)
        d = d[(d.valid.astype(str) == "True") & d.Om2.notna()]
        a.scatter(d.Om2, d.A_sirius_horn_40, s=s, color=c, alpha=0.75, lw=0, label=lab)
    a.axhline(-0.287, color=INK, ls="--", lw=1.4, label="Gaia DR4 (−0.29)")
    a.axhline(-0.1, color=ACCENT, ls=":", lw=1.4, label="qualitative cut (−0.1)")
    a.axhline(0.082, color="0.4", ls="-.", lw=1.2, label="bar alone (+0.08)")
    a.set(xlabel=r"m = 2 spiral pattern speed $\Omega_s$ [km s$^{-1}$ kpc$^{-1}$]", ylabel=r"A$_{\rm Sirius/Horn}$ ($v_\phi$ 240–265)",
          xlim=(8, 36), ylim=(-0.75, 0.75), title="(b) Which spiral makes Sirius/Horn inward? (backward integration at the Sun)")
    a.legend(loc="upper right", fontsize=10.5, ncol=2)


def panel_jz(a):
    L = JZ["local"]
    x = np.arange(3)
    lab = [f"$J_z$ {L[str(i)]['Jz_range'][0]:.1f}–{L[str(i)]['Jz_range'][1]:.1f}\n($\\sigma_z$ {L[str(i)]['sigma_z']:.0f} km/s)" if i < 2 else
           f"$J_z$ > {L[str(i)]['Jz_range'][0]:.1f}\n($\\sigma_z$ {L[str(i)]['sigma_z']:.0f} km/s)" for i in range(3)]
    h = [L[str(i)]["hercules_peak"] for i in range(3)]
    s = [L[str(i)]["sirius_trough"] for i in range(3)]
    a.plot(x, h, "o-", color=INK, lw=2, ms=8, label=f"Hercules peak (fades ×{h[0] / h[2]:.1f})")
    a.plot(x, s, "s--", color=INK, lw=2, ms=8, mfc="white", label=f"Sirius/Horn trough (fades ×{s[0] / s[2]:.1f})")
    a.axhline(0, color="0.6", lw=0.8)
    a.set_xticks(x, lab)
    a.set(xlim=(-0.4, 2.4), ylim=(-0.65, 0.5), ylabel="local asymmetry A (300 pc)",
          title="(c) Gaia DR4 only: each feature in terciles of vertical action")
    a.legend(loc="center right", fontsize=10.5)


def panel_positions(a):
    om, olr, end = [], [], []
    for k, r in FEAT["models"].items():
        if k.startswith("bar only"):
            mx = [m for m in r["maxima"] if m[0] > 255]
            om.append(r["Omega"])
            olr.append(max(mx, key=lambda m: m[1])[0] if mx else np.nan)
    om2 = []
    for k, r in FEAT["models"].items():
        if k.startswith("bar + spiral #69"):
            sc = [x for x in r["sign_changes"] if x > 200]
            om2.append(r["Omega"])
            end.append(sc[0] if sc else np.nan)
    a.axvspan(OM_LO, OM_HI, color=BLUE_RAMP[0], alpha=0.8, lw=0, label=r"our $\Omega_b$ (16–84%)")
    a.axvline(OM_MED, color=BLUE_RAMP[4], lw=1.4)
    a.plot(om, olr, "o-", color=COL["bar only"], lw=2, ms=8, label="OLR-side outward peak (bar alone)")
    a.axhline(271, color=COL["bar only"], ls="--", lw=1.3)
    a.text(38.2, 272, "DR4 271", ha="right", va="bottom", fontsize=11, color="0.35")
    a.plot(om2, end, "s-", color=ACCENT, lw=2, ms=8, label="end of the outward region (bar + #69)")
    a.axhline(210, color=ACCENT, ls="--", lw=1.3)
    a.text(38.2, 211, "DR4 210", ha="right", va="bottom", fontsize=11, color=ACCENT)
    a.set(xlim=(32.3, 38.3), ylim=(200, 308), xlabel=r"bar pattern speed $\Omega_b$ [km s$^{-1}$ kpc$^{-1}$]",
          ylabel=r"feature position $v_\phi$ [km s$^{-1}$]", title="(d) Local feature positions against the bar pattern speed")
    a.legend(loc="upper right", fontsize=10.5)
    return dict(Omega=om, olr_peak=olr, Omega_spiral=om2, end_outward=end)


def panel_wave(a):
    lz = np.array(FWD["Lz_centres"])
    a.plot(lz, FWD["DR4"]["vR_Lz_profile"], color=INK, lw=2.6, label="Gaia DR4")
    for lab in COL:
        a.plot(lz, FWD["models"][lab]["vR_Lz_profile"], color=COL[lab], lw=1.7,
               label=f"{lab} (corr {FWD['models'][lab]['vR_Lz_corr']:+.2f})")
    a.axhline(0, color="0.6", lw=0.8)
    a.set(xlim=(1000, 2900), ylim=(-15, 47), xlabel=r"$L_z$ [kpc km s$^{-1}$]", ylabel=r"$\langle v_R \rangle$ [km s$^{-1}$]",
          title=r"(e) $\langle v_R \rangle(L_z)$ along the Sun's azimuth (|$\phi-\phi_\odot$| < 5°, |z| < 0.5, R 4–13)")
    a.legend(loc="upper right", fontsize=10.5, ncol=2)


def panel_bands(a):
    bands = ("CR", "4:1R", "OLR")
    labs = ["DR4"] + list(COL)
    cols = [INK] + [COL[k] for k in COL]
    w = 0.2
    for j, (lab, c) in enumerate(zip(labs, cols)):
        vals = [band(lab, b) for b in bands]
        x = np.arange(3) + (j - 1.5) * w
        a.bar(x, vals, w * 0.92, color=c, label="Gaia DR4" if lab == "DR4" else lab)
        for xi, v in zip(x, vals):
            a.text(xi, v + 0.006, f"{v:.2f}", ha="center", fontsize=9.5)
    a.axhline(0.5, color="0.4", ls="--", lw=1.1)
    a.set_xticks(np.arange(3), bands)
    a.set(ylim=(0.3, 0.7), ylabel="inward fraction in the band",
          title=r"(f) $v_R$ sign inside the resonance bands (J$_R$/L$_{z,0}$ < 0.06, |$\phi-\phi_\odot$| < 25°)")
    a.legend(loc="upper left", fontsize=10, ncol=2)


def panel_streams(a):
    R = np.array(ETA["DR4"]["peaks"]["R"])
    keys = ("constant bar", "η = 0.001", "η = 0.002", "η = 0.003")
    eta = [0.0, 0.001, 0.002, 0.003]
    for k, (nm, mk, off) in enumerate((("iphicles", "o", -0.00007), ("beret", "s", 0.00007))):
        use = R <= 8.5 if nm == "iphicles" else np.ones(len(R), bool)
        mu, sd = [], []
        for key in keys:
            d = (np.array(ETA[key]["peaks"][nm], float) - np.array(ETA["DR4"]["peaks"][nm], float))[use]
            mu.append(np.nanmean(d))
            sd.append(np.nanstd(d))
        a.errorbar(np.array(eta) + off, mu, yerr=sd, fmt=mk + "-", color=INK, mfc=INK if nm == "iphicles" else "white", ms=8, lw=1.8,
                   capsize=3, label=f"{'Iphicles (CR stream, R ≤ 8.5)' if nm == 'iphicles' else 'Beret (OLR stream)'}: mean ± bin scatter")
        for lab, dx in (("bar + #69 spiral", 0.00016), ("bar + #254 spiral", 0.00024)):
            a.plot(0.003 + dx + off, FWD["models"][lab][f"halo_mean_{nm}"], mk, color=COL[lab], ms=8,
                   mfc=COL[lab] if nm == "iphicles" else "white", mew=2)
    a.plot([], [], "o", color=COL["bar + #69 spiral"], ms=8, label="bar + #69 spiral (η 0.003)")
    a.plot([], [], "o", color=COL["bar + #254 spiral"], ms=8, label="bar + #254 spiral (η 0.003)")
    a.plot([], [], " ", label="filled: Iphicles, open: Beret")
    a.axhline(0, color="0.4", ls="--", lw=1.1)
    a.set(xlim=(-0.0003, 0.0036), ylim=(-35, 40), xlabel=r"bar deceleration rate η (age fixed; $\Omega_b$ today 32.91)",
          ylabel=r"model − DR4 stream peak $v_R$ [km s$^{-1}$]", title="(g) Halo stream positions (models scattered by DR4 distance errors)")
    a.legend(loc="lower right", fontsize=10)


def panel_strengths(a):
    keys = ("constant bar", "η = 0.001", "η = 0.002", "η = 0.003")
    eta = np.array([0.0, 0.001, 0.002, 0.003])
    a.plot(eta, [ETA[k]["cr_box"] for k in keys], "o-", color=INK, lw=2, ms=8, label="CR chevron (Iphicles box)")
    a.plot(eta, [ETA[k]["olr_box"] for k in keys], "s-", color=INK, mfc="white", lw=2, ms=8, label="OLR chevron (Beret box)")
    a.axhline(ETA["DR4"]["cr_box"], color=INK, ls="--", lw=1.3)
    a.axhline(ETA["DR4"]["olr_box"], color=INK, ls=":", lw=1.5)
    a.text(0.0031, ETA["DR4"]["cr_box"] + 0.012, f"DR4 CR {ETA['DR4']['cr_box']:+.2f}", ha="right", fontsize=10.5)
    a.text(0.0031, ETA["DR4"]["olr_box"] - 0.035, f"DR4 OLR {ETA['DR4']['olr_box']:+.2f}", ha="right", fontsize=10.5)
    a.set(xlim=(-0.0003, 0.0033), ylim=(-0.05, 0.45), xlabel=r"bar deceleration rate η",
          ylabel="inward-fraction excess (R 7–9 kpc)", title="(h) Halo chevron strengths (amplitude; lower priority)")
    a.legend(loc="upper left", fontsize=10.5)


OFFS = {"adopted": (-58, 6), "Berlanas+26": (2, 9), "Feng+25": (-14, -17), "Zhou+23": (7, 3), "Ablimit+20": (-12, -17),
        "Jiao+26": (7, -2), "Jiao+23": (-50, -4), "H.-F. Wang+23": (7, 2)}


def panel_curves(a):
    from rotation_curve_literature_vs_resonances import short
    pts = []
    for lab, r in RCJ["models"].items():
        if "feature_offsets" not in r or "(published)" in lab:
            continue
        fo = r["feature_offsets"]
        disc = np.sqrt(np.mean([fo[k] ** 2 for k in ("hercules", "sirius", "sirius_upper", "olr_peak") if fo.get(k) is not None]))
        halo = np.sqrt(np.mean([v ** 2 for v in r["halo_mean_offset"].values()]))
        pts.append((short(lab.replace(" (our frame)", "")), disc, halo, lab == "adopted"))
    for nm, d, h, ad in pts:
        a.plot(d, h, "*" if ad else "o", color=BLUE_RAMP[5] if ad else "0.35", ms=16 if ad else 8)
        a.annotate("adopted" if ad else nm, (d, h), xytext=OFFS.get("adopted" if ad else nm, (6, 4)), textcoords="offset points", fontsize=10.5,
                   color=BLUE_RAMP[5] if ad else "0.2")
    a.set(xlim=(0, 16), ylim=(0, 30), xlabel=r"disc feature offsets, rms [km s$^{-1}$]", ylabel=r"halo stream offsets, rms [km s$^{-1}$]",
          title=r"(i) 13 published rotation curves at our $\Omega_b$: disc vs halo (bar + #69)")
    a.text(0.4, 1.2, "both small would be here", fontsize=10.5, color="0.4")
    return pts


def main():
    import matplotlib.pyplot as plt
    set_style()
    plt.rcParams.update({"axes.titlesize": 13, "axes.labelsize": 14, "xtick.labelsize": 12, "ytick.labelsize": 12})
    rows = scorecard()
    fig = plt.figure(figsize=(25, 29))
    outer = fig.add_gridspec(2, 1, height_ratios=[1.38, 3.95], hspace=0.06, left=0.045, right=0.985, top=0.957, bottom=0.03)
    gs = outer[1].subgridspec(3, 3, hspace=0.42, wspace=0.2)
    draw_scorecard(fig.add_subplot(outer[0]), rows)
    ax = [[fig.add_subplot(gs[i, j]) for j in range(3)] for i in range(3)]
    panel_local(ax[0][0])
    panel_spiral(ax[0][1])
    panel_jz(ax[0][2])
    pos = panel_positions(ax[1][0])
    panel_wave(ax[1][1])
    panel_bands(ax[1][2])
    panel_streams(ax[2][0])
    panel_strengths(ax[2][1])
    pts = panel_curves(ax[2][2])
    n = {k: sum(r[key]["status"] == k for r in rows if "group" not in r for key in ("spiral",)) for k in STATUS}
    fig.suptitle("Solar-neighbourhood resonance signatures in Gaia DR4 against the adopted Mira bar model (Hunter+24 × v$_c$ 1.026: "
                 r"$\Omega_b$ 32.91 (31.71–34.04) = 1.15 $\Omega_0$, $v_c(R_0)$ 234.8)" "\n"
                 f"bar + slow spiral: {n['yes']} explained, {n['partly']} partly, {n['no']} not explained, {n['nt']} not tested "
                 "(positions and signs; models scattered by the DR4 distance errors)", fontsize=17, y=0.992)
    for i, txt in enumerate(("Evidence 1: the local velocity plane. Hercules comes from the bar, Sirius/Horn from a slow m = 2 spiral; it is a cold-star feature",
                             "Evidence 2: the disc beyond the Sun's velocity plane. Positions too high in $v_\\phi$, no $\\langle v_R \\rangle$ wave, CR / OLR band signs wrong",
                             "Evidence 3: the halo and the outer potential. No deceleration rate, and no rotation curve, fits disc and halo together")):
        fig.text(0.045, ax[i][0].get_position().y1 + 0.014, txt, fontsize=15, fontweight="bold", color="#1f3a5f")
    savefig(fig, "solar_neighbourhood_signatures_explained_and_unexplained_by_adopted_bar_and_spiral")
    import sys
    if "--web-panels" in sys.argv:
        wd = Path(sys.argv[sys.argv.index("--web-panels") + 1])
        wd.mkdir(parents=True, exist_ok=True)
        fig.canvas.draw()
        rr = fig.canvas.get_renderer()
        for nm, a in zip("abcdefghi", [x for row in ax for x in row]):
            bb = a.get_tightbbox(rr).transformed(fig.dpi_scale_trans.inverted())
            fig.savefig(wd / f"panel_{nm}.png", bbox_inches=bb.padded(0.08), dpi=110)
        print("saved web panels in", wd)
    json.dump(dict(rows=rows, status_counts_spiral=n, feature_positions_vs_omega=pos,
                   rotation_curves_disc_halo_rms=[dict(curve=p[0], disc_rms=p[1], halo_rms=p[2]) for p in pts]),
              open(RESULTS_DIR / "solar_neighbourhood_signature_scorecard.json", "w"), indent=1, default=float, ensure_ascii=False)
    print("status counts (bar + spiral):", n)
    print("bar alone:", {k: sum(r["bar"]["status"] == k for r in rows if "group" not in r) for k in STATUS})
    print("feature positions:", json.dumps(pos, default=float))
    for p in sorted(pts, key=lambda p: p[1]):
        print(f"  {p[0]:28s} disc rms {p[1]:5.1f}  halo rms {p[2]:5.1f}")


if __name__ == "__main__":
    main()
