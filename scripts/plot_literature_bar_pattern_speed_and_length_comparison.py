"""Literature comparison of the Milky Way bar pattern speed and bar half-length, grouped by method, with this work.

Asked by the user (2026-12-12): "Make a plot comparing the pattern speed and bar length in the literatures. I refer you to the review in
Hunt & Vasiliev 2025 for a summary of previous bar pattern speed and length measurement, and how they plot the pattern speed comparison
plot. x-axis shows the pattern speed with errorbar and y-axis is discrete for different values obtained. You can colour and group them by
the methodology (e.g. gas modelling, disk resonances, halo resonances, direct observation of bar etc)".
Revision (user, 2026-12-12): "the plot is not tidy enough to be presented in a paper. Use a more transparent marker for the pre-Gaia
measurements. Also, we should have an errorbar on both of our measurement. and maybe make it more transparent colour if the result is a
qualitative assessment instead of quantitative assessment ... Zhou et al. 2026 ... is a open cluster tidal stream analysis ... leave that one
out and discuss it in words".

Layout: SINGLE-COLUMN figure (3.6 in; user 2026-12-12). ONE column of references (compact Author+Year names) shared by panel (a)
Omega_b and panel (b) bar half-length R_b (a paper quoting both sits on one row), grouped by method (bold flush-left headers with the
group's marker), oldest first; legend of the encodings on top.
Encoding: colour + marker shape = method group; solid fill = fit to data (quantitative); light fill = qualitative comparison (HV25's
classification for their rows, the same rule applied to the others); faded = pre-Gaia (arXiv submission before Gaia DR1, 2016 Sep 14);
arrow = upper/lower limit; bold dagger = dynamical length (extent of trapped bar orbits).

Sources (every value carries its source in the CSV):
  * HV25 Fig. 10 -- Hunt & Vasiliev 2025 (arXiv:2501.04075), values read off the vector PDF of their Fig. 10 (axis calibrated on the tick
    labels 20 and 55). Their row "Sanders et al. (2023)" (41 +- 3) is Sanders, Smith & Evans 2019 (arXiv:1903.02009, 41 +- 3).
  * HV25 text -- values quoted in the review's text.
  * arXiv abstract -- the value stated in the paper's arXiv abstract. Bissantz+03 quote 60 +- 5 Gyr^-1 = 58.7 +- 4.9 km/s/kpc.
Values are as published: no rescaling to a common R0 or v_c.

This work: Omega_b = 16/50/84% of the adopted chain; R_x1 = weighted 16/50/84% over the design points standing in for the posterior
(results/<run>/x1_dynamical_length_posterior_spread.json, bar_x1_dynamical_length_posterior_spread_hunter24_vc_model.py).

Run: python plot_literature_bar_pattern_speed_and_length_comparison.py [--vc-fixed-at-1]   (S_Vc = 1 posterior; output names end in _without_rotation_curve_rescaling)
Out: figures/paper/literature_comparison_bar_pattern_speed_and_bar_half_length_by_method.{png,pdf}
     results/literature_bar_pattern_speed_and_half_length_compilation.csv
"""
import csv
import json

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgba
from matplotlib.lines import Line2D
from matplotlib.legend_handler import HandlerTuple
from matplotlib.patches import Patch
from matplotlib.transforms import blended_transform_factory

from common import ACCENT, FIG_DIR, INK, INK_MUTED, RESULTS_DIR, rel, set_style

RUN = "gaia_dr4_mira_lmcw0686_hunter24_bar4_vc_phib15to30"
# "This work" from the FINAL-catalogue fit (38,303 Miras; user, 2026-12-18: "We have updated the pattern speed and bar length using a new
# catalogue. Can you update the literature comparison figure"); R_x1 = the adopted linear model propagated through that chain
# (bar_x1_dynamical_length_posterior_spread_vc_fixed_at_1.py --chain ...), as the paper quotes it. Earlier: RUN (34,990 Miras).
RUN_FINAL = RUN + "_final_catalogue"
CHAIN = RESULTS_DIR / RUN_FINAL / "chain_sym_r0.3_z2_dz2_B_vc_scale_free_with_potential_bar_prior.npy"
X1_SPREAD = RESULTS_DIR / RUN_FINAL / "x1_dynamical_length_posterior_spread_vc_scale_free.json"
X1_POINT = RESULTS_DIR / RUN / "x1_adopted_model_point.json"
FIG = "paper/literature_comparison_bar_pattern_speed_and_bar_half_length_by_method"
# the final fit WITHOUT the rotation-curve rescaling, S_Vc = 1 (user, 2026-12-14): --vc-fixed-at-1 swaps "This work" and the output names
CHAIN_VC1 = RESULTS_DIR / RUN_FINAL / "chain_sym_r0.3_z2_dz2_B_vc_scale_fixed_at_1_with_potential_bar_prior.npy"
X1_SPREAD_VC1 = RESULTS_DIR / RUN_FINAL / "x1_dynamical_length_posterior_spread_vc_scale_fixed_at_1.json"
X1_POINT_VC1 = RESULTS_DIR / RUN / "x1_vc_fixed_at_1_model_point.json"
SFX_VC1 = "_without_rotation_curve_rescaling"
CSV = RESULTS_DIR / "literature_bar_pattern_speed_and_half_length_compilation.csv"

# method groups: colour (colour-blind check in PROGRESS 2026-12-12) and marker shape (secondary encoding)
GROUPS = {
    "inner": ("Inner-Galaxy stellar kinematics", "#0072b2", "o"),
    "gas": ("Gas dynamics", "#009e73", "s"),
    "disc": ("Local disc kinematics", "#a64d9a", "D"),
    "halo": ("Stellar halo", "#5ec2f0", "^"),
    "counts": ("Star counts", "#4a4a4a", "h"),
}
ORDER = ["inner", "gas", "disc", "halo", "counts"]
HEAD = {"inner": "Bar-region stars", "gas": "Gas dynamics", "disc": "Local disc", "halo": "Stellar halo", "counts": "Star counts"}
A_QUAL_FACE, A_QUAL_EDGE, PRE_GAIA = 0.28, 0.85, 0.38     # light fill for qualitative; pre-Gaia multiplies every alpha
DAGGER_FS = 13.0                                            # dagger marking a dynamical length

HV_FIG, HV_TXT = "HV25 Fig. 10", "HV25 text"
ab = "arXiv:{} abstract".format


def e(v, lo=None, hi=None, fit=False, kind="est"):
    """One value: v with the ends of its error bar or quoted range; fit = quantitative fit to data; kind est | upper | dyn."""
    return dict(v=v, lo=v if lo is None else lo, hi=v if hi is None else hi, fit=fit, kind=kind)


def pm(v, s, fit=False, kind="est"):
    return e(v, v - s, v + s, fit, kind)


def ref(group, label, year, pre, omega=(), length=(), src_o="", src_l=""):
    return dict(group=group, label=label, year=year, pre=pre, omega=list(omega), length=list(length), src_o=src_o, src_l=src_l)


# Omega_b in km/s/kpc, R_b in kpc. pre = submitted before Gaia DR1 (2016 Sep 14).
REFS = [
    # inner-Galaxy stellar kinematics: continuity equation / Tremaine-Weinberg, M2M and kinematic-map comparisons, orbit analyses
    ref("inner", "Debattista et al. (2002)", 2002, True, [pm(59.0, 5.0, fit=True)], src_o=ab("astro-ph/0203375") + " (+~10 systematic)"),
    ref("inner", "Portail et al. (2017)", 2017, True, [pm(39.0, 3.5, fit=True)], src_o=ab("1608.07954")),
    ref("inner", "Bovy et al. (2019)", 2019, False, [pm(41.0, 3.0, fit=True)], src_o=ab("1905.11404") + "; HV25 quantitative"),
    ref("inner", "Sanders et al. (2019)", 2019, False, [pm(41.0, 3.0, fit=True)],
        src_o=ab("1903.02009") + "; HV25 quantitative (their Fig. 10 row 'Sanders et al. (2023)')"),
    ref("inner", "Clarke et al. (2019)", 2019, False, [e(37.5, 34.5, 40.5)], src_o=HV_FIG + "; HV25 qualitative"),
    ref("inner", "Clarke & Gerhard (2022)", 2022, False, [pm(33.29, 1.81, fit=True)], src_o=HV_TXT + "; HV25 quantitative"),
    ref("inner", "Gaia Collaboration (2023)", 2023, False, [e(38.1, 36.1, 40.7)], src_o=HV_TXT + " (38.1 +2.6 -2.0); HV25 qualitative"),
    ref("inner", "Leung et al. (2023)", 2023, False, [pm(40.08, 1.78, fit=True)], src_o=HV_TXT + "; HV25 quantitative"),
    ref("inner", "Lucey et al. (2023)", 2023, False, length=[e(3.5, kind="dyn")],
        src_l=ab("2206.01798") + " (trapped orbits, consistency test over a few potentials; overdensity to 4.8 kpc)"),
    ref("inner", "Horta et al. (2024)", 2024, False, [pm(24.0, 3.0, fit=True)], src_o=HV_TXT + "; HV25 quantitative"),
    ref("inner", "Vislosky et al. (2024)", 2024, False, length=[e(3.6, 3.0, 5.2)],
        src_l=ab("2312.03854") + " (simulation matched to the v_R map: best 3.6; allowed ~3 to 5.2)"),
    ref("inner", "Zhang et al. (2024)", 2024, False, [pm(34.1, 2.4, fit=True)], [e(4.0, kind="dyn")],
        src_o=HV_TXT + "; HV25 quantitative", src_l=HV_TXT + " (dynamical length ~4 kpc)"),
    # user 2026-12-12: "Jiménez-Arranz et al. 2026 is a quantitative upper limit, but the exact value is qualitative given their
    # methodology and limited simulation test"
    ref("inner", "Jiménez-Arranz et al. (2026)", 2026, False, [pm(29.3, 2.3, fit=False), e(43.7, fit=True, kind="upper")],
        src_o=ab("2604.18329") + " (43.7 uncorrected = quantitative upper limit; 29.3 +- 2.3 bias-corrected = qualitative, user)"),
    # added 2026-12-12 (user: "you missed a dynamical length measurement paper this year arguing building self-consistent model of the
    # galactic bar"): the 3 N-body snapshots whose intrinsic Warm-ILR (looped x1) dynamical length is self-consistent with the data
    # within 5% (their Table in Sec. Conclusion; agama_00248 excluded by the authors); discrete models, no uncertainty -> qualitative
    ref("inner", "Langford et al. (2026)", 2026, False, [e(35.901), e(26.051), e(25.305)],
        [e(3.242, kind="dyn"), e(5.193, kind="dyn"), e(5.94, kind="dyn")],
        src_o="arXiv:2605.12424 text (Conclusion table: agama_00301 / 00372 / 00419)",
        src_l="arXiv:2605.12424 text (Conclusion table: intrinsic Warm-ILR dynamical length R_ILRw of agama_00301 / 00372 / 00419)"),
    # added 2026-12-17 (user: "add the measurement in the paper today: https://arxiv.org/abs/2612.26826"): a self-consistent Schwarzschild
    # orbit-superposition model of the whole Galaxy fitted to Gaia DR4 astrometry + RVs (out to 9.2 kpc from the Sun); two bar solutions fit
    # equally well, both plotted; R_bar = 5 s_LB kpc is the fitted length of the potential's long-bar component (Hunter+24 form), not an
    # orbit-based (x1) length -> no dagger. Placed with the bar-region stellar dynamical models (the authors compare the slow solution with
    # Portail+17, Zhang+24, Clarke & Gerhard 22).
    ref("inner", "Khoperskov et al. (2026)", 2026, False, [e(35.4, 33.0, 37.2, fit=True), e(48.2, 46.7, 50.5, fit=True)],
        [e(4.60, 4.23, 4.97, fit=True), e(3.90, 3.50, 4.37, fit=True)],
        src_o=ab("2612.26826") + " (slow 35.4 +1.8 -2.4 and fast 48.2 +2.3 -1.5; 68% ranges 33.0-37.2 / 46.7-50.5 from the results table)",
        src_l="arXiv:2612.26826 text (R_bar = 5 s_LB: slow 4.60 (4.23-4.97), fast 3.90 (3.50-4.37) kpc)"),
    # gas dynamics: hydrodynamical models of the (l, v) diagram
    ref("gas", "Weiner & Sellwood (1999)", 1999, True, [e(42.0)], [e(3.6)], src_o=ab("astro-ph/9904130"),
        src_l=ab("astro-ph/9904130") + " (model bar semi-major axis)"),
    ref("gas", "Bissantz et al. (2003)", 2003, True, [pm(58.7, 4.9)], src_o=ab("astro-ph/0212516") + " (60 +- 5 Gyr^-1)"),
    ref("gas", "Rodriguez-Fernandez & Combes (2008)", 2008, True, [e(35.0, 30.0, 40.0)], src_o=ab("0806.4252") + " (range 30-40)"),
    ref("gas", "Sormani et al. (2015)", 2015, True, [e(40.0)], src_o=ab("1507.03078")),
    ref("gas", "Li et al. (2016)", 2016, True, [e(33.0)], src_o=ab("1603.09650")),
    ref("gas", "Li et al. (2022)", 2022, False, [e(38.75, 37.5, 40.0)], src_o=ab("2103.10342") + " (range 37.5-40)"),
    ref("gas", "Baba & Hattori (2026)", 2026, False, [e(35.0, 30.0, 40.0, fit=True)],
        src_o=ab("2607.12146") + " (loss-function optimisation; low-loss range 30-40)"),
    ref("gas", "Davis et al. (2026)", 2026, False, [e(40.0, kind="upper")], [pm(4.3, 0.2)],
        src_o=ab("2610.38607") + " (masers associated with the simulated shock front; Omega_p <~ 40)", src_l=ab("2610.38607")),
    # local disc kinematics: moving groups (U-V), R-v_phi ridges, action-angle space. HV25 call all of them qualitative; re-checked against
    # each paper's abstract (and the full text of Binney 2020 and Chiba+21) on 2026-12-12 -- see PROGRESS.
    ref("disc", "Dehnen (2000)", 2000, True, [e(50.88, 46.76, 55.0, fit=True)],
        src_o=ab("astro-ph/9911161") + " ('quantitative comparison': 1.85 +- 0.15 Omega_0; centre from HV25 Fig. 10, i.e. Omega_0 = 27.5)"),
    ref("disc", "Monari et al. (2017)", 2017, False, [e(51.7, kind="lower")],
        src_o=ab("1610.05342") + " ('no less than 1.8 Omega_0' = lower limit; value from HV25 Fig. 10)"),
    ref("disc", "Pérez-Villegas et al. (2017)", 2017, False, [e(39.0)], src_o=HV_FIG),
    ref("disc", "Hunt et al. (2018)", 2018, False, [e(35.75)], src_o=HV_FIG + " (Hunt et al. 2018b)"),
    ref("disc", "Monari et al. (2019)", 2019, False, [e(39.0)], src_o=HV_FIG + " (Monari et al. 2019a)"),
    ref("disc", "Asano et al. (2020)", 2020, False, [e(42.5, 40.0, 45.0)], src_o=HV_FIG),
    ref("disc", "Binney (2020)", 2020, False, [e(34.2, 32.3, 35.2, fit=True)],
        src_o=ab("1912.07023") + " + text: statistic Delta minimal at 35 Gyr^-1 = 34.2 km/s/kpc, favoured 33-36 Gyr^-1 = 32.3-35.2 "
        "(HV25 Fig. 10 plots 36)"),
    ref("disc", "Chiba & Schönrich (2021)", 2021, False, [pm(35.5, 0.8, fit=True)],
        src_o=ab("2102.08388") + " ('precision measurement' 35.5 +- 0.8; HV25 Fig. 10 row 'Chiba et al. (2021)')"),
    ref("disc", "Trick et al. (2021)", 2021, False, [e(34.5, 33.0, 36.0), e(46.5, 45.0, 48.0), e(51.5, 51.0, 52.0)], src_o=HV_FIG),
    ref("disc", "Kawata et al. (2021)", 2021, False, [e(34.0), e(42.0)], src_o=HV_FIG),
    ref("disc", "Trick (2022)", 2022, False, [e(38.5)], src_o=HV_FIG),
    ref("disc", "Lucchini et al. (2024)", 2024, False, [e(40.0)], src_o=HV_FIG),
    ref("disc", "Khalil et al. (2024)", 2024, False, [e(37.0)], src_o=ab("2411.12800") + " (bar adjusted to velocity-distribution peaks)"),
    # stellar halo: resonant substructure (ridges, chevrons, dynamical streams) and a globular-cluster stream
    ref("halo", "Dillamore et al. (2023)", 2023, False, [e(37.5, 35.0, 40.0)], src_o=ab("2303.00008") + " (range 35-40); HV25 qualitative"),
    ref("halo", "Dillamore et al. (2024)", 2024, False, [e(35.0)], src_o=ab("2402.14907") + "; HV25 qualitative"),
    ref("halo", "Dillamore et al. (2025)", 2025, False, [e(31.9, 30.0, 33.7, fit=True)],
        src_o=ab("2503.02926") + " (resonant orbits fitted to stream tracks; 31.9 +1.8 -1.9)"),
    ref("halo", "Byström et al. (2026)", 2026, False, [e(29.1, 28.7, 29.8, fit=True)],
        src_o=ab("2605.07918") + " (M92 stream, probabilistic; 29.1 +0.7 -0.4)"),
    # added 2026-12-17 (user: "add the measurement in the paper today: https://arxiv.org/abs/2612.25297"): bar resonances located in frequency
    # space of the Gaia DR4 stellar halo, fitted with the potential; no bar length
    ref("halo", "Dillamore et al. (2026)", 2026, False, [e(30.4, 29.3, 31.6, fit=True)],
        src_o=ab("2612.25297") + " (halo resonances in Gaia DR4 frequency space; 30.4 +1.2 -1.1)"),
    # star counts: density extent of the bar
    ref("counts", "Benjamin et al. (2005)", 2005, True, length=[pm(4.4, 0.5, fit=True)], src_l=ab("astro-ph/0508325")),
    ref("counts", "López-Corredoira et al. (2007)", 2007, True, length=[e(3.9)], src_l=ab("astro-ph/0606201") + " (7.8 kpc full length)"),
    ref("counts", "Wegg et al. (2015)", 2015, True, length=[pm(5.0, 0.2, fit=True)], src_l=ab("1504.01401")),
    ref("counts", "López-Corredoira et al. (2026)", 2026, False, length=[e(4.0)], src_l=ab("2603.19367") + " (semi-major axis ~4 kpc)"),
]
# left out of the figure, to be discussed in the text (user 2026-12-12: open-cluster tidal stream fits none of the method groups)
NOT_PLOTTED = [ref("disc", "Zhou et al. (2026)", 2026, False, [e(42.5, 40.0, 45.0)],
                   src_o=ab("2603.29360") + " (Hyades tidal stream, range 40-45); not plotted, discussed in text (user 2026-12-12)"),
               # removed to save space (user 2026-12-12: "remove Michtchenko+18 Ramos+18 from the plot to save some space")
               ref("disc", "Michtchenko et al. (2018)", 2018, False, [e(41.0, 38.0, 44.0)],
                   src_o=HV_FIG + " (Michtchenko et al. 2018b; bar value not in the abstract); not plotted, to save space (user)"),
               ref("disc", "Ramos et al. (2018)", 2018, False, [e(54.0)], src_o=HV_FIG + "; not plotted, to save space (user)")]


def this_work():
    q = np.percentile(np.load(CHAIN)[:, 0].astype(float), [16, 50, 84])
    s = json.load(open(X1_SPREAD)) if X1_SPREAD.exists() else {"partial": True}
    if not s.get("partial", True):
        r = s["R_x1_adopted_q16_50_84"]
        src = f"{rel(X1_SPREAD)} ({s['adopted']})"
    else:
        v = json.load(open(X1_POINT))["R_x1_p99"]
        r = [v, v, v]
        src = f"{rel(X1_POINT)} (one design point; posterior spread not yet available)"
        print("WARNING: R_x1 posterior spread not available yet -> no error bar on R_x1")
    tw = ref("this", "This work", 2026, False, [e(q[1], q[0], q[2], fit=True)], [e(r[1], r[0], r[2], fit=True, kind="dyn")],
             src_o=f"{rel(CHAIN)} (16/50/84%)", src_l=src)
    return tw, q, r


def style(group, fit, pre):
    _, col, mk = GROUPS[group]
    k = PRE_GAIA if pre else 1.0
    face = to_rgba(col, (1.0 if fit else A_QUAL_FACE) * k)
    edge = to_rgba(col, (1.0 if fit else A_QUAL_EDGE) * k)
    return mk, face, edge


def draw(ax, y, vals, group, pre, dx_arrow, dagger_dx=None):
    for v in vals:
        xerr = None if v["hi"] == v["lo"] else [[v["v"] - v["lo"]], [v["hi"] - v["v"]]]    # no zero-width caps
        if group == "this":
            ax.errorbar(v["v"], y, xerr=xerr, fmt="*", ms=9.5, color=ACCENT, mec=INK, mew=0.5, ecolor=INK, elinewidth=1.6,
                        capsize=4.0, capthick=1.6, zorder=6)
        else:
            mk, face, edge = style(group, v["fit"], pre)
            ax.errorbar(v["v"], y, xerr=xerr, fmt=mk, ms=6.0 if mk != "h" else 7.0, mfc=face,
                        mec=edge, mew=1.3, ecolor=edge, elinewidth=1.3, capsize=2.2, zorder=5)
            if v["kind"] in ("upper", "lower"):
                sgn = -1 if v["kind"] == "upper" else 1
                ax.annotate("", xy=(v["v"] + sgn * dx_arrow, y), xytext=(v["v"], y), zorder=4,
                            arrowprops=dict(arrowstyle="-|>", color=edge, lw=1.3, mutation_scale=8, shrinkA=0, shrinkB=0))
        if v["kind"] == "dyn" and dagger_dx is not None and v is min(vals, key=lambda x: x["lo"]):   # one dagger per row, leftmost point
            ms = 9.5 if group == "this" else 6.0                   # (user 2026-12-12: ring "too ugly", keep the dagger but obvious)
            off = ms / 2 + dagger_dx if v["lo"] == v["v"] else dagger_dx     # left of the marker / bar start: clear of our line and band
            ax.annotate("†", xy=(v["lo"], y), xytext=(-off, 0), textcoords="offset points", ha="right", va="center_baseline",
                        fontsize=DAGGER_FS, fontweight="bold", color=INK, zorder=6)


def write_csv(tw):
    with open(CSV, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["quantity", "method_group", "reference", "year", "pre_gaia", "value", "low_end", "high_end", "fit_to_data", "kind",
                    "plotted", "source"])
        for plotted, refs in (("yes", [tw] + REFS), ("no", NOT_PLOTTED)):
            for r in refs:
                for qty, key, src in (("Omega_b_km_s_kpc", "omega", r["src_o"]), ("bar_half_length_kpc", "length", r["src_l"])):
                    for v in r[key]:
                        w.writerow([qty, GROUPS[r["group"]][0] if r["group"] in GROUPS else "This work", r["label"], r["year"],
                                    r["pre"], round(v["v"], 3), round(v["lo"], 3), round(v["hi"], 3), v["fit"], v["kind"], plotted, src])
    print(f"wrote {rel(CSV)}")


def short(label):
    """Compact reference names for the single-column figure: 'X et al. (2019)' -> 'X+2019'; 'A & B (2022)' -> 'A & B 2022'."""
    special = {"Rodriguez-Fernandez & Combes (2008)": "Rodriguez-F.+08", "Gaia Collaboration (2023)": "Gaia Collab. 23"}
    if label in special:
        return special[label]
    s = label.replace(" et al. (", "+").replace(" (", " ").rstrip(")")
    return s[:-4] + s[-2:]                                       # two-digit year: 'Bovy+2019' -> 'Bovy+19'


def text_width_in(fig, s, **kw):
    t = fig.text(0, 0, s, **kw)
    w = t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi
    t.remove()
    return w


def main():
    global CHAIN, X1_SPREAD, X1_POINT, FIG, CSV
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--vc-fixed-at-1", action="store_true", help="This work from the S_Vc = 1 posterior (user 2026-12-14)")
    if ap.parse_args().vc_fixed_at_1:
        CHAIN, X1_SPREAD, X1_POINT = CHAIN_VC1, X1_SPREAD_VC1, X1_POINT_VC1
        FIG, CSV = FIG + SFX_VC1, CSV.with_name(CSV.stem + SFX_VC1 + ".csv")
    set_style()
    # single-column figure (user 2026-12-12: "make the legend and label fontsize to be larger. This is a single column plot"); the other
    # single-column paper figures are 3.6 in wide with axis labels 15, ticks 13, legend 11.5 pt
    plt.rcParams.update({"axes.labelsize": 12.5, "xtick.labelsize": 11, "ytick.labelsize": 11, "legend.fontsize": 10.5})
    NAME_FS, HEAD_FS = 8.0, 9.5                                  # smaller author names (user 2026-12-12)
    SPACE = 0.7                                                  # extra gap (in rows) after "This work" (user 2026-12-12)
    tw, q, r = this_work()
    print(f"this work: Omega_b = {q[1]:.2f} (+{q[2] - q[1]:.2f} / -{q[1] - q[0]:.2f}); R_x1 = {r[1]:.2f} (+{r[2] - r[1]:.2f} / -{r[1] - r[0]:.2f}) kpc")
    write_csv(tw)
    rows = [("entry", tw)]
    for g in ORDER:
        rows.append(("header", g))
        rows += [("entry", x) for x in sorted([x for x in REFS if x["group"] == g], key=lambda x: x["year"])]
    n = len(rows)
    ys = -np.arange(n) - SPACE * (np.arange(n) > 0)              # row positions; "This work" set apart
    span = n + SPACE
    print(f"{n} rows: {sum(1 for x in REFS if x['omega'])} Omega_b references, {sum(1 for x in REFS if x['length'])} length references")

    W, rh, top, bot, left, right, gap = 3.6, 0.134, 0.92, 0.52, 0.03, 0.05, 0.10
    H = span * rh + top + bot
    fig = plt.figure(figsize=(W, H))
    names = [short(it["label"]) if k == "entry" and it["group"] != "this" else "This work" for k, it in rows if k == "entry"]
    w_name = max(text_width_in(fig, s, fontsize=NAME_FS, family="serif") for s in names)
    w_head = max(text_width_in(fig, HEAD[g], fontsize=HEAD_FS, fontweight="bold") for g in ORDER) + 0.16
    lab = max(w_name + 0.07, w_head) + left
    rem = W - lab - gap - right
    w_o, w_l = 0.665 * rem, 0.335 * rem
    print(f"label column {lab:.2f} in (names {w_name:.2f}, headers {w_head:.2f}); panels {w_o:.2f} + {w_l:.2f} in")
    ax_o = fig.add_axes([lab / W, bot / H, w_o / W, span * rh / H])
    ax_l = fig.add_axes([(lab + w_o + gap) / W, bot / H, w_l / W, span * rh / H], sharey=ax_o)
    head_tr = blended_transform_factory(fig.transFigure, ax_o.transData)

    yt, yl = [], []
    for i, (kind, item) in enumerate(rows):
        y = ys[i]
        if kind == "header":
            name, col, mk = GROUPS[item]
            fig.add_artist(Line2D([(left + 0.06) / W], [y], transform=head_tr, ls="none", marker=mk, ms=6.5, color=col))
            fig.text((left + 0.15) / W, y, HEAD[item], transform=head_tr, ha="left", va="center", fontsize=HEAD_FS, fontweight="bold", color=INK)
            for ax in (ax_o, ax_l):
                ax.axhline(y + (0.5 + SPACE / 2 if i == 1 else 0.5), color=INK_MUTED, lw=0.5, ls=":", zorder=1)
            continue
        yt.append(y)
        yl.append("This work" if item["group"] == "this" else short(item["label"]))
        draw(ax_o, y, item["omega"], item["group"], item["pre"], 7.0)
        draw(ax_l, y, item["length"], item["group"], item["pre"], 0.4, dagger_dx=2.5)

    ax_o.axvspan(q[0], q[2], color=ACCENT, alpha=0.14, lw=0, zorder=0)
    ax_o.axvline(q[1], color=ACCENT, lw=0.9, ls="--", zorder=0.5)
    ax_l.axvspan(r[0], r[2], color=ACCENT, alpha=0.14, lw=0, zorder=0)
    ax_l.axvline(r[1], color=ACCENT, lw=0.9, ls="--", zorder=0.5)
    ax_o.set_yticks(yt)
    ax_o.set_yticklabels(yl, fontsize=NAME_FS)
    lb = ax_o.get_yticklabels()[0]
    lb.set_fontweight("bold")
    lb.set_color(INK)
    lb.set_fontsize(HEAD_FS)
    ax_o.set_ylim(ys[-1] - 0.6, 0.6)
    ax_o.tick_params(axis="y", length=0, pad=3)
    ax_l.tick_params(axis="y", length=0, labelleft=False)
    ax_o.set_xlim(20, 65)
    ax_o.set_xticks(np.arange(20, 61, 10))
    ax_o.set_xticks(np.arange(20, 66, 5), minor=True)
    ax_l.set_xlim(2.5, 6.2)
    ax_l.set_xticks([3, 4, 5, 6])
    ax_l.set_xticks(np.arange(2.5, 6.1, 0.5), minor=True)
    ax_o.set_xlabel(r"$\Omega_b$ [km s$^{-1}$ kpc$^{-1}$]")
    ax_l.set_xlabel(r"$R_b$ [kpc]")
    for ax, t in ((ax_o, "(a)"), (ax_l, "(b)")):                  # above each panel
        ax.text(0.0, 1.004, t, transform=ax.transAxes, ha="left", va="bottom", fontsize=11.5, fontweight="bold", color=INK)

    # legend on top: the encodings (the method groups are named by the headers)
    grey = "#6b6b6b"
    hs = [(Patch(fc=ACCENT, alpha=0.25, ec="none"), Line2D([], [], ls="none", marker="*", ms=10, color=ACCENT, mec=INK, mew=0.5)),
          Line2D([], [], ls="none", marker="o", ms=6.5, mfc=grey, mec=grey, mew=1.3),
          Line2D([], [], ls="none", marker="o", ms=6.5, mfc=to_rgba(grey, A_QUAL_FACE), mec=to_rgba(grey, A_QUAL_EDGE), mew=1.3),
          Line2D([], [], ls="none", marker="o", ms=6.5, mfc=to_rgba(grey, PRE_GAIA), mec=to_rgba(grey, PRE_GAIA), mew=1.3),
          Line2D([], [], ls="none", marker=r"$\leftarrow$", ms=11, color=grey),
          Line2D([], [], ls="none", marker=r"$\dagger$", ms=11, color=INK)]
    labels = ["This work (16–84%)", "Fit to data", "Qualitative", "Pre-Gaia", "Upper/lower limit", "Dynamical length"]
    fig.legend(hs, labels, loc="upper center", bbox_to_anchor=(0.5, (H - 0.02) / H), ncol=2, handletextpad=0.4, columnspacing=1.0,
               labelspacing=0.4, borderaxespad=0.0, handler_map={tuple: HandlerTuple(ndivide=None, pad=0.0)})

    out = FIG_DIR / f"{FIG}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    for ext in (".png", ".pdf"):
        fig.savefig(out.with_suffix(ext), pad_inches=0.04)
    print(f"saved {rel(out)} (+ .pdf), {W:.2f} x {H:.2f} in")


if __name__ == "__main__":
    main()
