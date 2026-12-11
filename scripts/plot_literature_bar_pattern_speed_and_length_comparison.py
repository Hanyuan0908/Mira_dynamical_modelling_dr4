"""Literature comparison of the Milky Way bar pattern speed and bar half-length, grouped by method, with this work.

Asked by the user (2026-12-12): "Make a plot comparing the pattern speed and bar length in the literatures. I refer you to
the review in Hunt & Vasiliev 2025 for a summary of previous bar pattern speed and length measurement, and how they plot
the pattern speed comparison plot. x-axis shows the pattern speed with errorbar and y-axis is discrete for different values
obtained. You can colour and group them by the methodology (e.g. gas modelling, disk resonances, halo resonances, direct
observation of bar etc)".

Sources (every value carries its source in the CSV written next to the figure):
  * HV25 Fig. 10 -- Hunt & Vasiliev 2025 (arXiv:2501.04075), values read off the vector PDF of their Fig. 10
    (`plots/fig10_bar_pattern_speed.pdf` in the arXiv source; axis calibrated on the tick labels 20 and 55). Their row
    "Sanders et al. (2023)" (41 +- 3) is Sanders, Smith & Evans 2019 (arXiv:1903.02009, 41 +- 3); the review's text cites it
    as Sanders2019b and its bibliography has no Sanders 2023 entry.
  * HV25 text -- values quoted in the review's text (Gaia Collaboration 2023 asymmetric error; Zhang+24 bar length ~4 kpc).
  * arXiv abstract -- the value as stated in the paper's arXiv abstract (gas dynamics, Debattista+02, post-2024 papers,
    bar lengths). Bissantz+03 quote 60 +- 5 Gyr^-1 = 58.7 +- 4.9 km/s/kpc.
Values are as published: no rescaling to a common R0 or v_c.

Ranges (e.g. 30-40) are drawn as a marker at the centre with a bar spanning the range; upper limits as a left arrow.
Open markers in the length panel: dynamical length (extent of trapped bar orbits) rather than a density/model extent.

This work: Omega_b from the adopted v_c-rescaled Hunter+24 chain (Decision (user) 2026-12-09); R_x1 = p99 of the x1-orbit
R_apo at design point idx 973 (no uncertainty yet: one design point).

Run: python plot_literature_bar_pattern_speed_and_length_comparison.py
Out: figures/paper/literature_comparison_bar_pattern_speed_and_bar_half_length_by_method.{png,pdf}
     results/literature_bar_pattern_speed_and_half_length_compilation.csv
"""
import csv
import json

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from common import ACCENT, FIG_DIR, INK, INK_MUTED, RESULTS_DIR, rel, set_style

RUN = "gaia_dr4_mira_lmcw0686_hunter24_bar4_vc_phib15to30"
CHAIN = RESULTS_DIR / RUN / "chain_sym_r0.3_z2_dz2_B_vc_scale_free_with_potential_bar_prior.npy"
X1_JSON = RESULTS_DIR / RUN / "x1_adopted_model_point.json"
FIG = "paper/literature_comparison_bar_pattern_speed_and_bar_half_length_by_method"
CSV = RESULTS_DIR / "literature_bar_pattern_speed_and_half_length_compilation.csv"

# groups: colour (checked for colour-blind separation, see PROGRESS 2026-12-12) and marker shape (secondary encoding)
GROUPS = {
    "inner": ("Inner-Galaxy stellar kinematics", "#0072b2", "o"),
    "gas": ("Gas dynamics", "#009e73", "s"),
    "disc": ("Local disc kinematics", "#a64d9a", "D"),
    "halo": ("Stellar halo", "#5ec2f0", "^"),
    "counts": ("Star counts", "#4a4a4a", "h"),
}
ORDER_OMEGA = ["inner", "gas", "disc", "halo"]
ORDER_LENGTH = ["inner", "gas", "counts"]

HV_FIG, HV_TXT = "HV25 Fig. 10", "HV25 text"
ab = "arXiv:{} abstract".format


def e(v, lo=None, hi=None, kind="est"):
    """One value: v with its lower/upper ends (an error bar or a quoted range); kind est | upper | dyn."""
    return dict(v=v, lo=v if lo is None else lo, hi=v if hi is None else hi, kind=kind)


def pm(v, s, kind="est"):
    return e(v, v - s, v + s, kind)


# ---- pattern speed [km/s/kpc] ----
OMEGA = [
    # inner-Galaxy stellar kinematics: continuity equation / Tremaine-Weinberg, M2M and kinematic-map fits
    ("inner", "Debattista et al. (2002)", 2002, [pm(59.0, 5.0)], ab("astro-ph/0203375") + " (+~10 systematic)"),
    ("inner", "Portail et al. (2017)", 2017, [pm(39.0, 3.5)], ab("1608.07954")),
    ("inner", "Bovy et al. (2019)", 2019, [pm(41.0, 3.0)], ab("1905.11404")),
    ("inner", "Sanders et al. (2019)", 2019, [pm(41.0, 3.0)], ab("1903.02009") + "; HV25 Fig. 10 row 'Sanders et al. (2023)'"),
    ("inner", "Clarke et al. (2019)", 2019, [e(37.5, 34.5, 40.5)], HV_FIG),
    ("inner", "Clarke & Gerhard (2022)", 2022, [pm(33.29, 1.81)], HV_TXT),
    ("inner", "Gaia Collaboration (2023)", 2023, [e(38.1, 36.1, 40.7)], HV_TXT + " (38.1 +2.6 -2.0)"),
    ("inner", "Leung et al. (2023)", 2023, [pm(40.08, 1.78)], HV_TXT),
    ("inner", "Horta et al. (2024)", 2024, [pm(24.0, 3.0)], HV_TXT),
    ("inner", "Zhang et al. (2024)", 2024, [pm(34.1, 2.4)], HV_TXT),
    ("inner", "Jiménez-Arranz et al. (2026)", 2026, [pm(29.3, 2.3), e(43.7, kind="upper")],
     ab("2604.18329") + " (29.3 +- 2.3 bias-corrected; 43.7 uncorrected = upper limit)"),
    # gas dynamics: hydrodynamical models of the (l, v) diagram
    ("gas", "Weiner & Sellwood (1999)", 1999, [e(42.0)], ab("astro-ph/9904130")),
    ("gas", "Bissantz et al. (2003)", 2003, [pm(58.7, 4.9)], ab("astro-ph/0212516") + " (60 +- 5 Gyr^-1)"),
    ("gas", "Rodriguez-Fernandez & Combes (2008)", 2008, [e(35.0, 30.0, 40.0)], ab("0806.4252") + " (range 30-40)"),
    ("gas", "Sormani et al. (2015)", 2015, [e(40.0)], ab("1507.03078")),
    ("gas", "Li et al. (2016)", 2016, [e(33.0)], ab("1603.09650")),
    ("gas", "Li et al. (2022)", 2022, [e(38.75, 37.5, 40.0)], ab("2103.10342") + " (range 37.5-40)"),
    ("gas", "Baba & Hattori (2026)", 2026, [e(35.0, 30.0, 40.0)], ab("2607.12146") + " (low-loss range 30-40)"),
    ("gas", "Davis et al. (2026)", 2026, [e(40.0, kind="upper")], ab("2610.38607") + " (Omega_p <~ 40)"),
    # local disc kinematics: moving groups (U-V), R-v_phi ridges, action-angle, disc streams
    ("disc", "Dehnen (2000)", 2000, [e(50.88, 47.88, 53.88)], HV_FIG),
    ("disc", "Monari et al. (2017)", 2017, [e(51.7)], HV_FIG),
    ("disc", "Pérez-Villegas et al. (2017)", 2017, [e(39.0)], HV_FIG),
    ("disc", "Hunt et al. (2018)", 2018, [e(35.75)], HV_FIG + " (Hunt et al. 2018b)"),
    ("disc", "Michtchenko et al. (2018)", 2018, [e(41.0, 38.0, 44.0)], HV_FIG + " (Michtchenko et al. 2018b)"),
    ("disc", "Ramos et al. (2018)", 2018, [e(54.0)], HV_FIG),
    ("disc", "Monari et al. (2019)", 2019, [e(39.0)], HV_FIG + " (Monari et al. 2019a)"),
    ("disc", "Asano et al. (2020)", 2020, [e(42.5, 40.0, 45.0)], HV_FIG),
    ("disc", "Binney (2020)", 2020, [e(36.0)], HV_FIG),
    ("disc", "Chiba et al. (2021)", 2021, [e(35.5, 34.7, 36.3)], HV_FIG),
    ("disc", "Trick et al. (2021)", 2021, [e(34.5, 33.0, 36.0), e(46.5, 45.0, 48.0), e(51.5, 51.0, 52.0)], HV_FIG),
    ("disc", "Kawata et al. (2021)", 2021, [e(34.0), e(42.0)], HV_FIG),
    ("disc", "Trick (2022)", 2022, [e(38.5)], HV_FIG),
    ("disc", "Lucchini et al. (2024)", 2024, [e(40.0)], HV_FIG),
    ("disc", "Khalil et al. (2024)", 2024, [e(37.0)], ab("2411.12800")),
    ("disc", "Zhou et al. (2026)", 2026, [e(42.5, 40.0, 45.0)], ab("2603.29360") + " (Hyades stream, range 40-45)"),
    # stellar halo: resonant substructure (ridges, chevrons, dynamical streams) and a globular-cluster stream
    ("halo", "Dillamore et al. (2023)", 2023, [e(37.5, 35.0, 40.0)], ab("2303.00008") + " (range 35-40)"),
    ("halo", "Dillamore et al. (2024)", 2024, [e(35.0)], ab("2402.14907")),
    ("halo", "Dillamore et al. (2025)", 2025, [e(31.9, 30.0, 33.7)], ab("2503.02926") + " (31.9 +1.8 -1.9)"),
    ("halo", "Byström et al. (2026)", 2026, [e(29.1, 28.7, 29.8)], ab("2605.07918") + " (M92 stream, 29.1 +0.7 -0.4)"),
]

# ---- bar half-length [kpc] ----
LENGTH = [
    ("inner", "Lucey et al. (2023)", 2023, [e(3.5, kind="dyn")], ab("2206.01798") + " (trapped orbits; overdensity to 4.8 kpc)"),
    ("inner", "Vislosky et al. (2024)", 2024, [e(3.6, 3.0, 5.2)], ab("2312.03854") + " (best 3.6; allowed ~3 to 5.2)"),
    ("inner", "Zhang et al. (2024)", 2024, [e(4.0, kind="dyn")], HV_TXT + " (dynamical length ~4 kpc)"),
    ("gas", "Weiner & Sellwood (1999)", 1999, [e(3.6)], ab("astro-ph/9904130") + " (model bar semi-major axis)"),
    ("gas", "Davis et al. (2026)", 2026, [pm(4.3, 0.2)], ab("2610.38607")),
    ("counts", "Benjamin et al. (2005)", 2005, [pm(4.4, 0.5)], ab("astro-ph/0508325")),
    ("counts", "López-Corredoira et al. (2007)", 2007, [e(3.9)], ab("astro-ph/0606201") + " (7.8 kpc full length)"),
    ("counts", "Wegg et al. (2015)", 2015, [pm(5.0, 0.2)], ab("1504.01401")),
    ("counts", "López-Corredoira et al. (2026)", 2026, [e(4.0)], ab("2603.19367") + " (semi-major axis ~4 kpc)"),
]


def this_work():
    ch = np.load(CHAIN)[:, 0].astype(float)
    q = np.percentile(ch, [16, 50, 84])
    rx1 = json.load(open(X1_JSON))["R_x1_p99"]
    return q, float(rx1)


def rows_for(entries, order):
    """Row list top to bottom: ('this',) then per group a header row and its entries (oldest first)."""
    rows = [("this", None)]
    for g in order:
        rows.append(("header", g))
        for ent in sorted([x for x in entries if x[0] == g], key=lambda x: x[2]):
            rows.append(("entry", ent))
    return rows


def draw_panel(ax, rows, this_val, this_band, xlim, xlabel, dx_arrow, this_text, text_x):
    n = len(rows)
    ylab, yt, heads = [], [], []
    for i, (kind, item) in enumerate(rows):
        y = -i
        if kind == "this":
            yt.append(y)
            ylab.append("This work")
            lo, hi = this_band if this_band is not None else (this_val, this_val)
            ax.errorbar(this_val, y, xerr=[[this_val - lo], [hi - this_val]], fmt="*", ms=13, color=ACCENT, mec=INK,
                        mew=0.6, elinewidth=1.6, capsize=3, zorder=5)
            ax.text(text_x, y, this_text, ha="left", va="center", fontsize=10.5, color=INK, zorder=5)
        elif kind == "header":
            name, col, mk = GROUPS[item]
            if i > 1:
                ax.axhline(y + 0.5, color=INK_MUTED, lw=0.6, ls=":", zorder=1)
            heads.append(len(yt))
            yt.append(y)
            ylab.append(name)
        else:
            g, label, _, vals, _ = item
            _, col, mk = GROUPS[g]
            yt.append(y)
            ylab.append(label)
            for val in vals:
                open_ = val["kind"] == "dyn"
                ax.errorbar(val["v"], y, xerr=[[val["v"] - val["lo"]], [val["hi"] - val["v"]]], fmt=mk, ms=6.5 if mk != "h" else 7.5,
                            color=col, mfc="white" if open_ else col, mec=col, mew=1.5, elinewidth=1.4, capsize=2.5, zorder=5)
                if val["kind"] == "upper":
                    ax.annotate("", xy=(val["v"] - dx_arrow, y), xytext=(val["v"], y), zorder=4,
                                arrowprops=dict(arrowstyle="-|>", color=col, lw=1.4, mutation_scale=9, shrinkA=0, shrinkB=0))
    if this_band is not None:
        ax.axvspan(*this_band, color=ACCENT, alpha=0.14, lw=0, zorder=0)
    ax.axvline(this_val, color=ACCENT, lw=1.0, ls="--", zorder=0.5)
    ax.set_yticks(yt)
    ax.set_yticklabels(ylab, fontsize=10)
    tl = ax.get_yticklabels()
    for k in [0] + heads:
        tl[k].set_fontweight("bold")
        tl[k].set_color(INK)
        tl[k].set_fontsize(10.5)
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(-n + 0.4, 0.6)
    ax.set_xlim(*xlim)
    ax.set_xlabel(xlabel)


def write_csv(q, rx1):
    CSV.parent.mkdir(parents=True, exist_ok=True)
    with open(CSV, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["quantity", "method_group", "reference", "year", "value", "low_end", "high_end", "kind", "source"])
        for qty, entries in (("Omega_b_km_s_kpc", OMEGA), ("bar_half_length_kpc", LENGTH)):
            for g, label, year, vals, src in entries:
                for v in vals:
                    w.writerow([qty, GROUPS[g][0], label, year, v["v"], v["lo"], v["hi"], v["kind"], src])
        w.writerow(["Omega_b_km_s_kpc", "This work", "This work", 2026, round(q[1], 3), round(q[0], 3), round(q[2], 3), "est",
                    f"{rel(CHAIN)} (16/50/84%)"])
        w.writerow(["bar_half_length_kpc", "This work", "This work", 2026, round(rx1, 3), round(rx1, 3), round(rx1, 3), "dyn",
                    f"{rel(X1_JSON)} R_x1_p99 (one design point, no uncertainty)"])
    print(f"wrote {rel(CSV)}")


def main():
    set_style()
    q, rx1 = this_work()
    print(f"this work: Omega_b = {q[1]:.2f} (+{q[2] - q[1]:.2f} / -{q[1] - q[0]:.2f}); R_x1 = {rx1:.2f} kpc")
    write_csv(q, rx1)
    rows_o, rows_l = rows_for(OMEGA, ORDER_OMEGA), rows_for(LENGTH, ORDER_LENGTH)
    print(f"rows: Omega_b {len(rows_o)} ({len(OMEGA)} references), length {len(rows_l)} ({len(LENGTH)} references)")

    rh = 0.168                                   # inches per row
    W, top, bot = 7.37, 0.08, 0.55
    H = len(rows_o) * rh + top + bot
    fig = plt.figure(figsize=(W, H))
    lab_o, w_o, gap, lab_l, w_l = 1.95, 2.05, 0.12, 1.95, 1.30
    ax_o = fig.add_axes([lab_o / W, bot / H, w_o / W, len(rows_o) * rh / H])
    hl = len(rows_l) * rh
    ax_l = fig.add_axes([(lab_o + w_o + gap + lab_l) / W, (H - top - hl) / H, w_l / W, hl / H])
    draw_panel(ax_o, rows_o, q[1], (q[0], q[2]), (20, 66), r"$\Omega_b$ [km s$^{-1}$ kpc$^{-1}$]", 6.0,
               rf"${q[1]:.1f}^{{+{q[2] - q[1]:.1f}}}_{{-{q[1] - q[0]:.1f}}}$", q[2] + 1.5)
    ax_o.set_xticks(np.arange(20, 66, 10))
    ax_o.set_xticks(np.arange(20, 66, 5), minor=True)
    draw_panel(ax_l, rows_l, rx1, None, (2.8, 5.7), r"$R_b$ [kpc]", 0.4, rf"${rx1:.1f}$", rx1 + 0.2)
    ax_l.set_xticks([3, 4, 5])
    ax_l.set_xticks(np.arange(3, 5.6, 0.5), minor=True)
    for ax, t in ((ax_o, "(a)"), (ax_l, "(b)")):
        ax.text(0.965, 0, t, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=12, fontweight="bold", color=INK)

    # legend under panel (b)
    hs = [Line2D([], [], ls="none", marker="*", ms=12, color=ACCENT, mec=INK, mew=0.6, label="This work (Gaia DR4 Miras)")]
    for g in ("inner", "gas", "disc", "halo", "counts"):
        name, col, mk = GROUPS[g]
        hs.append(Line2D([], [], ls="none", marker=mk, ms=7, color=col, label=name))
    hs.append(Line2D([], [], ls="none", marker="o", ms=7, mfc="white", mec=INK_MUTED, mew=1.5,
                     label="Open: trapped-orbit\n(dynamical) length"))
    hs.append(Line2D([], [], ls="none", marker=r"$\leftarrow$", ms=12, color=INK_MUTED, label="Upper limit"))
    hs.insert(1, Patch(fc=ACCENT, alpha=0.25, ec="none", label=r"This work, 16–84%"))
    leg_ax = fig.add_axes([(lab_o + w_o + gap + 0.15) / W, bot / H, (lab_l + w_l - 0.15) / W, (H - top - hl - 1.0) / H])
    leg_ax.axis("off")
    leg_ax.legend(handles=hs, loc="upper left", fontsize=10.5, handletextpad=0.5, labelspacing=0.75, borderaxespad=0.0)

    out = FIG_DIR / f"{FIG}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    for ext in (".png", ".pdf"):
        fig.savefig(out.with_suffix(ext), pad_inches=0.08)
    print(f"saved {rel(out)} (+ .pdf)")


if __name__ == "__main__":
    main()
