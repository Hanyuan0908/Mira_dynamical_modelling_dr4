"""Why does the face-on Mira map of Zhang et al. (2024, MNRAS 535, 2873; Fig. 2 middle) look more complete than ours? (user, 2026-12-11:
"keep your original style, just find out why Zhang et al. 2024 is more complete than yours")

Metric: on 0.4 kpc cells over x, y in [-10, 10] kpc (their grid, 50 x 50), the share of EMPTY cells, over the whole square and near the Sun
(x -10..-6, |y| < 3). For their figure the same is measured as the white area of their rendered panel (PDF page 4, 400 dpi): 3.1% and 0.9%.

Cumulative steps from our analysis sample towards their selection (positions: observe.to_galactocentric, our frame; LMC aperture, GC members
and d >= 30 kpc removed at every step):
  A  analysis sample: reliable RV, XP class O, 2MASS J and Ks quality A-C, our W_JKs (0.686) LMC relation, DR4 periods (the first figure);
  B  + stars without a reliable RV (the current figure);
  C  + stars whose 2MASS J or Ks quality is D, E or F (measured magnitudes; U / X never): Zhang+24 state no 2MASS quality cut;
  D  + stars without an XP class ("?", 14,082 targets) that pass Zhang+24's O-rich cuts for that case: W_BPRP - W_JKs < 1,
       Delta G > 1.2 log P - 2.22, G_BP - G_RP > 7 log P - 13.20 (W_BPRP = G_RP - 1.3 (BP - RP), W_JKs = Ks - 0.686 (J - Ks); DR3 P, Delta G);
  E  Zhang+24's distance relation instead of ours: Sanders (2023) LMC W_KJK = Ks - 0.473 (J - Ks), M = -7.53 - 4.05 (log P - 2.3) below 2.6,
       -8.75 - 6.99 (log P - 2.6) above;
  F  Zhang+24's period and amplitude cuts and DR3 periods: DR3 P > 150 d, DR3 Delta G > 0.4, distances from the DR3 period.
(Their sample: 55,586 O-rich Mira candidates.)
Figure: figures/test_mira_face_on_map_completeness_vs_zhang2024_step_by_step.png (their panel, A-F in our style, empty-cell shares).
Run: python scripts/test_mira_face_on_map_completeness_vs_zhang2024.py
"""
from pathlib import Path

import fitz
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from PIL import Image

from common import DATA_DIR, ACCENT, INK, INK_2, CMAP_SEQ_W, set_style, savefig
from observe import to_galactocentric
from check_dr4_lpv_2mass_crossmatch_lmc import load_xmatch
from dr4_mira_6d_and_kinematic_maps_mira_lc_vlos import dr4_dominant_period
from make_final_mira_6d_catalogue import REL, mag

TARGETS = Path.home() / "Library/CloudStorage/Dropbox/python_script/mira_lc/data/dr4_prep/targets.csv"
POS = DATA_DIR / "gaia_dr4_orich_mira_selection_positions_with_and_without_rv_lmc_wesenheit0686_relation.csv"
PDF = Path.home() / "Desktop/PhD_projects/paper_mine/Bar_chrono_kinematics.pdf"
R0 = 8.122
EDGES = np.linspace(-10, 10, 51)
Z24 = dict(e=0.473, a=-7.53, b=-4.05, c=-6.99)


def table():
    t = pd.read_csv(TARGETS, usecols=["source_id", "l", "b", "phot_g_mean_mag", "phot_rp_mean_mag", "bp_rp", "period", "amplitude", "C_or_O",
                                      "lmc_aperture", "gc_cluster"], low_memory=False)
    t = t[t["C_or_O"].isin(["O", "?"])].copy()
    pos = pd.read_csv(POS, usecols=["source_id", "rv_status", "in_galactic_6d_sample"])
    t = t.merge(pos, on="source_id", how="left")
    xm, _ = load_xmatch()
    xm = xm.dropna(subset=["dr3_source_id"]).copy()
    xm["dr3_source_id"] = xm["dr3_source_id"].astype(np.int64)
    xm["ph_qual"] = xm["ph_qual"].map(lambda q: q.decode() if isinstance(q, bytes) else q)
    xm = xm.sort_values("dr3_angular_distance_mas").drop_duplicates("dr3_source_id")
    xm["source_id_dr4"] = xm["source_id"].astype(np.int64).astype("Int64")
    t = t.merge(xm[["dr3_source_id", "source_id_dr4", "j_m", "ks_m", "ph_qual"]].rename(columns={"dr3_source_id": "source_id"}), on="source_id", how="left")
    per = dr4_dominant_period(t["source_id_dr4"].dropna().astype(np.int64))
    per["source_id_dr4"] = per["source_id_dr4"].astype("Int64")
    t = t.merge(per, on="source_id_dr4", how="left")
    v2 = pd.read_csv(Path.home() / "Library/CloudStorage/Dropbox/python_script/mira_lc/data/dr4_rv/release/dr4_mira_vlos_v2_final_20261203/"
                     "dr4_mira_vlos_v2.csv", usecols=["source_id", "period"]).rename(columns={"period": "period_release"})
    t = t.merge(v2, on="source_id", how="left")
    t["p_ours"] = np.where(np.isfinite(t["period_dr4"]), t["period_dr4"], np.where(np.isfinite(t["period_release"]), t["period_release"], t["period"]))
    q = t["ph_qual"].fillna("XXX").astype(str)
    t["q_ac"] = (q.str[0].isin(list("ABC")) & q.str[2].isin(list("ABC")) & np.isfinite(t["j_m"]) & np.isfinite(t["ks_m"])).to_numpy()
    t["q_meas"] = (~q.str[0].isin(["U", "X"]) & ~q.str[2].isin(["U", "X"]) & np.isfinite(t["j_m"]) & np.isfinite(t["ks_m"])).to_numpy()
    lp3 = np.log10(t["period"])
    wbprp = t["phot_rp_mean_mag"] - 1.3 * t["bp_rp"]
    wjk = t["ks_m"] - 0.686 * (t["j_m"] - t["ks_m"])
    t["z24_orich_cuts"] = ((wbprp - wjk < 1) & (t["amplitude"] > 1.2 * lp3 - 2.22) & (t["bp_rp"] > 7 * lp3 - 13.20)).to_numpy()
    t["galactic"] = (~t["lmc_aperture"].astype(str).str.lower().eq("true") & t["gc_cluster"].isna()).to_numpy()
    return t


def positions(t, rel, period_col):
    lp = np.log10(t[period_col].to_numpy(float))
    W = t["ks_m"].to_numpy(float) - rel["e"] * (t["j_m"].to_numpy(float) - t["ks_m"].to_numpy(float))
    d = 10 ** ((W - mag(rel, lp)) / 5 - 2)
    ok = np.isfinite(d) & (d < 30)
    x = np.full(len(t), np.nan)
    y = np.full(len(t), np.nan)
    n = int(ok.sum())
    xx, yy, *_ = to_galactocentric(t["l"].to_numpy(float)[ok], t["b"].to_numpy(float)[ok], d[ok], np.zeros(n), np.zeros(n), np.zeros(n))
    x[ok], y[ok] = xx, yy
    return x, y


def empty_shares(x, y):
    h = np.histogram2d(x[np.isfinite(x)], y[np.isfinite(y)], bins=[EDGES, EDGES])[0]
    c = 0.5 * (EDGES[1:] + EDGES[:-1])
    X, Y = np.meshgrid(c, c, indexing="ij")
    near = (X < -6) & (np.abs(Y) < 3)
    return h, np.mean(h == 0), np.mean(h[near] == 0)


def their_panel():
    d = fitz.open(PDF)
    pg = d[3]
    r = pg.rect
    pix = pg.get_pixmap(dpi=400, clip=fitz.Rect(r.width * 0.33, r.height * 0.445, r.width * 0.62, r.height * 0.66))
    im = np.frombuffer(pix.samples, np.uint8).reshape(pix.height, pix.width, pix.n)[..., :3]
    ax_im = im[46:704, 144:882]                              # inside the axes: x 140-885 px = -10..10 kpc, y 42-707 px = 10..-10 kpc
    white = ax_im.min(axis=2) > 235
    hh, ww = white.shape
    near = np.zeros_like(white)
    near[int(hh * 0.35):int(hh * 0.65), :int(ww * 0.2)] = True   # x -10..-6, |y| < 3
    return ax_im, white.mean(), white[near].mean()


def main():
    t = table()
    ours = {k: REL["lmc686"][k] for k in ["e", "a", "b", "c"]}
    base = t["galactic"] & (t["C_or_O"] == "O")
    six = t["in_galactic_6d_sample"].fillna(False).astype(bool)
    steps = [
        ("A  analysis sample (RV, A-C)", six & t["q_ac"], ours, "p_ours"),
        ("B  + no reliable RV", base & t["q_ac"], ours, "p_ours"),
        ("C  + 2MASS quality D/E/F", base & t["q_meas"], ours, "p_ours"),
        ("D  + no XP class, Zhang+24 cuts", t["galactic"] & t["q_meas"] & ((t["C_or_O"] == "O") | ((t["C_or_O"] == "?") & t["z24_orich_cuts"])), ours, "p_ours"),
    ]
    selD = steps[-1][1]
    steps.append(("E  Zhang+24 PLR (W_KJK)", selD, Z24, "p_ours"))
    selF = selD & (t["period"] > 150) & (t["amplitude"] > 0.4)
    steps.append(("F  DR3 P > 150 d, Delta G > 0.4, DR3 P", selF, Z24, "period"))
    img, w_all, w_near = their_panel()
    print(f"Zhang+24 Fig. 2 (55,586 stars): white area {100 * w_all:.1f}% of the +-10 kpc square, near the Sun {100 * w_near:.1f}%")
    res = []
    for lab, sel, rel, pcol in steps:
        x, y = positions(t[sel.to_numpy()], rel, pcol)
        h, e_all, e_near = empty_shares(x, y)
        n_in = int(np.sum((np.abs(x) < 10) & (np.abs(y) < 10)))
        res.append((lab, x, y, h, e_all, e_near))
        print(f"{lab:38s}: N {int(np.isfinite(x).sum()):6,} (inside +-10 kpc {n_in:6,}); empty 0.4 kpc cells {100 * e_all:4.1f}%, near the Sun {100 * e_near:4.1f}%")
    # what the distance relation (step D -> E) does: stars in the outer part of the square (R > 10 kpc, inside +-10), by log P
    tD = t[selD.to_numpy()]
    lpD = np.log10(tD["p_ours"].to_numpy(float))
    for lab_, x_, y_ in [("D (ours, W_JKs 0.686)", res[3][1], res[3][2]), ("E (Zhang+24, W_KJK 0.473)", res[4][1], res[4][2])]:
        outer = (np.abs(x_) < 10) & (np.abs(y_) < 10) & (np.hypot(x_, y_) > 10)
        print(f"  {lab_}: stars at R > 10 kpc inside the square {outer.sum():,}, of which log P > 2.6 {np.sum(outer & (lpD > 2.6)):,}")
    rD = np.hypot(res[3][1], res[3][2])
    rE = np.hypot(res[4][1], res[4][2])
    ok = np.isfinite(rD) & np.isfinite(rE)
    for lo_, hi_ in [(1.9, 2.3), (2.3, 2.6), (2.6, 3.0)]:
        m = ok & (lpD >= lo_) & (lpD < hi_)
        print(f"  log P {lo_}-{hi_}: heliocentric (in-plane) distance, Zhang+24 relation / ours, median "
              f"{np.median(np.hypot(res[4][1][m] + R0, res[4][2][m]) / np.hypot(res[3][1][m] + R0, res[3][2][m])):.3f} (N {m.sum():,})")
    q = t[selD.to_numpy() & ~((t["C_or_O"] == "O").to_numpy())]
    print(f"  step D adds {len(q):,} unclassified-XP stars; their |b| median {np.median(np.abs(q['b'])):.1f} deg, |b| < 2 deg {np.mean(np.abs(q['b']) < 2):.2f} "
          f"(XP-O stars: {np.median(np.abs(t.loc[base, 'b'])):.1f} deg, {np.mean(np.abs(t.loc[base, 'b']) < 2):.2f})")

    set_style()
    fig, axs = plt.subplots(2, 4, figsize=(13.0, 6.9))
    axs = axs.ravel()
    axs[0].imshow(img, extent=[-10, 10, -10, 10], aspect="auto")
    axs[0].set_title(f"Zhang+24 Fig. 2 (empty {100 * w_all:.1f}%, near Sun {100 * w_near:.1f}%)", fontsize=10)
    for ax, (lab, x, y, h, e_all, e_near) in zip(axs[1:7], res):
        ax.pcolormesh(EDGES, EDGES, np.where(h > 0, h, np.nan).T, cmap=CMAP_SEQ_W, norm=LogNorm(vmin=1, vmax=h.max()), rasterized=True)
        ax.plot(-R0, 0, marker="*", ms=11, mfc=ACCENT, mec=INK, mew=0.6, ls="none")
        ax.plot(0, 0, marker="+", ms=9, mew=1.4, color=INK, ls="none")
        ax.set_title(f"{lab}\nN {int(np.isfinite(x).sum()):,}; empty {100 * e_all:.1f}%, near Sun {100 * e_near:.1f}%", fontsize=10)
    for ax in axs[:7]:
        ax.set_xlim(-10, 10)
        ax.set_ylim(-10, 10)
        ax.set_aspect("equal")
        ax.set_xticks([-10, -5, 0, 5, 10])
        ax.set_yticks([-10, -5, 0, 5, 10])
    k = np.arange(len(res))
    axs[7].plot(k, [100 * r_[4] for r_ in res], "o-", color=INK, label="whole square")
    axs[7].plot(k, [100 * r_[5] for r_ in res], "s-", color=ACCENT, label=r"near the Sun")
    axs[7].axhline(100 * w_all, color=INK, ls="--", lw=1)
    axs[7].axhline(100 * w_near, color=ACCENT, ls="--", lw=1)
    axs[7].set_xticks(k, [r_[0][0] for r_ in res])
    axs[7].set_ylabel("empty 0.4 kpc cells [%]")
    axs[7].set_title("dashed: Zhang+24", fontsize=10)
    axs[7].legend(frameon=False, fontsize=9)
    fig.tight_layout()
    savefig(fig, "test_mira_face_on_map_completeness_vs_zhang2024_step_by_step")


if __name__ == "__main__":
    main()
