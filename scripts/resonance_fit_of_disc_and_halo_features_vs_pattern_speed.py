"""How well the bar's steady trapping regions sit on Gaia DR4's v_R excess, separately for the disc (L_z/R0 >= 100) and the halo
(L_z/R0 < 100) parts of the plane, at the three pattern speeds of the paper's resonance figure (Omega_b 31 / 33.0 / 35; S_Vc = 1
posterior bar). For the paper's Sect. 5.2 (user, 2026-12-17: "our pattern speed is compatible to most of the resonance structure we
seen in the solar neighbourhood, except for Beret ... The disk resonance features at high Lz would fit slightly better at a higher
pattern speed, however, that will make the halo resonance fit worse").

Why: the figure's feature shares (plot_paper_bar_trapping_regions_three_pattern_speeds_on_dr4.py, BOX of
compare_trapping_regions_adopted_vs_dillamore2025_configuration.py) only measure how much of a feature box lies INSIDE a region
(coverage). They do not penalise a region that extends over empty parts of the plane, and they do not score the Horn or the outer
disc arc. Here, per Omega_b, on the same excess map (Dillamore+25 style, excess_dillamore2025_style) and the same region files:
  precision  share of a region's pixels (within the part of the plane) where DR4 shows a significant excess (> 0);
  coverage   share of DR4's excess (sum over pixels, within the part) inside the union of the CR, OLR and 1:1 regions;
  F1         2 P C / (P + C) of the union.
Also the excess-weighted mean L_z/R0 of DR4's disc excess in each region's v_R range, against the region's own mean.
Usage: python resonance_fit_of_disc_and_halo_features_vs_pattern_speed.py
Output: results/resonance_fit_of_disc_and_halo_features_vs_pattern_speed.{json,txt}
"""
import json

import numpy as np

import dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models as D
import plot_paper_dillamore_style_resonances_dr4_vs_best_model as F
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
from plot_paper_bar_trapping_regions_three_pattern_speeds_on_dr4 import FILES
from common import RESULTS_DIR

OUT = RESULTS_DIR / "resonance_fit_of_disc_and_halo_features_vs_pattern_speed"
LZ_SPLIT = 100.0


def main():
    C = np.load(P.CACHE)
    ex, _ = F.excess_dillamore2025_style(C["dill_n"].astype(float))
    xc, yc = 0.5 * (D.VB[0][1:] + D.VB[0][:-1]), 0.5 * (D.VB[1][1:] + D.VB[1][:-1])
    parts = {"disc (L_z/R0 >= 100)": (yc >= LZ_SPLIT)[None, :] * np.ones_like(ex, bool),
             "halo (L_z/R0 < 100)": (yc < LZ_SPLIT)[None, :] * np.ones_like(ex, bool)}
    pos = ex > 0
    out, L = {}, [f"excess map {ex.shape}, {int(pos.sum())} significant pixels; L_z split at {LZ_SPLIT}"]
    for om, fn in FILES.items():
        S = np.load(RESULTS_DIR / fn)
        iv = np.clip(np.searchsorted(S["vR"], xc), 0, len(S["vR"]) - 1)
        ip = np.clip(np.searchsorted(S["vphi"], yc), 0, len(S["vphi"]) - 1)
        reg = {r: S[k][np.ix_(iv, ip)].astype(bool) for r, k in (("CR", "CR"), ("OLR", "OLR"), ("1:1", "1to1"))}
        union = reg["CR"] | reg["OLR"] | reg["1:1"]
        o = {}
        for pn, pm in parts.items():
            d = {}
            for r, m in list(reg.items()) + [("union", union)]:
                mm = m & pm
                d[f"precision {r}"] = float(pos[mm].mean()) if mm.any() else np.nan
                d[f"area {r} [px]"] = int(mm.sum())
            cov = float(ex[union & pm].sum() / ex[pm].sum())
            p = d["precision union"]
            d["coverage union"] = cov
            d["F1 union"] = 2 * p * cov / (p + cov)
            o[pn] = d
        # region mean L_z/R0 vs DR4's excess-weighted mean L_z/R0 over the same v_R range (disc part, upper pockets v_R 0-150)
        sel = ((xc >= 0) & (xc <= 150))[:, None] & (yc > LZ_SPLIT)[None, :]
        Y = np.broadcast_to(yc[None, :], ex.shape)
        for r in ("CR", "OLR"):
            m = reg[r] & sel
            o[f"{r} upper: region mean L_z/R0"] = float(Y[m].mean())
            o[f"{r} upper: DR4 excess-weighted mean L_z/R0 inside the region"] = float((Y * ex)[m].sum() / ex[m].sum())
        out[om] = o
        L.append(f"\nOmega_b {om}:")
        for pn in parts:
            d = o[pn]
            L.append(f"  {pn}: precision CR {d['precision CR']:.2f} ({d['area CR [px]']} px), OLR {d['precision OLR']:.2f} "
                     f"({d['area OLR [px]']} px), 1:1 {d['precision 1:1']:.2f} ({d['area 1:1 [px]']} px), union {d['precision union']:.2f}; "
                     f"coverage {d['coverage union']:.2f}; F1 {d['F1 union']:.2f}")
        for r in ("CR", "OLR"):
            L.append(f"  {r} upper pocket (v_R 0-150): region mean L_z/R0 {o[f'{r} upper: region mean L_z/R0']:.1f}; DR4 excess-weighted "
                     f"mean inside it {o[f'{r} upper: DR4 excess-weighted mean L_z/R0 inside the region']:.1f}")
    json.dump(out, open(OUT.with_suffix(".json"), "w"), indent=1)
    txt = "\n".join(L)
    OUT.with_suffix(".txt").write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
