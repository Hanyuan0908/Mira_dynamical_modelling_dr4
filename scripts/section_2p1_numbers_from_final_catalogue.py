"""Numbers for the paper's Sect. 2.1 (Mira selection) from the final catalogue (user, 2026-12-17: "can you update section 2.1 with our new
selection?"). Input: data/gaia_dr4_mira_candidate_catalogue_final.csv and the builder's summary (counts before the YSO cut).
Reported: the selection by values_source; the YSO cut; 2MASS J and Ks; SM23 O / C / none among them; the DR4 RP chemistry of the
O-rich set; the period used for the distance of the O-rich set; the fractional distance errors of the Galactic 6D sample (all, P < 200 d,
P > 500 d), as in the paper text.
Usage: python section_2p1_numbers_from_final_catalogue.py
Output: results/section_2p1_numbers_from_final_catalogue.txt
"""
import numpy as np
import pandas as pd

from common import ROOT, DATA_DIR

OUT = ROOT / "results" / "section_2p1_numbers_from_final_catalogue.txt"


def main():
    L = [l for l in (ROOT / "results/gaia_dr4_mira_candidate_catalogue_final_summary.txt").read_text().splitlines()
         if l.startswith(("merged sample", "YSO cut", "  DR", "DR4 values pass", "DR3 values pass", "  DR3-passing stars by"))]
    c = pd.read_csv(DATA_DIR / "gaia_dr4_mira_candidate_catalogue_final.csv", low_memory=False, dtype={"source_id": "Int64", "dr3_source_id": "Int64"},
                    usecols=["source_id", "dr3_source_id", "values_source", "in_dr4_lpv_catalogue", "j_m", "ks_m", "chem_sm23", "chemical_type",
                             "period_distance_source", "period_distance", "d_kpc", "e_d_kpc", "in_galactic_6d_sample"])
    L.append(f"catalogue rows (after the YSO cut): {len(c):,}; values_source " + ", ".join(f"{k} {v:,}" for k, v in c.values_source.value_counts().items()))
    tm = np.isfinite(c.j_m) & np.isfinite(c.ks_m)
    L.append(f"with 2MASS J and Ks: {int(tm.sum()):,}")
    sm = c.chem_sm23.fillna("")
    t = c[tm]
    L.append(f"  SM23 among them: O {int(sm[tm].eq('O').sum()):,}, C {int(sm[tm].eq('C').sum()):,}, no class {int(sm[tm].eq('').sum()):,}")
    o = c[tm & sm.eq("O")]
    in4 = o.in_dr4_lpv_catalogue.astype(str).str.lower().eq("true")
    ct = o.chemical_type.fillna("").astype(str).str.strip()[in4]
    L.append(f"  O-rich: {len(o):,}; in the DR4 LPV catalogue {int(in4.sum()):,} (not: {int((~in4).sum()):,}); DR4 RP chemistry O {100 * ct.eq('O').mean():.1f}% "
             f"({int(ct.eq('O').sum()):,}), C {int(ct.eq('C').sum()):,} ({100 * ct.eq('C').mean():.1f}%), unclassified {100 * ct.eq('').mean():.1f}%")
    L.append("  O-rich by values_source: " + ", ".join(f"{k} {v:,}" for k, v in o.values_source.value_counts().items()))
    L.append("  O-rich, period for the distance: " + ", ".join(f"{k} {v:,}" for k, v in o.period_distance_source.value_counts().items()))
    g = c[c.in_galactic_6d_sample.astype(str).str.lower().eq("true")]
    fe = g.e_d_kpc / g.d_kpc
    L.append(f"Galactic 6D sample {len(g):,}: median fractional distance error {100 * fe.median():.1f}%; P < 200 d {100 * fe[g.period_distance < 200].median():.1f}%; "
             f"P > 500 d {100 * fe[g.period_distance > 500].median():.1f}%")
    txt = "\n".join(L)
    OUT.write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
