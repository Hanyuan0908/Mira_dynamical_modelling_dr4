"""Which spiral mode makes the inward Sirius/Horn in each qualitative solution of the spiral search? (user, 2026-12-10: "there are two
that have higher pattern speed but agree to the negative v_R signal of Sirius well. We shouldn't require the signal strength to match
exactly ... I would call it good as long as it qualitatively agrees")

Qualitative solutions: A_Sirius/Horn (v_phi 240-265, sigma_R 40) < -0.1 in spiral_arm_parameter_search_with_adopted_bar.py (11 of 642).
Each is re-evaluated with the SAME code (SS.evaluate: adopted bar, slowing; backward integration) twice: m = 2 mode only (m = 3
contrast set to 0) and m = 3 mode only (m = 2 contrast 0). The full model's numbers are from the search.
Usage: python spiral_arm_search_mode_ablation.py -> results/spiral_arm_search_mode_ablation.{json,txt}
"""
import json

import numpy as np
import pandas as pd

import spiral_arm_parameter_search_with_adopted_bar as SS
import spiral_arms_with_final_bar_local_and_disc_vR as S
from common import RESULTS_DIR

THR = -0.1


def main():
    d = pd.read_csv(SS.OUT / "evals.csv")
    d = d[d.valid.astype(str) == "True"].copy()
    for c in d.columns:
        if c not in ("name", "kind", "spirals", "reason", "valid"):
            d[c] = pd.to_numeric(d[c], errors="coerce")
    sol = d[d.A_sirius_horn_40 < THR].sort_values("A_sirius_horn_40")
    ctx = SS.setup()
    vp = S.VP_G
    win = (vp > 225) & (vp < 280)
    out, lines = [], []
    for _, r in sol.iterrows():
        th = np.array([r[c] for c in SS.NAMES], float)
        rec = dict(idx=int(r.idx), theta=th.tolist(), full=dict(A_sirius_horn_40=float(r.A_sirius_horn_40), A_hercules_40=float(r.A_hercules_40)))
        for lab, zero in (("m2_only", 5), ("m3_only", 1)):
            t2 = th.copy()
            t2[zero] = 0.0
            row, arr = SS.evaluate(t2, ctx)
            if not row["valid"]:
                rec[lab] = dict(valid=False, reason=row["reason"])
                continue
            A = arr["prof_40"]
            rec[lab] = dict(valid=True, A_sirius_horn_40=row["A_sirius_horn_40"], A_sirius_horn_25=row["A_sirius_horn_25"],
                            A_hercules_40=row["A_hercules_40"], r_local_40=row["r_local_40"], trough=float(vp[win][np.nanargmin(A[win])]),
                            profile_40=A.tolist())
        out.append(rec)
        f = lambda k: (f"{rec[k]['A_sirius_horn_40']:+.3f} (trough {rec[k]['trough']:.0f})" if rec[k].get("valid") else "invalid")
        line = (f"#{rec['idx']}: full {rec['full']['A_sirius_horn_40']:+.3f} | m=2 only (Om {th[0]:.1f}, c {th[1]:.2f}, phase {th[2]:.0f}, pitch "
                f"{th[3]:.0f}): {f('m2_only')} | m=3 only (Om {th[4]:.1f}, c {th[5]:.2f}, phase {th[6]:.0f}, pitch {th[7]:.0f}): {f('m3_only')}")
        lines.append(line)
        print(line, flush=True)
    json.dump(out, open(RESULTS_DIR / "spiral_arm_search_mode_ablation.json", "w"), indent=1, default=float)
    with open(RESULTS_DIR / "spiral_arm_search_mode_ablation.txt", "w") as fo:
        fo.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
