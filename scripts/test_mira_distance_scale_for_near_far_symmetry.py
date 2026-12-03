"""Which distance scale makes the Mira v_R butterfly near/far symmetric? LMC-relation distances (Sanders 2023 LMC O-rich W_KJK) times
a factor 0.88-1.00, separately for log P < 2.45 and >= 2.45, at R0 8.122 and 8.275 kpc (v_sun,y scaled with R0: Sgr A* proper motion fixed).
Final catalogue (data/gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv, Galactic 6D sample); v_R m = 2 at R 1-4 kpc,
|z| < 1 kpc, near (x < 0) / far (x > 0) (test_dr4_mira_vR_quadrupole_vs_osarg.m2). Prints near/far amplitudes and ratios.
Run: python scripts/test_mira_distance_scale_for_near_far_symmetry.py
"""
import numpy as np, pandas as pd, agama
from common import DATA_DIR, Z_SUN_KPC, V_SUN_KMS
from observe import K_PM
from test_dr4_mira_vR_quadrupole_vs_osarg import m2
f = pd.read_csv(DATA_DIR / "gaia_dr4_mira_final_catalogue_v2_6d_sanders2023_mw_relation.csv", low_memory=False)
s = f[f["in_galactic_6d_sample"]].copy()
lp = s["logp"].to_numpy()
M_lmc = np.where(lp <= 2.6, -7.53 - 4.05 * (lp - 2.3), -7.53 - 1.215 - 6.99 * (lp - 2.6))
d_lmc = 10 ** ((s["W_KJK"].to_numpy() - M_lmc) / 5 - 2)
def nf(d, R0, msk):
    vs = (V_SUN_KMS[0], V_SUN_KMS[1] * R0 / 8.122, V_SUN_KMS[2])
    x, y, z, vx, vy, vz = agama.getGalactocentricFromGalactic(np.radians(s["l"].to_numpy()), np.radians(s["b"].to_numpy()), d,
        s["pml"].to_numpy() * K_PM, s["pmb"].to_numpy() * K_PM, s["v0"].to_numpy(), galcen_distance=R0, z_sun=Z_SUN_KPC, galcen_v_sun=vs)
    g = pd.DataFrame({"x": x, "y": y, "z": z, "vx": vx, "vy": vy})[msk]
    qn, qf = m2(g[g["x"] < 0], 1, 4, nboot=60), m2(g[g["x"] > 0], 1, 4, nboot=60)
    return qn, qf
for lab, msk in [("log P < 2.45", lp < 2.45), ("log P >= 2.45", lp >= 2.45)]:
    for R0 in [8.122, 8.275]:
        cells = []
        for fac in [0.88, 0.90, 0.92, 0.94, 0.96, 0.98, 1.00]:
            qn, qf = nf(d_lmc * fac, R0, msk)
            cells.append(f"x{fac:.2f}: {qn['amp']:.1f}/{qf['amp']:.1f} ({qf['amp'] / qn['amp']:.2f})")
        print(f"{lab}, LMC-relation distances x factor, R0 {R0} (Sgr A*-consistent v_sun): near/far (ratio): " + "; ".join(cells))
