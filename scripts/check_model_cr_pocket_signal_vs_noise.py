"""Why does the model's corotation (Iphicles) signature in the Dillamore-style v_R-v_phi panel look far smaller than the CR trapping region?
Signal vs shot noise in the lower CR pocket (user, 2026-12-12: "Why the CR resonance signature in the model is far smaller than the contour?").

Region: the steady-bar CR trapping region (resonance_separatrices_adopted_model.py) at v_R < 0 and L_z/R0 < 150, on the 10 km/s grid.
Compared, DR4 and the model of the combined figure (bar eta 0.003 + spiral #69; cache of plot_paper_disc_and_halo_resonances_bar_plus_spiral):
inward-excess pixels, density-weighted signed asymmetry A (0.8-px smoothed), significant pixels (p < 0.01), pixels drawn, effective stars per
pixel pair (DR4: counts; model: W^2 / W2), and the significance the model's fractional excess would have with DR4's star numbers.
Run: python check_model_cr_pocket_signal_vs_noise.py -> results/model_cr_pocket_signal_vs_noise.json
"""
import json

import numpy as np
from scipy.ndimage import gaussian_filter

import dillamore_fig4_full_plane_gaia_dr4_vs_bar_and_spiral_models as D
import plot_paper_dillamore_style_resonances_dr4_vs_best_model as F
from common import DATA_DIR, RESULTS_DIR

RUN = "hunter24_vcfit_slowing_spiral69_m2"


def main():
    Z = dict(np.load(DATA_DIR / f"paper_disc_halo_resonances_cache_{RUN}.npz"))
    S = np.load(F.SEPS)
    xc, yc = 0.5 * (D.VB[0][1:] + D.VB[0][:-1]), 0.5 * (D.VB[1][1:] + D.VB[1][:-1])
    iv = np.clip(np.searchsorted(S["vR"], xc), 0, len(S["vR"]) - 1)
    ip = np.clip(np.searchsorted(S["vphi"], yc), 0, len(S["vphi"]) - 1)
    reg = S["CR"][np.ix_(iv, ip)] & (xc < 0)[:, None] & (yc < 150)[None, :]
    out = dict(run=RUN, region_pixels=int(reg.sum()))
    dn = Z["dr4_n4"] + Z["dr4_n4"][::-1]
    for lab, n, v in (("DR4", Z["dr4_n4"], None), ("model", Z["mod_n4"], Z["mod_v4"])):
        d = D.maps_from(n, v)
        s = gaussian_filter(n, 0.8)
        ex, tot = s - s[::-1], s + s[::-1]
        A = np.where(tot > 0, ex / tot, np.nan)
        neff = dn if v is None else (n + n[::-1]) ** 2 / np.where(v + v[::-1] > 0, v + v[::-1], np.nan)
        o = dict(inward_pixels=int((ex[reg] > 0).sum()), A_weighted=float(np.nansum((A * tot)[reg]) / np.nansum(tot[reg])),
                 significant=int((d["p"][reg] < 0.01).sum()), drawn=int((F.excess(n, v)[reg] > 0).sum()),
                 median_effective_stars_per_pixel_pair=float(np.nanmedian(neff[reg])))
        if v is not None:
            V = v + v[::-1]
            zsc = (n - n[::-1]) / np.sqrt(np.where(V > 0, V, np.nan))
            zs = zsc * np.sqrt(np.where(neff > 0, dn / neff, np.nan))
            o.update(median_z=float(np.nanmedian(zsc[reg])), significant_with_dr4_star_numbers=int((zs[reg] > 2.33).sum()))
        out[lab] = o
        print(lab, o)
    json.dump(out, open(RESULTS_DIR / "model_cr_pocket_signal_vs_noise.json", "w"), indent=1)


if __name__ == "__main__":
    main()
