"""Main-body cut of the x1 apocentre distribution (user, 2026-12-06: "many orbits show a bimodal distribution in r_apo; a bar
should not form with two bimodal radii -- neglect the second peak; remove all the stars in the second peak if there is a
discontinuity").

Rule (fixed before applying it to the design): histogram R_apo of the x1 orbits in 0.1 kpc bins on 0-7 kpc. Going outward
from the main peak (the fullest bin), a DISCONTINUITY is the first run of >= gap_bins consecutive bins with <= gap_max orbits
each, provided >= min_second orbits lie beyond it (a second group, not a thinning tail). If found, every x1 orbit with R_apo
at or beyond the start of the gap is removed; otherwise nothing is removed. Default (2, 2, 10); variants for sensitivity.
"""
import numpy as np

BIN = 0.1
DEFAULT = dict(gap_bins=2, gap_max=2, min_second=10)


def main_body_cut(R_apo, gap_bins=2, gap_max=2, min_second=10, rmax=7.0):
    """Return (R_cut or np.inf, n_removed): the start of the first discontinuity beyond the main peak."""
    e = np.round(np.arange(0.0, rmax + 1e-9, BIN), 3)
    h, _ = np.histogram(R_apo, bins=e)
    j = int(np.argmax(h))
    run = 0
    for k in range(j + 1, len(h)):
        if h[k] <= gap_max:
            run += 1
            if run >= gap_bins:
                start = k - run + 1
                if np.sum(h[k + 1:]) >= min_second:
                    return float(e[start]), int(np.sum(R_apo >= e[start]))
        else:
            run = 0
    return np.inf, 0
