"""Where does the offset between the simulated low-L_z stream peaks and the exact resonant tracks come from? (user, 2026-12-09: "But where
is this offset coming from and how do you calibrate it? Aren't we seeing that the pattern is different in the simulation and the
observation, which implies the model is wrong? Why do we need to introduce this offset?")

Uses existing test-particle runs (solar_neighbourhood_resonances_test_particles.py) and the same peak finder as the data
(plot_solar_neighbourhood_resonances_data_vs_test_particles.stream_peaks). Offsets = peak - exact planar resonant track (L_z = 250, the
run's own azimuthally averaged potential and Omega_b; resonance_check_stream_peaks_gaia_dr4.track). Subsets:
  all            0 < L_z < 500, |phi - phi_sun| < 15 deg, |z| < 2 kpc (the data cuts);
  L_z 200-300    only L_z near the track's 250 (tests the L_z mixing);
  |z| < 0.5      near-planar positions (tests the vertical action);
  per bar history: Hunter+24 constant vs slowing at the same Omega_b 32.94 (tests the deceleration).
Usage: python diagnose_stream_peak_offset_origin.py -> results/diagnose_stream_peak_offset_origin.txt
"""
import numpy as np
import agama

import resonance_check_stream_peaks_gaia_dr4 as sp
import solar_neighbourhood_resonances_test_particles as tp
import plot_solar_neighbourhood_resonances_data_vs_test_particles as P
from common import RESULTS_DIR

agama.setUnits(mass=1, length=1, velocity=1)
lines = []
for k, h in (("hunter24", "slowing"), ("hunter24", "constant"), ("hunter24_vcfit", "slowing")):
    sim = np.load(tp.OUT / f"{k}_{h}.npz")
    rw = sim["rows"]
    Lz = rw[:, 0] * rw[:, 4]
    base = (sim["pop"] >= 1) & (Lz > 0) & (Lz < 500) & (np.abs(rw[:, 1]) < 15) & (np.abs(rw[:, 2]) < 2)
    pot = tp.axi_potential(k)
    af = agama.ActionFinder(pot)
    Om = tp.fit(k)["Omega"]
    Rc = 0.5 * (sp.R_EDGES[1:] + sp.R_EDGES[:-1])
    tr = {key: sp.track(pot, af, tp.R0, Om, r, Rc) for key, r in (("iphicles", 0.0), ("beret", 0.5))}
    for lab, m in (("all", base), ("L_z 200-300", base & (Lz > 200) & (Lz < 300)), ("|z| < 0.5", base & (np.abs(rw[:, 2]) < 0.5))):
        q = P.stream_peaks(rw[m, 0], rw[m, 3], pid=sim["pid"][m], nboot=30)
        oi = np.array(q["iphicles"]) - tr["iphicles"]
        ob = np.array(q["beret"]) - tr["beret"]
        line = (f"{k} {h} (Omega_b {Om:.2f}), {lab:12s} ({m.sum():,} samples): offset CR stream {np.round(oi, 0).tolist()} "
                f"(mean R<=8.5 {np.nanmean(oi[Rc <= 8.5]):+.1f}); OLR stream {np.round(ob, 0).tolist()} (mean {np.nanmean(ob):+.1f}) km/s")
        print(line, flush=True)
        lines.append(line)
open(RESULTS_DIR / "diagnose_stream_peak_offset_origin.txt", "w").write("\n".join(lines) + "\n")
