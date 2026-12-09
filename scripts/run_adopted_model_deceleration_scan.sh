#!/bin/bash
# Adopted model (Hunter+24, v_c x 1.026, Omega_b 32.91), hot disc + halo only, different bar deceleration at a fixed bar age
# (t_f = 7.072 kpc/(km/s), the eta = 0.003 run's); eta = 0.003 exists already (hunter24_vcfit_slowing.npz). 2026-12-09.
cd "$(dirname "$0")"
PY=$HOME/miniforge3/envs/astro312/bin/python
LOG=$HOME/mira_dr4_runs/solar_neighbourhood_resonance_test_particles/deceleration_scan.log
echo "=== constant start $(date '+%F %T')" >> "$LOG"
"$PY" -W ignore solar_neighbourhood_resonances_test_particles.py --run --model hunter24_vcfit --history constant --n-cold 0 --n-hot 400000 2>&1 | grep -v "orbit/s\]\|orbits complete\|^Agama" >> "$LOG"
for eta in 0.001 0.002; do
  echo "=== eta $eta start $(date '+%F %T')" >> "$LOG"
  "$PY" -W ignore solar_neighbourhood_resonances_test_particles.py --run --model hunter24_vcfit --history slowing --eta $eta --age-t 7.072 --n-cold 0 --n-hot 400000 2>&1 | grep -v "orbit/s\]\|orbits complete\|^Agama" >> "$LOG"
done
echo "ALL DONE $(date '+%F %T')" >> "$LOG"
