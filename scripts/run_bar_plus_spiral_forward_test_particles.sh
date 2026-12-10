#!/bin/bash
# Forward test particles, adopted bar (slowing) + rigid m = 2 spiral of search solutions #69 and #254 (m = 3 off; user, 2026-12-10).
# Starts after the focused m = 2 search (PID 85945) finishes. Snapshots in three short windows of equal bar-spiral orientation.
cd "$(dirname "$0")"
PY=$HOME/miniforge3/envs/astro312/bin/python
LOG=$HOME/mira_dr4_runs/solar_neighbourhood_resonance_test_particles/bar_plus_spiral_runs.log
while kill -0 85945 2>/dev/null; do sleep 60; done
echo "=== #69 start $(date '+%F %T')" >> "$LOG"
"$PY" -W ignore solar_neighbourhood_resonances_test_particles.py --run --model hunter24_vcfit --history slowing --n-cold 400000 --n-hot 400000 --spiral 2,10.126,0.144,12.069,14.085 --tag _spiral69_m2 2>&1 | grep -v "orbit/s\]\|orbits complete\|^Agama" >> "$LOG"
echo "=== #254 start $(date '+%F %T')" >> "$LOG"
"$PY" -W ignore solar_neighbourhood_resonances_test_particles.py --run --model hunter24_vcfit --history slowing --n-cold 400000 --n-hot 400000 --spiral 2,10.570,0.209,2.448,16.403 --tag _spiral254_m2 2>&1 | grep -v "orbit/s\]\|orbits complete\|^Agama" >> "$LOG"
echo "ALL DONE $(date '+%F %T')" >> "$LOG"
