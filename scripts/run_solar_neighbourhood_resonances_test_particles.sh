#!/bin/bash
# Forward test particles + backward integration at the Sun for the two final bar fits, slowing and constant bar
# (solar_neighbourhood_resonances_test_particles.py; 2026-12-09). One run at a time; ~50 min each.
cd "$(dirname "$0")"
PY=$HOME/miniforge3/envs/astro312/bin/python
LOG=$HOME/mira_dr4_runs/solar_neighbourhood_resonance_test_particles/chain.log
mkdir -p "$(dirname "$LOG")"
for job in "hunter24 slowing" "sormani22 slowing" "hunter24 constant" "sormani22 constant"; do
  set -- $job
  echo "=== $1 $2 start $(date '+%F %T')" >> "$LOG"
  "$PY" -W ignore solar_neighbourhood_resonances_test_particles.py --run --backward --model "$1" --history "$2" 2>&1 | grep -v "orbit/s\]\|orbits complete\|^Agama\|^Creating\|^Initializing\|^Computing" >> "$LOG"
  echo "=== $1 $2 exit ${PIPESTATUS[0]} $(date '+%F %T')" >> "$LOG"
done
echo "ALL DONE $(date '+%F %T')" >> "$LOG"
