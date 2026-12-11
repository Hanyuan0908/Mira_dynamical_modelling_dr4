#!/bin/bash
# Small-deceleration row of the (Omega_b, eta) grid (user, 2026-12-11: "The small deceleration rate worth maybe one quick examination"):
# eta 0.0005 at Omega_b today {31, 32.914, 35}, same set-up as run_omega_eta_grid_adopted_bar.sh (bar age fixed t_f 7.072, Omega_i
# solved, bar shape and v_c at the adopted fit, bar alone, cold + hot disc + halo 400k each). One run at a time, memory gate, caffeinate.
cd "$(dirname "$0")"
PY=$HOME/miniforge3/envs/astro312/bin/python
GRID_LOG=$HOME/mira_dr4_runs/solar_neighbourhood_resonance_test_particles/omega_eta_grid_small_eta.log   # not LOG: memory_guard.sh sets LOG
source memory_guard.sh
for om in 32.914 35 31; do
  wait_for_memory 25
  echo "=== Omega $om eta 0.0005 start $(date '+%F %T')" >> "$GRID_LOG"
  "$PY" -W ignore solar_neighbourhood_resonances_test_particles.py --run --model hunter24_vcfit --history slowing --eta 0.0005 --age-t 7.072 \
    --omega "$om" --tag "_grid_omega$om" 2>&1 | grep -v "orbit/s\]\|orbits complete\|^Agama" >> "$GRID_LOG"
  echo "=== Omega $om eta 0.0005 end $(date '+%F %T') exit ${PIPESTATUS[0]}" >> "$GRID_LOG"
done
echo "ALL DONE $(date '+%F %T')" >> "$GRID_LOG"
