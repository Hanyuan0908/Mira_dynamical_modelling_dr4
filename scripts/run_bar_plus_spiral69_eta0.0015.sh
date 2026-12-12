#!/bin/bash
# Forward test particles: adopted bar at Omega_b today 32.914 decelerating at eta 0.0015 (Decision (user) 2026-12-12; bar age fixed,
# t_f 7.072, Omega_i solved, as the (Omega_b, eta) grid) + the rigid slow m = 2 spiral of search solution #69 (user, 2026-12-12:
# "we have a version that has the slow-spiral in ... That can explain more structure"; AskUserQuestion: new run at eta 0.0015, spiral #69).
# Cold + hot disc + halo 400k each. Memory gate, caffeinate. ~41 min.
cd "$(dirname "$0")"
PY=$HOME/miniforge3/envs/astro312/bin/python
RUN_LOG=$HOME/mira_dr4_runs/solar_neighbourhood_resonance_test_particles/bar_plus_spiral69_eta0.0015.log   # not LOG: memory_guard.sh sets LOG
source memory_guard.sh
wait_for_memory 25
echo "=== bar eta 0.0015 Omega 32.914 + spiral #69 start $(date '+%F %T')" >> "$RUN_LOG"
"$PY" -W ignore solar_neighbourhood_resonances_test_particles.py --run --model hunter24_vcfit --history slowing --eta 0.0015 --age-t 7.072 \
  --omega 32.914 --spiral 2,10.126,0.144,12.069,14.085 --tag _grid_omega32.914_spiral69_m2 2>&1 | grep -v "orbit/s\]\|orbits complete\|^Agama" >> "$RUN_LOG"
echo "=== end $(date '+%F %T') exit ${PIPESTATUS[0]}" >> "$RUN_LOG"
