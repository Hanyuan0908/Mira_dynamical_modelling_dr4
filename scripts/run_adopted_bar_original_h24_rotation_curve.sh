#!/bin/bash
# The adopted bar (Omega_b 32.914, phi_b 24.05, S_L 1.173, S_A 1.066) with the ORIGINAL Hunter+24 rotation curve (v_c x 1), eta 0.003 from
# Omega_i 60 (t_f 7.072): bar alone, then bar + slow spiral #69 (user, 2026-12-13: "make a resonance plot with the original Hunter+24
# rotation curve and we see"). Cold + hot disc + halo 400k each. One run at a time, memory gate, caffeinate.
cd "$(dirname "$0")"
PY=$HOME/miniforge3/envs/astro312/bin/python
RUN_LOG=$HOME/mira_dr4_runs/solar_neighbourhood_resonance_test_particles/adopted_bar_original_h24_rotation_curve.log
source memory_guard.sh
wait_for_memory 25
echo "=== bar alone, vc x 1, start $(date '+%F %T')" >> "$RUN_LOG"
"$PY" -W ignore solar_neighbourhood_resonances_test_particles.py --run --model hunter24_vcfit_vc1 --history slowing 2>&1 \
  | grep -v "orbit/s\]\|orbits complete\|^Agama" >> "$RUN_LOG"
echo "=== end $(date '+%F %T') exit ${PIPESTATUS[0]}" >> "$RUN_LOG"
wait_for_memory 25
echo "=== bar + spiral #69, vc x 1, start $(date '+%F %T')" >> "$RUN_LOG"
"$PY" -W ignore solar_neighbourhood_resonances_test_particles.py --run --model hunter24_vcfit_vc1 --history slowing \
  --spiral 2,10.126,0.144,12.069,14.085 --tag _spiral69_m2 2>&1 | grep -v "orbit/s\]\|orbits complete\|^Agama" >> "$RUN_LOG"
echo "=== end $(date '+%F %T') exit ${PIPESTATUS[0]}" >> "$RUN_LOG"
echo "ALL DONE $(date '+%F %T')" >> "$RUN_LOG"
