#!/bin/bash
# Exact reproduction of the Dillamore et al. (2025) simulation (user, 2026-12-13): published Hunter+24 bar, Omega_b 32.5 at the fiducial
# time t_f 7.2 kpc/(km/s), Sun 30 deg from the bar, grown 0-2, decelerating 2-3, then eta 0.003 from Omega_i 60 (the module's recipe =
# theirs); their DF = our hot disc (Exponential Jphi0 500, Jr0 800, Jz0 200) + halo (DoublePowerLaw J0 500, 1 / 4, hr 0.2, hz 2.5),
# equal numbers (= equal mass); no cold disc. 600k + 600k. Memory gate, caffeinate.
cd "$(dirname "$0")"
PY=$HOME/miniforge3/envs/astro312/bin/python
RUN_LOG=$HOME/mira_dr4_runs/solar_neighbourhood_resonance_test_particles/dillamore2025_reproduction.log
source memory_guard.sh
wait_for_memory 25
echo "=== Dillamore 2025 reproduction start $(date '+%F %T')" >> "$RUN_LOG"
"$PY" -W ignore solar_neighbourhood_resonances_test_particles.py --run --model dillamore2025 --history slowing --n-cold 0 --n-hot 600000 \
  --tag _reproduction 2>&1 | grep -v "orbit/s\]\|orbits complete\|^Agama" >> "$RUN_LOG"
echo "=== end $(date '+%F %T') exit ${PIPESTATUS[0]}" >> "$RUN_LOG"
