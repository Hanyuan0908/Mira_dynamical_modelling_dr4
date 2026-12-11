#!/bin/bash
# (Omega_b today, eta) grid of the adopted bar (Decision (user) 2026-12-11; "go ahead"). Targets: the 1 kpc v_R-v_phi plane and the halo
# R-v_R streams (Dillamore et al. 2025 Figs. 4 and 6).
# Grid: Omega_b today {31, 32.914, 35} x eta {0 (constant bar: grown 2 + steady 4), 0.0015, 0.003}.
# - Slowing bars keep the bar age fixed (t_f 7.072 kpc/(km/s), the eta 0.003 run's), with Omega_i solved.
# - Bar shape and v_c at the adopted fit (--omega changes only today's pattern speed); bar alone.
# - Populations: cold disc + hot disc + halo, 400k each (the engine's defaults).
# - 32.914 with eta 0.003 exists (hunter24_vcfit_slowing.npz). The old hunter24_vcfit_constant.npz (hot + halo only) is not touched:
#   every run here has the tag _grid_omega<Omega>.
# One run at a time, memory gate before each (memory_guard.sh), the whole chain under caffeinate.
cd "$(dirname "$0")"
PY=$HOME/miniforge3/envs/astro312/bin/python
GRID_LOG=$HOME/mira_dr4_runs/solar_neighbourhood_resonance_test_particles/omega_eta_grid.log   # not LOG: memory_guard.sh sets LOG (2026-12-11 slip)
source memory_guard.sh
one() {   # $1 Omega_b today, $2 eta (0 = constant bar)
  wait_for_memory 25
  echo "=== Omega $1 eta $2 start $(date '+%F %T')" >> "$GRID_LOG"
  if [ "$2" = "0" ]; then
    "$PY" -W ignore solar_neighbourhood_resonances_test_particles.py --run --model hunter24_vcfit --history constant --omega "$1" \
      --tag "_grid_omega$1" 2>&1 | grep -v "orbit/s\]\|orbits complete\|^Agama" >> "$GRID_LOG"
  else
    "$PY" -W ignore solar_neighbourhood_resonances_test_particles.py --run --model hunter24_vcfit --history slowing --eta "$2" --age-t 7.072 \
      --omega "$1" --tag "_grid_omega$1" 2>&1 | grep -v "orbit/s\]\|orbits complete\|^Agama" >> "$GRID_LOG"
  fi
  echo "=== Omega $1 eta $2 end $(date '+%F %T') exit ${PIPESTATUS[0]}" >> "$GRID_LOG"
}
# most informative first: Omega_b at fixed eta 0.003, then eta at the adopted Omega_b, then the corners
one 35 0.003
one 31 0.003
one 32.914 0
one 32.914 0.0015
one 31 0
one 31 0.0015
one 35 0
one 35 0.0015
echo "ALL DONE $(date '+%F %T')" >> "$GRID_LOG"
