#!/bin/bash
# The other Fourier grids on the DR4 Mira 832-point libraries (user, 2026-12-04): re-score (sfratio, K = 10) each grid of
# compare_grid_strategies.py not yet scored, fit its emulator, then the posteriors at each grid's own T1 (T1 already
# measured for all grids by chi2_jitter_per_grid.py, T1_refined.log), corner plots and a 1-subset convergence check.
# Skipped: _r0.3_z2 (0.3 kpc, |z| 0-1, 1-2), identical to the default grid here (N_data 680 and chi2 1015.3 in both:
# the default grid's |z| 2-3 layer has no usable block).
set -u
cd "$(dirname "$0")"
source ./memory_guard.sh      # wait_for_memory: no workers start below 35% free memory (user, 2026-12-04: memory guard)
PY=${PYTHON:-$HOME/miniforge3/envs/astro312/bin/python}
export MIRA_DR4_RUNS=${MIRA_DR4_RUNS:-$HOME/mira_dr4_runs}
RUN=gaia_dr4_mira_lmcw0686_sormani22; CASE=dr4_mira_lmcw_s22; RS_WORKERS=${RS_WORKERS:-6}
B=fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024
LOGS=$MIRA_DR4_RUNS/$RUN/logs
# ring_width z_max layer_width scheme(none = linear rings)
# GRID_SPECS overrides the list (2026-12-04: the first pass lost the five linear grids to an empty-array bug under set -u,
# fixed with ${SCHARG[@]+...}; the second pass runs only those five).
# 2026-12-04: the first pass died at its posterior step (line 38 "syntax error"), because this file was edited while
# bash was executing it; its three named-scheme grids were re-scored and merged. NEVER edit this file while it runs.
SPECS=${GRID_SPECS:-"0.5,2,1,none 0.5,2,2,none 1.0,2,2,none 0.5,3,3,none 0.3,2,2,none 0.3,2,2,geo32 0.3,2,2,ilr01 0.3,2,1,geo20"}
for spec in $SPECS; do
  spec=${spec//,/ }
  set -- $spec; RW=$1; ZM=$2; LW=$3; SCH=$4
  SCHARG=(); [ "$SCH" != none ] && SCHARG=(--ring-scheme "$SCH")
  TAG=$("$PY" -c "import test1_nbody_qmc_focused_fourier_stars as fs; print(fs.set_grid($RW, $ZM, $LW, None if '$SCH' == 'none' else '$SCH'))")
  echo "=== grid $TAG (rings $RW, |z| < $ZM, layers $LW, scheme $SCH): $(date '+%T') ==="
  pids=""; w=0
  wait_for_memory 35
  while [ "$w" -lt "$RS_WORKERS" ]; do
    OMP_NUM_THREADS=1 "$PY" -W ignore rescore_empirical_selection.py --run "$RUN" --estimator ratio --n-draw 10 --cadence-step 1 \
      --ring-width "$RW" --z-max "$ZM" --layer-width "$LW" ${SCHARG[@]+"${SCHARG[@]}"} --stride "$RS_WORKERS" --offset "$w" > "$LOGS/rescore_grid${TAG}_w$w.log" 2>&1 &
    pids="$pids $!"; w=$(( w + 1 ))
  done
  for p in $pids; do wait "$p"; done
  "$PY" -W ignore rescore_empirical_selection.py --run "$RUN" --estimator ratio --n-draw 10 --cadence-step 1 \
    --ring-width "$RW" --z-max "$ZM" --layer-width "$LW" ${SCHARG[@]+"${SCHARG[@]}"} --merge | tail -1
  # (2026-12-04, user: the posteriors are at T1, not sqrt(2N)) the sqrt(2N)-tempered test1_gp_emulator.py step is no
  # longer run: it made only sqrt(2N) diagnostic figures; the T1 posteriors below never used it.
done
echo "=== posteriors at T1, all grids $(date '+%T') ==="
OMP_NUM_THREADS=6 "$PY" -W ignore compare_grid_strategies.py --run "$RUN" --case "$CASE" > "$LOGS/posteriors_allgrids.log" 2>&1 || echo "FAILED posteriors"
"$PY" -W ignore plot_corner_by_grid.py --run "$RUN" --label "Gaia DR4 Miras (LMC W 0.686), Sormani+22, 832 points, T1" > "$LOGS/corners_allgrids.log" 2>&1
OMP_NUM_THREADS=3 "$PY" -W ignore evaluate_posterior_convergence.py --run "$RUN" --case "$CASE" --n-sub 1 \
  --grids default _r0.5_z2 _r0.5_z2_dz2 _r1_z2_dz2 _r0.5_z3_dz3 _r0.3_z2_dz2 _geo20_z2_dz2 _geo32_z2_dz2 _ilr01_z2_dz2 _geo20_z2 \
  > "$LOGS/convergence_allgrids.log" 2>&1
tail -14 "$LOGS/convergence_allgrids.log"
echo "ALL DONE $(date '+%F %T')"
