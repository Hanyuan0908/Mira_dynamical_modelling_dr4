#!/bin/bash
# DR4 Miras without the log P > 2.6 stars (user, 2026-12-04): drop them from the data (the kinematic-map target) AND from
# every library trajectory (orbits are test particles, so no new integration), then re-score, measure T1, and get the
# posteriors at T1 on two grids:
#   geometric 20 rings, one layer |z| < 2   (_geo20_z2_dz2)
#   0.3 kpc linear rings, one layer |z| < 2 (_r0.3_z2_dz2)
# Mask: results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8__logp_le_2p6.npy (34,990 of 41,107 stars).
# sigma_DM stays the run's 0.2664 (the kept stars' own median DM_err is 0.2610, 2% smaller), so only the stars change.
# T1: the run's 41 jitter trajectories (at the full sample's best point, idx 553) re-scored on the sub-sample.
#   caffeinate -i -s bash run_dr4_mira_logp_cut.sh > ~/mira_dr4_runs/gaia_dr4_mira_lmcw0686_sormani22_logp_le_2p6.log 2>&1
set -u
cd "$(dirname "$0")"
PY=${PYTHON:-$HOME/miniforge3/envs/astro312/bin/python}
export MIRA_DR4_RUNS=${MIRA_DR4_RUNS:-$HOME/mira_dr4_runs}
RUN=gaia_dr4_mira_lmcw0686_sormani22; CASE=dr4_mira_lmcw_s22; WORKERS=${WORKERS:-6}
TAGK=logp_le_2p6
MASK=results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8__${TAGK}.npy
B=fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024
LOGS=$MIRA_DR4_RUNS/$RUN/logs_${TAGK}; mkdir -p "$LOGS"
for spec in "0.3 2 2 geo20" "0.3 2 2 none"; do
  set -- $spec; RW=$1; ZM=$2; LW=$3; SCH=$4
  SCHARG=(); [ "$SCH" != none ] && SCHARG=(--ring-scheme "$SCH")
  TAG=$("$PY" -c "import test1_nbody_qmc_focused_fourier_stars as fs; print(fs.set_grid($RW, $ZM, $LW, None if '$SCH' == 'none' else '$SCH'))")
  echo "=== $TAGK, grid $TAG: re-score $(date '+%T') ==="
  pids=""; w=0
  while [ "$w" -lt "$WORKERS" ]; do
    OMP_NUM_THREADS=1 "$PY" -W ignore rescore_empirical_selection.py --run "$RUN" --estimator ratio --n-draw 10 --cadence-step 1 \
      --ring-width "$RW" --z-max "$ZM" --layer-width "$LW" ${SCHARG[@]+"${SCHARG[@]}"} --keep "$MASK" --keep-tag "$TAGK" \
      --stride "$WORKERS" --offset "$w" > "$LOGS/rescore${TAG}_w$w.log" 2>&1 &
    pids="$pids $!"; w=$(( w + 1 ))
  done
  for p in $pids; do wait "$p"; done
  n=$(ls "$MIRA_DR4_RUNS/$RUN" | grep -cE "^sfratio${TAG}_${TAGK}_[0-9]+\.npz$")
  echo "$TAG: $n/832 re-scored"
  if [ "$n" -ne 832 ]; then echo "FAILED re-score $TAG"; grep -h -E "Error|Trace" "$LOGS/rescore${TAG}"_w*.log | head -5; exit 1; fi
  "$PY" -W ignore rescore_empirical_selection.py --run "$RUN" --estimator ratio --n-draw 10 --cadence-step 1 \
    --ring-width "$RW" --z-max "$ZM" --layer-width "$LW" ${SCHARG[@]+"${SCHARG[@]}"} --keep "$MASK" --keep-tag "$TAGK" --merge | tail -2
done
echo "=== T1 on the sub-sample $(date '+%T') ==="
OMP_NUM_THREADS=4 "$PY" -W ignore chi2_jitter_per_grid.py --case "$CASE" --n 40 --keep "$MASK" --keep-tag "$TAGK" \
  --only-tags _geo20_z2_dz2 _r0.3_z2_dz2 > "$LOGS/T1.log" 2>&1 || { echo "FAILED T1"; tail -3 "$LOGS/T1.log"; exit 1; }
grep "^grid" "$LOGS/T1.log"
echo "=== posteriors at T1 $(date '+%T') ==="
OMP_NUM_THREADS=6 "$PY" -W ignore compare_grid_strategies.py --run "${RUN}_${TAGK}" --case "${CASE}_${TAGK}" --suffix "_${TAGK}" \
  > "$LOGS/posteriors.log" 2>&1 || { echo "FAILED posteriors"; tail -3 "$LOGS/posteriors.log"; exit 1; }
grep -v "^missing" "$LOGS/posteriors.log" | head -8
"$PY" -W ignore plot_corner_by_grid.py --run "${RUN}_${TAGK}" \
  --label "Gaia DR4 Miras, log P ≤ 2.6 only (34,990), Sormani+22, 832 points, T1" > "$LOGS/corners.log" 2>&1 || echo "FAILED corners"
tail -3 "$LOGS/corners.log"
echo "=== convergence $(date '+%T') ==="
OMP_NUM_THREADS=4 "$PY" -W ignore evaluate_posterior_convergence.py --run "${RUN}_${TAGK}" --case "${CASE}_${TAGK}" --suffix "_${TAGK}" \
  --grids _geo20_z2_dz2 _r0.3_z2_dz2 --n-sub 3 > "$LOGS/convergence.log" 2>&1
tail -8 "$LOGS/convergence.log"
echo "ALL DONE $(date '+%F %T')"
