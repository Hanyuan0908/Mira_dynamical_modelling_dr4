#!/bin/bash
# DR4 Miras, log P <= 2.6, with the FOUR-FOLD SYMMETRISED library (user, 2026-12-04; rescore_symmetrized.py): no new
# integration, re-score from the saved trajectories on two grids (geometric 20 rings and 0.3 kpc linear rings, one
# |z| < 2 layer), T1 re-measured the same way on the 41 jitter trajectories, then posteriors at T1, corners and the
# 3-subset convergence check. Results: results/gaia_dr4_mira_lmcw0686_sormani22_logp_le_2p6_sym4/.
# Memory (measured at idx 553): ~5.0 GB per worker (plain: 2.0 GB), 18 s per point -> 2 workers, under the memory gate.
#   caffeinate -i -s bash run_dr4_mira_sym4.sh > ~/mira_dr4_runs/gaia_dr4_mira_lmcw0686_sormani22_logp_le_2p6_sym4.log 2>&1
# NEVER edit this file while it runs (bash reads it as it goes).
set -u
cd "$(dirname "$0")"
source ./memory_guard.sh
PY=${PYTHON:-$HOME/miniforge3/envs/astro312/bin/python}
export MIRA_DR4_RUNS=${MIRA_DR4_RUNS:-$HOME/mira_dr4_runs}
RUN=gaia_dr4_mira_lmcw0686_sormani22; CASE=dr4_mira_lmcw_s22; WORKERS=${WORKERS:-2}
TAGK=logp_le_2p6; SFX=_sym4_${TAGK}
MASK=results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8__${TAGK}.npy
GRIDS="0.3,2,2,geo20 0.3,2,2,none"
LOGS=$MIRA_DR4_RUNS/$RUN/logs${SFX}; mkdir -p "$LOGS"
COMMON=(--run "$RUN" --grids $GRIDS --keep "$MASK" --keep-tag "$TAGK")
echo "=== T1 (symmetrised) $(date '+%T') ==="
wait_for_memory 35
OMP_NUM_THREADS=2 "$PY" -W ignore rescore_symmetrized.py "${COMMON[@]}" --jitter "$CASE" > "$LOGS/T1.log" 2>&1 \
  || { echo "FAILED T1"; tail -3 "$LOGS/T1.log"; exit 1; }
grep "^T1" "$LOGS/T1.log"
echo "=== re-score 832 points, $WORKERS workers $(date '+%T') ==="
wait_for_memory 35
pids=""; w=0
while [ "$w" -lt "$WORKERS" ]; do
  OMP_NUM_THREADS=1 "$PY" -W ignore rescore_symmetrized.py "${COMMON[@]}" --stride "$WORKERS" --offset "$w" > "$LOGS/w$w.log" 2>&1 &
  pids="$pids $!"; w=$(( w + 1 ))
done
for p in $pids; do wait "$p"; done
n=$(ls "$MIRA_DR4_RUNS/$RUN" | grep -cE "^sym4_${TAGK}_[0-9]+\.npz$")
echo "re-scored $n/832"
if [ "$n" -ne 832 ]; then echo "FAILED re-score"; grep -h -E "Error|Trace" "$LOGS"/w*.log | head -5; exit 1; fi
"$PY" -W ignore rescore_symmetrized.py "${COMMON[@]}" --merge | tail -1
echo "=== posteriors at T1 $(date '+%T') ==="
OMP_NUM_THREADS=4 "$PY" -W ignore compare_grid_strategies.py --run "${RUN}_${TAGK}_sym4" --case "${CASE}${SFX}" --suffix "$SFX" \
  > "$LOGS/posteriors.log" 2>&1 || { echo "FAILED posteriors"; tail -3 "$LOGS/posteriors.log"; exit 1; }
grep -v "^missing" "$LOGS/posteriors.log" | head -6
"$PY" -W ignore plot_corner_by_grid.py --run "${RUN}_${TAGK}_sym4" \
  --label "Gaia DR4 Miras, log P ≤ 2.6 (34,990), 4-fold symmetrised library, Sormani+22, 832 points, T1" > "$LOGS/corners.log" 2>&1 || echo "FAILED corners"
tail -2 "$LOGS/corners.log"
echo "=== convergence $(date '+%T') ==="
OMP_NUM_THREADS=4 "$PY" -W ignore evaluate_posterior_convergence.py --run "${RUN}_${TAGK}_sym4" --case "${CASE}${SFX}" --suffix "$SFX" \
  --grids _geo20_z2_dz2 _r0.3_z2_dz2 --n-sub 3 > "$LOGS/convergence.log" 2>&1
tail -6 "$LOGS/convergence.log"
echo "ALL DONE $(date '+%F %T')"
