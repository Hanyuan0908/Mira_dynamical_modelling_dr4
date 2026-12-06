#!/bin/bash
# x1 regularity + shape filter at the 11 design points that carry the posterior (user, 2026-12-06), 10 Gyr re-integration per
# point (~4 min with 4 threads, ~1.2 GB per worker). 2 workers. Logs append. NEVER edit this file while it runs.
#   caffeinate -i -s bash run_x1_filter_dr4_frame8.sh >> ~/mira_dr4_runs/gaia_dr4_mira_lmcw0686_hunter24_frame8/logs/x1_filter.log 2>&1
set -u
cd "$(dirname "$0")"
source ./memory_guard.sh
PY=${PYTHON:-$HOME/miniforge3/envs/astro312/bin/python}
export MIRA_DR4_RUNS=${MIRA_DR4_RUNS:-$HOME/mira_dr4_runs}
PTS=$("$PY" -W ignore bar_x1_regular_and_shape_filter_dr4_frame8.py --list 2>/dev/null | grep -v "^Agama" | tail -1)
echo "=== x1 filter, points: $PTS $(date '+%F %T') ==="
[ -z "$PTS" ] && { echo "FAILED: no points"; exit 1; }
wait_for_memory 35
w=0; pids=""
for wk in 0 1; do
  ( i=0; for p in $PTS; do
      if [ $(( i % 2 )) -eq "$wk" ]; then OMP_NUM_THREADS=4 "$PY" -W ignore bar_x1_regular_and_shape_filter_dr4_frame8.py --point "$p" --threads 4 2>&1 | grep -v "^Agama"; fi
      i=$(( i + 1 )); done ) &
  pids="$pids $!"
done
for p in $pids; do wait "$p"; done
n=$(ls "$MIRA_DR4_RUNS/gaia_dr4_mira_lmcw0686_hunter24_frame8" | grep -cE "^x1_filter_[0-9]+\.npz$")
echo "x1 filter files: $n $(date '+%T')"
"$PY" -W ignore bar_x1_regular_and_shape_filter_dr4_frame8.py --summary 2>&1 | grep -v "^Agama"
echo "ALL DONE $(date '+%F %T')"
