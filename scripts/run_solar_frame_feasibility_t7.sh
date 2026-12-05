#!/bin/bash
# Feasibility of constraining R0 and (U, V, W)_sun together with the bar on the t = 7 mock (user, 2026-12-05):
# solar_frame_feasibility_t7.py, 512 scrambled Sobol points in 8 parameters, then T1 (41 jitter runs at the best geo20
# point, split over the workers), the 8-D emulator posterior and corner plots.
# Cost (measured): 138 s to integrate the 50,218 orbits in the t = 7 family with 4 threads; ~150 s per point; 2.5 GB per
# worker. 3 workers x 5 threads under the memory gate -> ~5.5 h for 512 points.
#   caffeinate -i -s bash run_solar_frame_feasibility_t7.sh > ~/mira_dr4_runs/solar_frame_feasibility_t7.log 2>&1
# NEVER edit this file while it runs.
set -u
cd "$(dirname "$0")"
source ./memory_guard.sh
PY=${PYTHON:-$HOME/miniforge3/envs/astro312/bin/python}
export MIRA_DR4_RUNS=${MIRA_DR4_RUNS:-$HOME/mira_dr4_runs}
WORKERS=${WORKERS:-3}; THREADS=${THREADS:-5}
LOGS=$MIRA_DR4_RUNS/solar_frame_feasibility_t7/logs; mkdir -p "$LOGS"
echo "=== search, 512 points, $WORKERS workers x $THREADS threads $(date '+%F %T') ==="
wait_for_memory 35
pids=""; w=0
while [ "$w" -lt "$WORKERS" ]; do
  OMP_NUM_THREADS=$THREADS "$PY" -W ignore solar_frame_feasibility_t7.py --stride "$WORKERS" --offset "$w" > "$LOGS/search_w$w.log" 2>&1 &
  pids="$pids $!"; w=$(( w + 1 ))
done
for p in $pids; do wait "$p"; done
n=$(ls "$MIRA_DR4_RUNS/solar_frame_feasibility_t7" | grep -cE "^point_[0-9]+\.npz$")
echo "search: $n/512 $(date '+%T')"
if [ "$n" -ne 512 ]; then echo "FAILED search"; grep -h -E "Error|Trace" "$LOGS"/search_w*.log | head -5; exit 1; fi
"$PY" -W ignore solar_frame_feasibility_t7.py --merge | tail -1
echo "=== T1: 41 jitter runs $(date '+%T') ==="
wait_for_memory 35
pids=""; w=0
while [ "$w" -lt "$WORKERS" ]; do
  OMP_NUM_THREADS=$THREADS "$PY" -W ignore solar_frame_feasibility_t7.py --jitter --stride "$WORKERS" --offset "$w" > "$LOGS/jitter_w$w.log" 2>&1 &
  pids="$pids $!"; w=$(( w + 1 ))
done
for p in $pids; do wait "$p"; done
"$PY" -W ignore solar_frame_feasibility_t7.py --jitter > "$LOGS/jitter_merge.log" 2>&1 || { echo "FAILED T1"; tail -3 "$LOGS/jitter_merge.log"; exit 1; }
grep "^T1" "$LOGS/jitter_merge.log"
echo "=== posterior $(date '+%T') ==="
OMP_NUM_THREADS=8 "$PY" -W ignore solar_frame_feasibility_t7.py --posterior > "$LOGS/posterior.log" 2>&1 || { echo "FAILED posterior"; tail -3 "$LOGS/posterior.log"; exit 1; }
cat "$LOGS/posterior.log" | grep -v "^Agama"
echo "ALL DONE $(date '+%F %T')"
