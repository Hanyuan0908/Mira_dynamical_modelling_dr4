#!/bin/bash
# Overnight (user, 2026-12-05): DR4 Miras in Hunter+24 with the bar and the solar frame free (8 parameters, 1024 Sobol
# points), orbital frequencies / apo- / pericentres / z_max recorded per orbit (dr4_h24_bar_and_frame_search.py), then T1
# (41 jitter runs at the best geo20 point, all 8 parameters perturbed) and the 8-D emulator posteriors on geo20 and
# 0.3 kpc rings (|z| < 2). Measured: 43 s and 2.1 GB per point with 4 threads -> 3 workers, ~5 h.
# Logs APPEND (>>) so a restart never erases the previous timings. NEVER edit this file while it runs.
#   caffeinate -i -s bash run_dr4_h24_bar_and_frame.sh >> ~/mira_dr4_runs/gaia_dr4_mira_lmcw0686_hunter24_frame8.log 2>&1
set -u
cd "$(dirname "$0")"
source ./memory_guard.sh
PY=${PYTHON:-$HOME/miniforge3/envs/astro312/bin/python}
export MIRA_DR4_RUNS=${MIRA_DR4_RUNS:-$HOME/mira_dr4_runs}
RUN=gaia_dr4_mira_lmcw0686_hunter24_frame8
WORKERS=${WORKERS:-3}; THREADS=${THREADS:-4}
LOGS=$MIRA_DR4_RUNS/$RUN/logs; mkdir -p "$LOGS"
echo "=== search, 1024 points, $WORKERS workers x $THREADS threads $(date '+%F %T') ==="
wait_for_memory 35
pids=""; w=0
while [ "$w" -lt "$WORKERS" ]; do
  OMP_NUM_THREADS=$THREADS "$PY" -W ignore dr4_h24_bar_and_frame_search.py --stride "$WORKERS" --offset "$w" >> "$LOGS/search_w$w.log" 2>&1 &
  pids="$pids $!"; w=$(( w + 1 ))
done
for p in $pids; do wait "$p"; done
n=$(ls "$MIRA_DR4_RUNS/$RUN" | grep -cE "^point_[0-9]+\.npz$"); nf=$(ls "$MIRA_DR4_RUNS/$RUN" | grep -cE "^freq_[0-9]+\.npz$")
echo "search: $n/1024 points, $nf frequency tables $(date '+%T')"
if [ "$n" -ne 1024 ]; then echo "FAILED search"; grep -h -E "Error|Trace" "$LOGS"/search_w*.log | tail -5; exit 1; fi
"$PY" -W ignore dr4_h24_bar_and_frame_search.py --merge | tail -4
echo "=== T1: 41 jitter runs $(date '+%T') ==="
wait_for_memory 35
pids=""; w=0
while [ "$w" -lt "$WORKERS" ]; do
  OMP_NUM_THREADS=$THREADS "$PY" -W ignore dr4_h24_bar_and_frame_search.py --jitter --stride "$WORKERS" --offset "$w" >> "$LOGS/jitter_w$w.log" 2>&1 &
  pids="$pids $!"; w=$(( w + 1 ))
done
for p in $pids; do wait "$p"; done
"$PY" -W ignore dr4_h24_bar_and_frame_search.py --jitter >> "$LOGS/jitter_merge.log" 2>&1 || { echo "FAILED T1"; tail -3 "$LOGS/jitter_merge.log"; exit 1; }
grep "^T1" "$LOGS/jitter_merge.log" | tail -2
echo "=== posterior $(date '+%T') ==="
OMP_NUM_THREADS=8 "$PY" -W ignore dr4_h24_bar_and_frame_search.py --posterior >> "$LOGS/posterior.log" 2>&1 || { echo "FAILED posterior"; tail -3 "$LOGS/posterior.log"; exit 1; }
grep -v "^Agama" "$LOGS/posterior.log" | tail -20
echo "ALL DONE $(date '+%F %T')"
