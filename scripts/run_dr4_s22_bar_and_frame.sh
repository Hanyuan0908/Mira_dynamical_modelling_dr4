#!/bin/bash
# Overnight (user, 2026-12-06 night): DR4 Miras in Sormani+22 with the bar and the solar frame free -- the same 8-parameter
# space as the Hunter+24 run (run_dr4_h24_bar_and_frame.sh) except phi_b 15-30 (was 20-30); 1024 Sobol points (same seed);
# orbital frequencies / apo- / pericentres / z_max recorded per orbit (freq_NNNN.npz) for the bar's dynamical length later.
# Steps: search -> merge -> T1 (41 jitter runs at the best geo20 point) -> plain 8-D posteriors -> stationarity ratios ->
# posteriors with the stationarity term (tau 0.1, 0.2; PROVISIONAL). Every step checks its outputs and stops loudly.
# Measured check point: 46 s and 2.03 GB per point with 4 threads (Hunter+24: 43 s, 2.1 GB; its search took 5.0 h) -> ~5.4 h.
# Logs APPEND (>>). NEVER edit this file while it runs.
#   nohup caffeinate -i -s bash run_dr4_s22_bar_and_frame.sh >> ~/mira_dr4_runs/gaia_dr4_mira_lmcw0686_sormani22_frame8_phib15to30.log 2>&1 &
set -u -o pipefail
cd "$(dirname "$0")"
source ./memory_guard.sh
PY=${PYTHON:-$HOME/miniforge3/envs/astro312/bin/python}
export MIRA_DR4_RUNS=${MIRA_DR4_RUNS:-$HOME/mira_dr4_runs}
export DR4_FRAME8_FAMILY=sormani22
RUN=gaia_dr4_mira_lmcw0686_sormani22_frame8_phib15to30
WORKERS=${WORKERS:-3}; THREADS=${THREADS:-4}
LOGS=$MIRA_DR4_RUNS/$RUN/logs; mkdir -p "$LOGS"
GUARD_PAT='dr4_h24_bar_and_frame_search|stationarity_reward_frame8'
"$PY" -c "import os, sys; sys.path.insert(0, '.'); import dr4_h24_bar_and_frame_search as fr; assert fr.RUN == '$RUN' and fr.GALAXY == 'sormani22' and fr.BOX['phi_b_deg'] == (15.0, 30.0), (fr.RUN, fr.GALAXY, fr.BOX['phi_b_deg']); print('config:', fr.RUN, fr.GALAXY, fr.BOX['phi_b_deg'])" 2>&1 | grep -v "^Agama" || { echo "FAILED config"; exit 1; }

echo "=== search, 1024 points, $WORKERS workers x $THREADS threads $(date '+%F %T') ==="
wait_for_memory 35
bash memory_guard.sh watch "$GUARD_PAT" 20 35 &
pids=""; w=0
while [ "$w" -lt "$WORKERS" ]; do
  OMP_NUM_THREADS=$THREADS "$PY" -W ignore dr4_h24_bar_and_frame_search.py --stride "$WORKERS" --offset "$w" >> "$LOGS/search_w$w.log" 2>&1 &
  pids="$pids $!"; w=$(( w + 1 ))
done
for p in $pids; do wait "$p"; done
n=$(ls "$MIRA_DR4_RUNS/$RUN" | grep -cE "^point_[0-9]+\.npz$"); nf=$(ls "$MIRA_DR4_RUNS/$RUN" | grep -cE "^freq_[0-9]+\.npz$")
echo "search: $n/1024 points, $nf frequency tables $(date '+%T')"
if [ "$n" -ne 1024 ] || [ "$nf" -ne 1024 ]; then echo "FAILED search"; grep -h -E "Error|Trace" "$LOGS"/search_w*.log | tail -5; exit 1; fi
"$PY" -W ignore dr4_h24_bar_and_frame_search.py --merge 2>&1 | grep -v "^Agama" | tail -4

echo "=== T1: 41 jitter runs $(date '+%T') ==="
wait_for_memory 35
bash memory_guard.sh watch "$GUARD_PAT" 20 35 &
pids=""; w=0
while [ "$w" -lt "$WORKERS" ]; do
  OMP_NUM_THREADS=$THREADS "$PY" -W ignore dr4_h24_bar_and_frame_search.py --jitter --stride "$WORKERS" --offset "$w" >> "$LOGS/jitter_w$w.log" 2>&1 &
  pids="$pids $!"; w=$(( w + 1 ))
done
for p in $pids; do wait "$p"; done
"$PY" -W ignore dr4_h24_bar_and_frame_search.py --jitter >> "$LOGS/jitter_merge.log" 2>&1 || { echo "FAILED T1"; tail -3 "$LOGS/jitter_merge.log"; exit 1; }
grep "^T1" "$LOGS/jitter_merge.log" | tail -2

echo "=== plain posterior $(date '+%T') ==="
OMP_NUM_THREADS=8 "$PY" -W ignore dr4_h24_bar_and_frame_search.py --posterior >> "$LOGS/posterior.log" 2>&1 || { echo "FAILED posterior"; tail -3 "$LOGS/posterior.log"; exit 1; }
grep -v "^Agama" "$LOGS/posterior.log" | tail -20

echo "=== stationarity ratios $(date '+%T') ==="
wait_for_memory 35
pids=""; w=0
while [ "$w" -lt "$WORKERS" ]; do
  OMP_NUM_THREADS=$THREADS "$PY" -W ignore stationarity_reward_frame8.py --measure --stride "$WORKERS" --offset "$w" >> "$LOGS/stationarity_w$w.log" 2>&1 &
  pids="$pids $!"; w=$(( w + 1 ))
done
for p in $pids; do wait "$p"; done
ns=$(ls "$MIRA_DR4_RUNS/$RUN" | grep -cE "^stationarity_[0-9]+\.npz$")
echo "stationarity: $ns/1024 $(date '+%T')"
if [ "$ns" -ne 1024 ]; then echo "FAILED stationarity"; grep -h -E "Error|Trace" "$LOGS"/stationarity_w*.log | tail -5; exit 1; fi
OMP_NUM_THREADS=8 "$PY" -W ignore stationarity_reward_frame8.py --posterior >> "$LOGS/stationarity_posterior.log" 2>&1 || { echo "FAILED stationarity posterior"; tail -3 "$LOGS/stationarity_posterior.log"; exit 1; }
grep -v "^Agama" "$LOGS/stationarity_posterior.log" | tail -8
echo "ALL DONE $(date '+%F %T')"
