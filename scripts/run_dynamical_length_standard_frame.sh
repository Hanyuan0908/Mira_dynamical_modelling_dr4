#!/bin/bash
# Dynamical bar length in the STANDARD solar frame for an 8-parameter run (user, 2026-12-07): 12 draws of the standard-frame
# conditional posterior through the adopted x1 pipeline (bar_dynamical_length_standard_frame_frame8.py), 3 workers x 4 threads,
# then the summary. Family from DR4_FRAME8_FAMILY (default sormani22 here). NEVER edit this file while it runs.
#   nohup caffeinate -i -s bash run_dynamical_length_standard_frame.sh >> ~/mira_dr4_runs/dynamical_length_standard_frame_<family>.log 2>&1 &
set -u -o pipefail
cd "$(dirname "$0")"
source ./memory_guard.sh
PY=${PYTHON:-$HOME/miniforge3/envs/astro312/bin/python}
export MIRA_DR4_RUNS=${MIRA_DR4_RUNS:-$HOME/mira_dr4_runs}
export DR4_FRAME8_FAMILY=${DR4_FRAME8_FAMILY:-sormani22}
WORKERS=3; THREADS=4; N=12
RUNDIR=$("$PY" -c "import dr4_h24_bar_and_frame_search as fr; print(fr.RUNS)" 2>/dev/null | tail -1)
OUTDIR=$("$PY" -c "import dr4_h24_bar_and_frame_search as fr; print(fr.OUT)" 2>/dev/null | tail -1)
LOGS=$RUNDIR/logs; mkdir -p "$LOGS"
echo "=== $DR4_FRAME8_FAMILY: $N draws, $WORKERS workers x $THREADS threads $(date '+%F %T') -> $RUNDIR ==="
wait_for_memory 35
bash memory_guard.sh watch 'bar_dynamical_length_standard_frame_frame8' 20 35 &
pids=""; w=0
while [ "$w" -lt "$WORKERS" ]; do
  ( k=$w; while [ "$k" -lt "$N" ]; do
      OMP_NUM_THREADS=$THREADS "$PY" -W ignore bar_dynamical_length_standard_frame_frame8.py --draw "$k" --threads "$THREADS" 2>&1 | grep -v "^Agama"
      k=$(( k + WORKERS ))
    done ) >> "$LOGS/x1_standard_frame_w$w.log" 2>&1 &
  pids="$pids $!"; w=$(( w + 1 ))
done
for p in $pids; do wait "$p"; done
n=$(ls "$RUNDIR" | grep -cE "^x1_standard_frame_draw_[0-9]+\.npz$")
echo "draws done: $n/$N $(date '+%T')"
if [ "$n" -ne "$N" ]; then echo "FAILED draws"; grep -h -E "Error|Trace" "$LOGS"/x1_standard_frame_w*.log | tail -5; exit 1; fi
"$PY" -W ignore bar_dynamical_length_standard_frame_frame8.py --summary 2>&1 | grep -v "^Agama" | tee "$OUTDIR/dynamical_length_standard_frame_summary.txt"
echo "ALL DONE $(date '+%F %T')"
