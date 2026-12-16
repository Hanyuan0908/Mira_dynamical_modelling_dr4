#!/bin/bash
# Second half of the library + DR4-readmitted stars: the SYMMETRISED re-score, its T1 and posteriors (the adopted result is the
# symmetrised library). Started automatically when run_dr4_h24_bar4_vc_add_readmitted.sh (plain) has finished. 2 workers, as the
# 2026-12-08 symmetrised re-score (memory).
cd "$(dirname "$0")"
PY=$HOME/miniforge3/envs/astro312/bin/python
RLOG=$HOME/mira_dr4_runs/gaia_dr4_mira_lmcw0686_hunter24_bar4_vc_phib15to30_plus_dr4_readmitted.log   # not LOG: memory_guard.sh sets LOG
SC=dr4_h24_bar4_vc_add_readmitted_stars.py
source memory_guard.sh
step() { echo "=== $1 $(date '+%F %T')" >> "$RLOG"; }
step "symmetrised re-score, 1024 points (2 workers)"
for k in 0 1; do wait_for_memory 30; OMP_NUM_THREADS=4 "$PY" -W ignore $SC --rescore --sym --stride 2 --offset $k >> "$RLOG" 2>&1 & done
wait
"$PY" -W ignore $SC --merge >> "$RLOG" 2>&1
step "symmetrised T1 jitter (41 runs, 2 workers)"
for k in 0 1; do wait_for_memory 30; OMP_NUM_THREADS=4 "$PY" -W ignore $SC --sym-jitter --stride 2 --offset $k >> "$RLOG" 2>&1 & done
wait
"$PY" -W ignore $SC --sym-jitter >> "$RLOG" 2>&1
step "symmetrised posteriors"
"$PY" -W ignore $SC --posterior --sym >> "$RLOG" 2>&1
step "SYMMETRISED DONE"
