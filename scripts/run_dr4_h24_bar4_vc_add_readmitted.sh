#!/bin/bash
# Adopted library + the 2,827 DR4-readmitted stars (user, 2026-12-16: "rescoring would be okay, as long as we don't reintegrate. Launch the
# integration now, so that we can see preliminary posterior already tonight"). New stars only are integrated; every point is re-scored.
# Plain library first (preliminary posterior tonight); the symmetrised re-score is a separate step after the profile.
cd "$(dirname "$0")"
PY=$HOME/miniforge3/envs/astro312/bin/python
RLOG=$HOME/mira_dr4_runs/gaia_dr4_mira_lmcw0686_hunter24_bar4_vc_phib15to30_plus_dr4_readmitted.log   # not LOG: memory_guard.sh sets LOG
SC=dr4_h24_bar4_vc_add_readmitted_stars.py
source memory_guard.sh
step() { echo "=== $1 $(date '+%F %T')" >> "$RLOG"; }
step "integrate the new stars at 1024 points (3 workers x 4 threads)"
for k in 0 1 2; do wait_for_memory 25; OMP_NUM_THREADS=4 "$PY" -W ignore $SC --integrate --stride 3 --offset $k >> "$RLOG" 2>&1 & done
wait
step "profile: one point scored plain vs symmetrised (machine otherwise idle)"
OMP_NUM_THREADS=4 "$PY" -W ignore profile_library_scoring_plain_vs_symmetrised.py >> "$RLOG" 2>&1
step "control: idx 973 re-scored with the OLD sample"
OMP_NUM_THREADS=4 "$PY" -W ignore $SC --control >> "$RLOG" 2>&1
step "plain re-score, 1024 points (3 workers)"
for k in 0 1 2; do wait_for_memory 25; OMP_NUM_THREADS=4 "$PY" -W ignore $SC --rescore --stride 3 --offset $k >> "$RLOG" 2>&1 & done
wait
"$PY" -W ignore $SC --merge >> "$RLOG" 2>&1
step "plain T1 jitter (41 runs, 3 workers)"
for k in 0 1 2; do wait_for_memory 25; OMP_NUM_THREADS=4 "$PY" -W ignore $SC --jitter --stride 3 --offset $k >> "$RLOG" 2>&1 & done
wait
"$PY" -W ignore $SC --jitter >> "$RLOG" 2>&1
step "plain posteriors"
"$PY" -W ignore $SC --posterior >> "$RLOG" 2>&1
step "PLAIN DONE"
