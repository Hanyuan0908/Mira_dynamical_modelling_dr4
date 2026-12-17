#!/bin/bash
# The adopted library re-scored with the FINAL catalogue's modelling sample (38,303; user 2026-12-17: "recompute the posterior with our latest
# updated sample"). Only the 3,387 new / changed stars are integrated; every point is re-scored plain and symmetrised; T1; posteriors;
# paper corners. One run at a time, memory gate, caffeinate (launcher).
cd "$(dirname "$0")"
PY=$HOME/miniforge3/envs/astro312/bin/python
RLOG=$HOME/mira_dr4_runs/gaia_dr4_mira_lmcw0686_hunter24_bar4_vc_phib15to30_final_catalogue.log   # not LOG: memory_guard.sh sets LOG
SC=dr4_h24_bar4_vc_final_catalogue_sample.py
source memory_guard.sh
step() { echo "=== $1 $(date '+%F %T')" >> "$RLOG"; }
par() {  # $1 = n workers, rest = arguments
  local n=$1; shift
  for ((k = 0; k < n; k++)); do wait_for_memory 25; OMP_NUM_THREADS=4 "$PY" -W ignore $SC "$@" --stride $n --offset $k >> "$RLOG" 2>&1 & done
  wait
}
step "integrate the 3,387 new/changed stars at 1024 points (3 workers)"; par 3 --integrate
step "plain re-score (3 workers)"; par 3 --rescore
"$PY" -W ignore $SC --merge >> "$RLOG" 2>&1
step "plain T1 jitter (3 workers)"; par 3 --jitter
"$PY" -W ignore $SC --jitter >> "$RLOG" 2>&1
step "plain posteriors"; "$PY" -W ignore $SC --posterior >> "$RLOG" 2>&1
step "PLAIN DONE"
step "symmetrised re-score (2 workers)"; par 2 --rescore --sym
"$PY" -W ignore $SC --merge >> "$RLOG" 2>&1
step "symmetrised T1 jitter (2 workers)"; par 2 --sym-jitter
"$PY" -W ignore $SC --sym-jitter >> "$RLOG" 2>&1
step "symmetrised posteriors"; "$PY" -W ignore $SC --posterior --sym >> "$RLOG" 2>&1
step "paper corners"
"$PY" -W ignore plot_final_model_corner_hunter24_vc_rescaled.py --final-catalogue >> "$RLOG" 2>&1
"$PY" -W ignore plot_final_model_corner_hunter24_vc_rescaled.py --final-catalogue --vc-fixed-at-1 >> "$RLOG" 2>&1
step "ALL DONE"
