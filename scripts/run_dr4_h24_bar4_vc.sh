#!/bin/bash
# Overnight 2026-12-07 (user): Hunter+24, 4 bar parameters (phi_b 15-30) + a circular-speed scale nuisance (0.85-1.15), 1024 Sobol
# points, frame fixed, log P <= 2.6, dense pass with orbit frequencies; chi2 of scheme B and of scheme B without <v_phi> m0 on geo20 and
# 0.3 kpc rings (one |z| < 2 layer); library coefficients saved. dr4_h24_bar4_vc_search.py.
# Steps: wait for the final-posterior L_dyn jobs -> search (3 x 4 threads; check point 40 s, 2.0 GB) -> merge -> T1 (41 jitter runs) ->
# plain posteriors (vc free / vc = 1, with and without the potential-bar prior) -> symmetrised re-score (2 workers, ~5 GB each) -> merge
# -> symmetrised T1 -> symmetrised posteriors. Every step counts its outputs and stops loudly. Logs append. NEVER edit while it runs.
#   nohup caffeinate -i -s bash run_dr4_h24_bar4_vc.sh >> ~/mira_dr4_runs/gaia_dr4_mira_lmcw0686_hunter24_bar4_vc_phib15to30.log 2>&1 &
set -u -o pipefail
cd "$(dirname "$0")"
source ./memory_guard.sh
PY=${PYTHON:-$HOME/miniforge3/envs/astro312/bin/python}
export MIRA_DR4_RUNS=${MIRA_DR4_RUNS:-$HOME/mira_dr4_runs}
RUN=gaia_dr4_mira_lmcw0686_hunter24_bar4_vc_phib15to30
S=dr4_h24_bar4_vc_search.py
LOGS=$MIRA_DR4_RUNS/$RUN/logs; mkdir -p "$LOGS"
GUARD='dr4_h24_bar4_vc_search'
count() { ls "$MIRA_DR4_RUNS/$RUN" | grep -cE "^$1_[0-9]+\.npz$"; }

echo "=== waiting for the final-posterior L_dyn jobs $(date '+%F %T') ==="
idle=0
while [ "$idle" -lt 3 ]; do
  if pgrep -f "bar_dynamical_length_final_posterior|corotation_ratio_final_posterior" > /dev/null; then idle=0; else idle=$(( idle + 1 )); fi
  sleep 30
done

echo "=== search, 1024 points, 3 workers x 4 threads $(date '+%F %T') ==="
wait_for_memory 35
bash memory_guard.sh watch "$GUARD" 20 35 &
pids=""; for w in 0 1 2; do
  OMP_NUM_THREADS=4 "$PY" -W ignore $S --stride 3 --offset $w >> "$LOGS/search_w$w.log" 2>&1 & pids="$pids $!"
done
for p in $pids; do wait "$p"; done
n=$(count point); nf=$(count freq)
echo "search: $n/1024 points, $nf frequency tables $(date '+%T')"
if [ "$n" -ne 1024 ] || [ "$nf" -ne 1024 ]; then echo "FAILED search"; grep -h -E "Error|Trace" "$LOGS"/search_w*.log | tail -5; exit 1; fi
"$PY" -W ignore $S --merge 2>&1 | grep -v "^Agama"

echo "=== T1: 41 jitter runs $(date '+%T') ==="
wait_for_memory 35
bash memory_guard.sh watch "$GUARD" 20 35 &
pids=""; for w in 0 1 2; do
  OMP_NUM_THREADS=4 "$PY" -W ignore $S --jitter --stride 3 --offset $w >> "$LOGS/jitter_w$w.log" 2>&1 & pids="$pids $!"
done
for p in $pids; do wait "$p"; done
"$PY" -W ignore $S --jitter >> "$LOGS/jitter_merge.log" 2>&1 || { echo "FAILED T1"; tail -3 "$LOGS/jitter_merge.log"; exit 1; }
grep "^T1" "$LOGS/jitter_merge.log" | tail -4

echo "=== plain posteriors $(date '+%T') ==="
OMP_NUM_THREADS=8 "$PY" -W ignore $S --posterior >> "$LOGS/posterior.log" 2>&1 || { echo "FAILED posterior"; tail -5 "$LOGS/posterior.log"; exit 1; }
grep -v "^Agama" "$LOGS/posterior.log" | grep "^plain" | tail -12

echo "=== symmetrised re-score, 2 workers $(date '+%T') ==="
wait_for_memory 35
bash memory_guard.sh watch "$GUARD" 20 35 &
pids=""; for w in 0 1; do
  OMP_NUM_THREADS=2 "$PY" -W ignore $S --sym --stride 2 --offset $w >> "$LOGS/sym_w$w.log" 2>&1 & pids="$pids $!"
done
for p in $pids; do wait "$p"; done
ns=$(count sym)
echo "symmetrised: $ns/1024 $(date '+%T')"
if [ "$ns" -ne 1024 ]; then echo "FAILED symmetrised re-score"; grep -h -E "Error|Trace" "$LOGS"/sym_w*.log | tail -5; exit 1; fi
"$PY" -W ignore $S --merge 2>&1 | grep -v "^Agama"
OMP_NUM_THREADS=4 "$PY" -W ignore $S --sym-jitter >> "$LOGS/sym_jitter.log" 2>&1 || { echo "FAILED sym T1"; tail -3 "$LOGS/sym_jitter.log"; exit 1; }
grep "^T1" "$LOGS/sym_jitter.log" | tail -4
OMP_NUM_THREADS=8 "$PY" -W ignore $S --posterior --sym >> "$LOGS/posterior_sym.log" 2>&1 || { echo "FAILED sym posterior"; tail -5 "$LOGS/posterior_sym.log"; exit 1; }
grep -v "^Agama" "$LOGS/posterior_sym.log" | grep "^sym" | tail -12
echo "ALL DONE $(date '+%F %T')"
