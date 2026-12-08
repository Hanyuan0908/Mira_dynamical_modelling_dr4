#!/bin/bash
# Gaia DR4 RV value-added catalogue (user, 2026-12-08; decisions: v1 for the stars computable from gaia_source, one orbit per star,
# published RV errors). gaia_dr4_rv_vac.py: 2 workers x 5 threads at nice 15 (the overnight bar search keeps priority); each worker waits
# for >= 40 % free memory before every file, so the bar chain's 35 % memory gate is never held shut for more than one file; the memory
# guard pauses the workers below 20 % free. Resumable (finished chunks are skipped). Then `finish` (verification + manifest).
#   nohup caffeinate -i -s bash run_gaia_dr4_rv_vac.sh >> ~/mira_dr4_runs/gaia_dr4_rv_vac/run.log 2>&1 &
set -u -o pipefail
cd "$(dirname "$0")"
PY=${PYTHON:-$HOME/miniforge3/envs/astro312/bin/python}
export OMP_NUM_THREADS=5
echo "=== VAC start $(date '+%F %T') ==="
bash memory_guard.sh watch 'gaia_dr4_rv_vac.py' 20 35 &
pids=""
for w in 0 1; do
  nice -n 15 "$PY" -u gaia_dr4_rv_vac.py run --worker "$w" --nworkers 2 > /dev/null 2>&1 &
  pids="$pids $!"
done
fail=0
for p in $pids; do wait "$p" || fail=1; done
echo "=== workers finished $(date '+%F %T'), failures: $fail ==="
[ "$fail" -eq 0 ] && "$PY" -u gaia_dr4_rv_vac.py finish
echo "=== VAC end $(date '+%F %T') ==="
