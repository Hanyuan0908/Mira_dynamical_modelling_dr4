#!/bin/bash
# Which Fourier grid is the best strategy? Five more grids on the 25 G < 16 re-run libraries (user, 2026-12-01).
# No new orbits: the saved libraries (runs/test2_<g>_sf_12p5pct_g16_axifix/traj_NNN.npy) are re-scored on each grid
# exactly as the pipeline does (rescore_empirical_selection.py: sfratio, K = 10, scheme B), then each grid's
# posterior is taken at its own T1 (compare_grid_strategies.py) and drawn as a full corner plot.
#   _r0.5_z2_dz2  0.5 kpc rings, one layer |z| < 2        _r0.5_z2  0.5 kpc rings, |z| 0-1, 1-2
#   _r0.3_z2_dz2  0.3 kpc rings, one layer |z| < 2        _r0.3_z2  0.3 kpc rings, |z| 0-1, 1-2
#   _geo20_z2     geometric 20 rings, |z| 0-1, 1-2
# (already done in the re-run: default = 0.3 kpc rings, 3 layers |z| < 3; _geo20_z2_dz2 = geometric, one layer |z| < 2).
# T1 of the first four and of _geo20_z2 is already in results/chi2_jitter_per_grid_<case>.csv (the re-run's T1 step
# scored ten grids); _r0.3_z2 is new and is scored here from the saved jitter trajectories (runs/jitter_traj_<case>).
# Order: grid by grid (each grid's suite result as soon as it is done; markers grid<tag>.done in the log folder).
# Usage: MIRA_DR4_RUNS=<drive>/runs [WORKERS=12] bash run_test2_g16_grid_strategies.sh [galaxy ...]
set -u
cd "$(dirname "$0")"
PY=${PY:-$HOME/miniforge3/envs/astro312/bin/python}
W=${WORKERS:-12}         # 18 left only 4 GB of 30 GB free (2026-12-01)
: "${MIRA_DR4_RUNS:?set MIRA_DR4_RUNS to the runs folder on the drive}"
LOG=$MIRA_DR4_RUNS/logs_test2_g16_grids
mkdir -p "$LOG"
B=fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024
GALS=${*:-"nbody nbody_t2 nbody_t2.375 nbody_t2.625 nbody_t3 nbody_t3.375 nbody_t3.625 nbody_t4 nbody_t4.5 nbody_t5 nbody_t5.5 nbody_t6.25 au5 au9 au10 au12 au14 au17 au18 au20 au22 au24 au26 au27 au28"}
GRIDS="_r0.5_z2_dz2 _r0.5_z2 _r0.3_z2_dz2 _r0.3_z2 _geo20_z2"

short() { case "$1" in nbody) echo t7 ;; nbody_*) echo "${1#nbody_}" ;; *) echo "$1" ;; esac; }
gargs() { case "$1" in
  _r0.5_z2_dz2) echo "--ring-width 0.5 --z-max 2 --layer-width 2" ;;
  _r0.5_z2)     echo "--ring-width 0.5 --z-max 2 --layer-width 1" ;;
  _r0.3_z2_dz2) echo "--ring-width 0.3 --z-max 2 --layer-width 2" ;;
  _r0.3_z2)     echo "--ring-width 0.3 --z-max 2 --layer-width 1" ;;
  _geo20_z2)    echo "--ring-scheme geo20 --z-max 2 --layer-width 1" ;;
esac; }
truth() {
  case "$1" in
    nbody*) $PY -c "
import numpy as np, pandas as pd
from galaxies import galaxy
t = galaxy('$1')['time']
tab = pd.read_csv('../mock/Nbody/bar_strength_and_pattern_speed.csv')
print(float(tab.loc[np.isclose(tab.snap_time, t), 'pattern_speed_fd'].iloc[0]))" ;;
    *) $PY -c "import json; print(json.load(open('../results/$2/run_meta.json'))['omega_truth'])" ;;
  esac
}

echo "=== grid strategies: ${GALS}; grids ${GRIDS}; ${W} rescore workers; $(date '+%F %T') ===" | tee -a "$LOG/queue.log"

# A. T1 of the new grid (_r0.3_z2), six galaxies at a time, from the saved jitter trajectories
n=0
for g in $GALS; do
  csv=../results/chi2_jitter_per_grid_${g}_g16_axifix.csv
  if grep -q "^_r0.3_z2," "$csv" 2>/dev/null; then continue; fi
  OMP_NUM_THREADS=3 $PY -W ignore chi2_jitter_per_grid.py --case "${g}_g16_axifix" --n 40 --only-tags _r0.3_z2 \
    > "$LOG/${g}_T1_r0.3_z2.log" 2>&1 &
  n=$(( n + 1 ))
  if [ $(( n % 6 )) -eq 0 ]; then wait; fi
done
wait
echo "T1 of _r0.3_z2 done $(date '+%F %T')" | tee -a "$LOG/queue.log"
for g in $GALS; do grep "grid _r0.3_z2" "$LOG/${g}_T1_r0.3_z2.log" 2>/dev/null | sed "s/^/    $g /"; done | tee -a "$LOG/queue.log"

# B. grid by grid (user, 2026-12-01: each grid's suite result as soon as it is done): every galaxy is re-scored on
# the grid; then, in the background while the next grid re-scores, the posteriors of all galaxies on every grid scored
# so far (compare_grid_strategies.py, 5 at a time) and the suite summary (summarise_grid_strategies_suite.py).
# compare reads evals.csv only at its start, galaxies in the same order as the next grid's merges, which come
# ~7 min apart, so they do not collide.
for tag in $GRIDS; do
  echo "########## grid $tag  $(date '+%F %T')" | tee -a "$LOG/queue.log"
  for g in $GALS; do
    RUN=test2_$(short "$g")_sf_12p5pct_g16_axifix
    if head -1 "../results/$RUN/evals.csv" | grep -q "chi2_${B}_sfratio${tag},\|chi2_${B}_sfratio${tag}\$"; then
      echo "    $g already scored" | tee -a "$LOG/queue.log"; continue
    fi
    pids=""
    for w in $(seq 0 $(( W - 1 ))); do
      OMP_NUM_THREADS=1 $PY -W ignore rescore_empirical_selection.py --run "$RUN" --estimator ratio --n-draw 10 \
        $(gargs "$tag") --stride "$W" --offset "$w" > "$LOG/${RUN}${tag}_w${w}.log" 2>&1 &
      pids="$pids $!"
    done
    for p in $pids; do wait "$p"; done
    OMP_NUM_THREADS=1 $PY -W ignore rescore_empirical_selection.py --run "$RUN" --estimator ratio --n-draw 10 \
      $(gargs "$tag") --merge > "$LOG/${RUN}${tag}_merge.log" 2>&1
    echo "    $g: $(/usr/bin/tail -n 1 "$LOG/${RUN}${tag}_merge.log")  $(date '+%T')" | tee -a "$LOG/queue.log"
  done
  ( n=0
    for g in $GALS; do
      RUN=test2_$(short "$g")_sf_12p5pct_g16_axifix
      OM=$(truth "$g" "$RUN")
      OMP_NUM_THREADS=2 $PY -W ignore compare_grid_strategies.py --run "$RUN" --case "${g}_g16_axifix" --truth "$OM" 27 1 1 \
        > "$LOG/${RUN}_posteriors_all_grids.log" 2>&1 &
      n=$(( n + 1 )); if [ $(( n % 5 )) -eq 0 ]; then wait; fi
    done
    wait
    OMP_NUM_THREADS=2 $PY -W ignore summarise_grid_strategies_suite.py > "$LOG/suite_summary_after${tag}.log" 2>&1
    echo "    grid $tag: posteriors of all galaxies and the suite summary done $(date '+%F %T')" >> "$LOG/queue.log"
    touch "$LOG/grid${tag}.done" ) &
done
wait

# C. full corner plots of every grid, four galaxies at a time
n=0
for g in $GALS; do
  RUN=test2_$(short "$g")_sf_12p5pct_g16_axifix
  OM=$(truth "$g" "$RUN")
  OMP_NUM_THREADS=2 $PY -W ignore plot_corner_by_grid.py --run "$RUN" --truth "$OM" 27 1 1 \
    --label "$(short "$g") G < 16 mock (36k), 12.5% distance error, own family (axi fixed)" \
    > "$LOG/${RUN}_corners_all_grids.log" 2>&1 &
  n=$(( n + 1 )); if [ $(( n % 4 )) -eq 0 ]; then wait; fi
done
wait
echo "=== all done $(date '+%F %T') ===" | tee -a "$LOG/queue.log"
touch "$LOG/grids.done"
