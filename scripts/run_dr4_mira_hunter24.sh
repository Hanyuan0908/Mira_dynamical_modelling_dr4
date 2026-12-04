#!/bin/bash
# DR4 Miras in the Hunter+24 family, to see whether Sormani+22's result holds (user, 2026-12-04: "build library using
# Hunter+24 potential in parallel. See if we get the same result"). Identical to the Sormani+22 DR4 run except the family
# (galaxy mw, build_mw_potential.py; its MW_baryon_axi.ini checked exactly axisymmetric, max/min over azimuth 1.0000 at
# R 2-4): the same 832-point design and box (results/gaia_dr4_mira_lmcw0686_sormani22/design.csv + design_box.json), the
# same mock (all 41,107 stars integrated), 50 Myr, sfratio K = 10, scheme B. Then, as for Sormani+22 today:
#   1. log P <= 2.6 (34,990 stars), plain library, geo20 and 0.3 kpc rings with one |z| < 2 layer: re-score, T1 at the
#      sub-sample's best point (41 jitter integrations), posteriors at T1, corners, 3-subset convergence;
#   2. the same with the four-fold symmetrised library (rescore_symmetrized.py), after the Sormani+22 symmetrised run has
#      finished (memory: ~5 GB per symmetrised worker).
# Memory guard: wait_for_memory before every parallel step; a watchdog runs beside it.
#   caffeinate -i -s bash run_dr4_mira_hunter24.sh > ~/mira_dr4_runs/gaia_dr4_mira_lmcw0686_hunter24.log 2>&1
# NEVER edit this file while it runs.
set -u
cd "$(dirname "$0")"
source ./memory_guard.sh
PY=${PYTHON:-$HOME/miniforge3/envs/astro312/bin/python}
export MIRA_DR4_RUNS=${MIRA_DR4_RUNS:-$HOME/mira_dr4_runs}
RUN=gaia_dr4_mira_lmcw0686_hunter24; CASE=dr4_mira_lmcw_h24; GAL=mw
MOCK=gaia_dr4_mira_lmcw0686_observed_R8.hdf5
DESIGN=results/gaia_dr4_mira_lmcw0686_sormani22/design.csv
WORKERS=${WORKERS:-2}; THREADS=${THREADS:-4}; RS_WORKERS=${RS_WORKERS:-4}; SYM_WORKERS=${SYM_WORKERS:-2}
TAGK=logp_le_2p6; MASK=results/dr4_mira_masks/gaia_dr4_mira_lmcw0686_observed_R8__${TAGK}.npy
B=fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024
N=$(( $(wc -l < "../$DESIGN") - 1 ))
LOGS=$MIRA_DR4_RUNS/$RUN/logs; mkdir -p "$LOGS" ../results/$RUN
cp ../results/gaia_dr4_mira_lmcw0686_sormani22/design_box.json ../results/$RUN/

echo "=== $RUN: search, $N points, $WORKERS workers x $THREADS threads  $(date '+%F %T') ==="
wait_for_memory 35
pids=""; w=0
while [ "$w" -lt "$WORKERS" ]; do
  OMP_NUM_THREADS=$THREADS "$PY" -W ignore test2b_qmc_distance_error_run.py --mock "$MOCK" --run "$RUN" --galaxy "$GAL" \
    --design "$DESIGN" --cadence-step 2 --stride "$WORKERS" --offset "$w" > "$LOGS/search_w$w.log" 2>&1 &
  pids="$pids $!"; w=$(( w + 1 ))
done
for p in $pids; do wait "$p"; done
n=$(ls "$MIRA_DR4_RUNS/$RUN" | grep -cE "^traj_[0-9]+\.npy$")
echo "search: $n/$N trajectories"
if [ "$n" -ne "$N" ]; then echo "FAILED search"; grep -h -E "Error|Trace" "$LOGS"/search_w*.log | head -5; exit 1; fi
"$PY" -W ignore test2b_qmc_distance_error_run.py --mock "$MOCK" --run "$RUN" --galaxy "$GAL" --design "$DESIGN" --cadence-step 2 --merge | tail -1

for spec in "0.3 2 2 geo20" "0.3 2 2 none"; do
  set -- $spec; RW=$1; ZM=$2; LW=$3; SCH=$4
  SCHARG=(); [ "$SCH" != none ] && SCHARG=(--ring-scheme "$SCH")
  TAG=$("$PY" -c "import test1_nbody_qmc_focused_fourier_stars as fs; print(fs.set_grid($RW, $ZM, $LW, None if '$SCH' == 'none' else '$SCH'))")
  echo "=== $TAGK plain re-score, grid $TAG $(date '+%T') ==="
  wait_for_memory 35
  pids=""; w=0
  while [ "$w" -lt "$RS_WORKERS" ]; do
    OMP_NUM_THREADS=1 "$PY" -W ignore rescore_empirical_selection.py --run "$RUN" --estimator ratio --n-draw 10 --cadence-step 1 \
      --ring-width "$RW" --z-max "$ZM" --layer-width "$LW" ${SCHARG[@]+"${SCHARG[@]}"} --keep "$MASK" --keep-tag "$TAGK" \
      --stride "$RS_WORKERS" --offset "$w" > "$LOGS/rescore${TAG}_${TAGK}_w$w.log" 2>&1 &
    pids="$pids $!"; w=$(( w + 1 ))
  done
  for p in $pids; do wait "$p"; done
  n=$(ls "$MIRA_DR4_RUNS/$RUN" | grep -cE "^sfratio${TAG}_${TAGK}_[0-9]+\.npz$")
  echo "$TAG: $n/$N re-scored"
  if [ "$n" -ne "$N" ]; then echo "FAILED re-score $TAG"; exit 1; fi
  "$PY" -W ignore rescore_empirical_selection.py --run "$RUN" --estimator ratio --n-draw 10 --cadence-step 1 \
    --ring-width "$RW" --z-max "$ZM" --layer-width "$LW" ${SCHARG[@]+"${SCHARG[@]}"} --keep "$MASK" --keep-tag "$TAGK" --merge | tail -1
done
cp ../results/$RUN/design_box.json ../results/${RUN}_${TAGK}/
BEST=$("$PY" -c "import pandas as pd; e = pd.read_csv('../results/${RUN}_${TAGK}/evals.csv'); print(int(e.loc[e['chi2_${B}_sfratio_geo20_z2_dz2_${TAGK}'].idxmin(), 'idx'])))")
[ -n "$BEST" ] || { echo "FAILED to find the best point"; exit 1; }
echo "best point of the $TAGK sub-sample on geo20: idx $BEST"

echo "=== T1, plain (41 jitter integrations at idx $BEST) $(date '+%T') ==="
OMP_NUM_THREADS=6 "$PY" -W ignore chi2_jitter_per_grid.py --case "$CASE" --n 40 --keep "$MASK" --keep-tag "$TAGK" \
  --only-tags _geo20_z2_dz2 _r0.3_z2_dz2 --best-idx "$BEST" > "$LOGS/T1_${TAGK}.log" 2>&1 || { echo "FAILED T1"; tail -3 "$LOGS/T1_${TAGK}.log"; exit 1; }
grep "^grid" "$LOGS/T1_${TAGK}.log"
echo "=== posteriors at T1, plain $(date '+%T') ==="
OMP_NUM_THREADS=4 "$PY" -W ignore compare_grid_strategies.py --run "${RUN}_${TAGK}" --case "${CASE}_${TAGK}" --suffix "_${TAGK}" \
  > "$LOGS/posteriors_${TAGK}.log" 2>&1 || { echo "FAILED posteriors"; tail -3 "$LOGS/posteriors_${TAGK}.log"; exit 1; }
grep -v "^missing" "$LOGS/posteriors_${TAGK}.log" | head -6
"$PY" -W ignore plot_corner_by_grid.py --run "${RUN}_${TAGK}" \
  --label "Gaia DR4 Miras, log P ≤ 2.6 (34,990), Hunter+24, 832 points, T1" > "$LOGS/corners_${TAGK}.log" 2>&1 || echo "FAILED corners"
OMP_NUM_THREADS=4 "$PY" -W ignore evaluate_posterior_convergence.py --run "${RUN}_${TAGK}" --case "${CASE}_${TAGK}" --suffix "_${TAGK}" \
  --grids _geo20_z2_dz2 _r0.3_z2_dz2 --n-sub 3 > "$LOGS/convergence_${TAGK}.log" 2>&1
tail -6 "$LOGS/convergence_${TAGK}.log"
echo "=== plain part done $(date '+%F %T') ==="

echo "=== waiting for the Sormani+22 symmetrised run to finish $(date '+%T') ==="
while pgrep -f "rescore_symmetrized.py --run gaia_dr4_mira_lmcw0686_sormani22 " > /dev/null; do sleep 60; done
SFX=_sym4_${TAGK}
COMMON=(--run "$RUN" --grids 0.3,2,2,geo20 0.3,2,2,none --keep "$MASK" --keep-tag "$TAGK")
echo "=== T1, symmetrised $(date '+%T') ==="
wait_for_memory 35
OMP_NUM_THREADS=2 "$PY" -W ignore rescore_symmetrized.py "${COMMON[@]}" --jitter "$CASE" --best-idx "$BEST" > "$LOGS/T1${SFX}.log" 2>&1 \
  || { echo "FAILED T1 sym"; tail -3 "$LOGS/T1${SFX}.log"; exit 1; }
grep "^T1" "$LOGS/T1${SFX}.log"
echo "=== symmetrised re-score, $SYM_WORKERS workers $(date '+%T') ==="
wait_for_memory 35
pids=""; w=0
while [ "$w" -lt "$SYM_WORKERS" ]; do
  OMP_NUM_THREADS=1 "$PY" -W ignore rescore_symmetrized.py "${COMMON[@]}" --stride "$SYM_WORKERS" --offset "$w" > "$LOGS/sym_w$w.log" 2>&1 &
  pids="$pids $!"; w=$(( w + 1 ))
done
for p in $pids; do wait "$p"; done
n=$(ls "$MIRA_DR4_RUNS/$RUN" | grep -cE "^sym4_${TAGK}_[0-9]+\.npz$")
echo "symmetrised: $n/$N"
if [ "$n" -ne "$N" ]; then echo "FAILED symmetrised re-score"; exit 1; fi
"$PY" -W ignore rescore_symmetrized.py "${COMMON[@]}" --merge | tail -1
OMP_NUM_THREADS=4 "$PY" -W ignore compare_grid_strategies.py --run "${RUN}_${TAGK}_sym4" --case "${CASE}${SFX}" --suffix "$SFX" \
  > "$LOGS/posteriors${SFX}.log" 2>&1 || { echo "FAILED posteriors sym"; tail -3 "$LOGS/posteriors${SFX}.log"; exit 1; }
grep -v "^missing" "$LOGS/posteriors${SFX}.log" | head -6
"$PY" -W ignore plot_corner_by_grid.py --run "${RUN}_${TAGK}_sym4" \
  --label "Gaia DR4 Miras, log P ≤ 2.6 (34,990), 4-fold symmetrised library, Hunter+24, 832 points, T1" > "$LOGS/corners${SFX}.log" 2>&1 || echo "FAILED corners sym"
OMP_NUM_THREADS=4 "$PY" -W ignore evaluate_posterior_convergence.py --run "${RUN}_${TAGK}_sym4" --case "${CASE}${SFX}" --suffix "$SFX" \
  --grids _geo20_z2_dz2 _r0.3_z2_dz2 --n-sub 3 > "$LOGS/convergence${SFX}.log" 2>&1
tail -6 "$LOGS/convergence${SFX}.log"
echo "ALL DONE $(date '+%F %T')"
