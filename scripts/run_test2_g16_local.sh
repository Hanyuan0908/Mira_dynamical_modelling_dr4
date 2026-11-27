#!/bin/bash
# Test 2 suite, 12.5% distance error, on G < 16 mocks with the corrected trial families
# (user, 2026-11-26; run on the Linux workstation, outputs on the portable drive).
#
# Same configuration as the 2026-11-05 pipeline: 257-point focused design with the Omega axis scaled by
# Omega_true / 26.02, sigma_DM 0.271, 50 Myr cadence (--cadence-step 2 at the search; the saved trajectories are
# already thinned, so the rescore gets NO --cadence-step), scheme B, sfratio, K = 10, default grid and geo20,
# T1 = sigma_1 per grid. Only the mock (G < 16, 36k expected stars; make_mock_selection.py --g-max 16 --n 36000)
# and the trial families (axi files rebuilt with mmax = 0, 2026-11-26) differ from the old 12p5pct runs.
#
# Two queues, meant to run at the same time:
#   search  for each galaxy: check_family guard (never rebuilds anything), WORKERS x THREADS search, merge, then a
#           marker file that the post queue waits for.
#   post    for each galaxy, once its search is done: rescore default grid and geo20 (sfratio, K = 10), merge,
#           sqrt(2N) emulator posteriors of both columns (for comparison with the old runs only), T1 per grid
#           (chi2_jitter_per_grid.py, 41 integrations at the best point), posteriors at T1 for each grid
#           (compare_grid_strategies.py; truth: N-body = the simulation table's finite-difference column,
#           Auriga = our own measurement in run_meta.json), and a full corner plot per grid at T1
#           (plot_corner_by_grid.py -> figures/corner_plots_by_grid/<run>/).
# Both are resumable: finished points, rescored points and jitter trajectories are skipped.
#
#   export MIRA_DR4_RUNS=/run/media/hanzhang/USB/hanyuan/projects/mira_dynamics_dr4/Mira_dynamical_modelling_dr4/runs
#   sh run_test2_g16_local.sh search [galaxy ...]      # default: all 25, t = 7 first (the pilot)
#   sh run_test2_g16_local.sh post   [galaxy ...]
# An Auriga galaxy whose G < 16 mock is missing gets it built if mock/au<N>_stars_mwframe.hdf5 is there; otherwise
# it is skipped (the search queue says so) and can be re-queued later.
set -u
cd "$(dirname "$0")"
MODE=${1:?search or post}
shift
PY=${PYTHON:-$HOME/miniforge3/envs/astro312/bin/python}
WORKERS=${WORKERS:-2}
THREADS=${THREADS:-10}
POST_THREADS=${POST_THREADS:-4}
RESCORE_WORKERS=${RESCORE_WORKERS:-3}
SIGMA=0.271
NEXP=36000
B=fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024
: "${MIRA_DR4_RUNS:?set MIRA_DR4_RUNS to the runs directory on the drive}"
LOG="$MIRA_DR4_RUNS/logs_test2_g16_axifix"
mkdir -p "$LOG"

# Order: t = 7 (the pilot), the other four snapshots whose component files were built on the cluster, then the seven
# intermediate snapshots (laptop-built components on the drive; the cluster ones can still be copied in before
# their turn), then the 13 Auriga galaxies (their star files must be on the drive by then).
GALS=${*:-"nbody nbody_t2 nbody_t3 nbody_t4 nbody_t5.5 nbody_t2.375 nbody_t2.625 nbody_t3.375 nbody_t3.625 nbody_t4.5 nbody_t5 nbody_t6.25 au5 au9 au10 au12 au14 au17 au18 au20 au22 au24 au26 au27 au28"}

short() { case "$1" in nbody) echo t7 ;; nbody_t*) echo "t${1#nbody_t}" ;; *) echo "$1" ;; esac; }
runname() { echo "test2_$(short "$1")_sf_12p5pct_g16_axifix"; }
mockname() { echo "${1}_mock_selection_g16_sigmaDM${SIGMA}_N$(( NEXP / 1000 ))k.hdf5"; }
stamp() { date '+%F %T'; }

search_one() {
  g=$1; RUN=$(runname "$g"); MOCK=$(mockname "$g")
  echo "########## search $RUN ($MOCK, galaxy $g)  $(stamp)"
  rm -f "$LOG/$RUN.post_skip"
  if [ -f "$LOG/$RUN.search_done" ]; then echo "    already done"; return; fi
  if [ ! -f "../mock/$MOCK" ]; then
    if [ -f "../mock/${g}_stars_mwframe.hdf5" ]; then
      echo "    building the G < 16 mock"
      $PY -W ignore make_mock_selection.py --galaxy "$g" --sigma-dm $SIGMA --g-max 16 --n $NEXP > "$LOG/${g}_mock.log" 2>&1 \
        || { echo "    ERROR: mock build failed (see $LOG/${g}_mock.log); skipping"; return; }
      tail -4 "$LOG/${g}_mock.log" | sed 's/^/    /'
    else
      echo "    SKIPPED: no ../mock/$MOCK and no ../mock/${g}_stars_mwframe.hdf5 to build it from"; return
    fi
  fi
  # guard only: the families were rebuilt and checked on 2026-11-26. Never rebuild components here.
  chk=$(OMP_NUM_THREADS=4 $PY -c "import potential_family as pf; print('check_family', pf.check_family('$g'))" 2>&1) \
    || { echo "    ERROR: check_family failed for $g; skipping"; echo "$chk" | tail -2; return; }
  echo "    $(echo "$chk" | tail -1)"
  pids=""; w=0
  while [ "$w" -lt "$WORKERS" ]; do
    OMP_NUM_THREADS=$THREADS $PY -W ignore test2b_qmc_distance_error_run.py --mock "$MOCK" --run "$RUN" --galaxy "$g" \
      --stride "$WORKERS" --offset "$w" --cadence-step 2 > "$LOG/${RUN}_search_w${w}.log" 2>&1 &
    pids="$pids $!"; w=$(( w + 1 ))
  done
  for pid in $pids; do wait "$pid"; done
  OMP_NUM_THREADS=$THREADS $PY -W ignore test2b_qmc_distance_error_run.py --mock "$MOCK" --run "$RUN" --galaxy "$g" \
    --cadence-step 2 --merge > "$LOG/${RUN}_search_merge.log" 2>&1
  n=$(ls "$MIRA_DR4_RUNS/$RUN"/fourier_*.npz 2>/dev/null | wc -l)
  echo "    $n design points scored  $(stamp)"
  [ "$n" -ge 257 ] && touch "$LOG/$RUN.search_done" || echo "    WARNING: incomplete search; not marked done"
}

rescore() {   # rescore <run> <extra args...>
  RUN=$1; shift; tag=$1; shift
  pids=""; w=0
  while [ "$w" -lt "$RESCORE_WORKERS" ]; do
    OMP_NUM_THREADS=1 $PY -W ignore rescore_empirical_selection.py --run "$RUN" --estimator ratio --n-draw 10 "$@" \
      --stride "$RESCORE_WORKERS" --offset "$w" > "$LOG/${RUN}_rescore${tag}_w${w}.log" 2>&1 &
    pids="$pids $!"; w=$(( w + 1 ))
  done
  for pid in $pids; do wait "$pid"; done
  OMP_NUM_THREADS=1 $PY -W ignore rescore_empirical_selection.py --run "$RUN" --estimator ratio --n-draw 10 "$@" --merge \
    > "$LOG/${RUN}_rescore${tag}_merge.log" 2>&1
  tail -2 "$LOG/${RUN}_rescore${tag}_merge.log" | sed 's/^/    /'
}

truth() {     # truth <galaxy> <run>: N-body fd column; Auriga our own measurement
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

post_one() {
  g=$1; RUN=$(runname "$g"); CASE="${g}_g16_axifix"
  echo "########## post $RUN  $(stamp)"
  while [ ! -f "$LOG/$RUN.search_done" ]; do
    if [ -f "$LOG/$RUN.post_skip" ]; then echo "    skipped"; return; fi
    sleep 120
  done
  echo "    search done; rescoring  $(stamp)"
  rescore "$RUN" ""
  rescore "$RUN" "_geo20" --ring-scheme geo20 --z-max 2 --layer-width 2
  for col in "logLs_${B}_sfratio" "logLs_${B}_sfratio_geo20_z2_dz2"; do
    OMP_NUM_THREADS=$POST_THREADS $PY -W ignore test1_gp_emulator.py --run "$RUN" --column "$col" --loo-top 32 \
      > "$LOG/${RUN}_emulator_${col#logLs_${B}_}.log" 2>&1 \
      && echo "    sqrt(2N) posterior ok: $col" || echo "    sqrt(2N) posterior FAILED: $col"
  done
  echo "    T1 (41 integrations + 10 grids)  $(stamp)"
  OMP_NUM_THREADS=$POST_THREADS $PY -W ignore chi2_jitter_per_grid.py --case "$CASE" --n 40 > "$LOG/${RUN}_T1.log" 2>&1 \
    || { echo "    ERROR: T1 failed (see $LOG/${RUN}_T1.log)"; return; }
  grep "^grid" "$LOG/${RUN}_T1.log" | sed 's/^/    /'
  OM=$(truth "$g" "$RUN")
  echo "    posteriors at T1, truth |Omega_b| = $OM  $(stamp)"
  OMP_NUM_THREADS=$POST_THREADS $PY -W ignore compare_grid_strategies.py --run "$RUN" --case "$CASE" --truth "$OM" 27 1 1 \
    > "$LOG/${RUN}_posterior_T1.log" 2>&1 || { echo "    ERROR: posterior at T1 failed (see $LOG/${RUN}_posterior_T1.log)"; return; }
  grep -v "^missing" "$LOG/${RUN}_posterior_T1.log" | sed 's/^/    /'
  $PY -W ignore plot_corner_by_grid.py --run "$RUN" --truth "$OM" 27 1 1 \
    --label "$(short "$g") G < 16 mock (36k), 12.5% distance error, own family (axi fixed)" 2>&1 | sed 's/^/    /'
  touch "$LOG/$RUN.post_done"
  echo "    done  $(stamp)"
}

echo "=== $MODE: $(echo $GALS | wc -w) galaxies; search $WORKERS x $THREADS threads; post $POST_THREADS threads, $RESCORE_WORKERS rescore workers; $(stamp) ==="
for g in $GALS; do
  if [ "$MODE" = search ]; then
    search_one "$g"
    [ -f "$LOG/$(runname "$g").search_done" ] || touch "$LOG/$(runname "$g").post_skip"
  else
    post_one "$g"
  fi
done
echo "=== $MODE all done $(stamp) ==="
