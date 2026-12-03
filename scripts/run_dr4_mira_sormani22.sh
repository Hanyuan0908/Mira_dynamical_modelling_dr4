#!/bin/bash
# Gaia DR4 Mira libraries on the OSARG 384-point design first (user, 2026-12-03: "stick to this grid to see a preliminary
# result, then see whether to change or improve the grid"). The OSARG pipeline unchanged (run_osarg_sormani22_local.sh:
# search at 50 Myr, sfratio re-score K = 10 on the default grid, emulator) in the Sormani+22 family, then the geo20
# |z| < 2 re-score and emulator, T1 per grid (chi2_jitter_per_grid.py), posteriors at T1 (compare_grid_strategies.py)
# and corner plots. 2026-12-03 (night): restarted from scratch on the LMC Wesenheit-0.686 catalogue (user); the Sanders
# 2023 MW-relation libraries were deleted.
set -u
cd "$(dirname "$0")"
PY=${PYTHON:-$HOME/miniforge3/envs/astro312/bin/python}
export MIRA_DR4_RUNS=${MIRA_DR4_RUNS:-$HOME/mira_dr4_runs}
export RUN=gaia_dr4_mira_lmcw0686_sormani22 MOCK=gaia_dr4_mira_lmcw0686_observed_R8.hdf5
export DESIGN=results/osarg_zhang2024_mw_hunter24/design.csv
export THREADS=${THREADS:-5} WORKERS=${WORKERS:-2} RS_WORKERS=${RS_WORKERS:-6}
CASE=dr4_mira_lmcw_s22
B=fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024
mkdir -p ../results/$RUN && cp ../results/osarg_zhang2024_mw_hunter24/design_box.json ../results/$RUN/
echo "=== $RUN: $(date '+%F %T'); $WORKERS workers x $THREADS threads ==="
bash run_osarg_sormani22_local.sh || { echo "FAILED in the OSARG chain"; exit 1; }
LOGS=$MIRA_DR4_RUNS/$RUN/logs
echo "=== geo20 re-score $(date '+%F %T') ==="
pids=""; w=0
while [ "$w" -lt "$RS_WORKERS" ]; do
  OMP_NUM_THREADS=1 "$PY" -W ignore rescore_empirical_selection.py --run "$RUN" --estimator ratio --n-draw 10 \
    --cadence-step 1 --ring-scheme geo20 --z-max 2 --layer-width 2 --stride "$RS_WORKERS" --offset "$w" > "$LOGS/rescore_geo20_w$w.log" 2>&1 &
  pids="$pids $!"; w=$(( w + 1 ))
done
for p in $pids; do wait "$p"; done
"$PY" -W ignore rescore_empirical_selection.py --run "$RUN" --estimator ratio --n-draw 10 --cadence-step 1 \
  --ring-scheme geo20 --z-max 2 --layer-width 2 --merge | tail -1
OMP_NUM_THREADS=8 "$PY" -W ignore test1_gp_emulator.py --run "$RUN" --column "logLs_${B}_sfratio_geo20_z2_dz2" --loo-top 32 \
  > "$LOGS/emulator_geo20.log" 2>&1 || { echo "FAILED geo20 emulator"; tail -3 "$LOGS/emulator_geo20.log"; exit 1; }
echo "=== T1 per grid $(date '+%F %T') ==="
OMP_NUM_THREADS=8 "$PY" -W ignore chi2_jitter_per_grid.py --case "$CASE" --n 40 > "$LOGS/T1.log" 2>&1 \
  || { echo "FAILED T1"; tail -3 "$LOGS/T1.log"; exit 1; }
tail -4 "$LOGS/T1.log"
echo "=== posteriors at T1 $(date '+%F %T') ==="
OMP_NUM_THREADS=8 "$PY" -W ignore compare_grid_strategies.py --run "$RUN" --case "$CASE" > "$LOGS/posteriors.log" 2>&1 \
  || { echo "FAILED posteriors"; tail -3 "$LOGS/posteriors.log"; exit 1; }
tail -6 "$LOGS/posteriors.log"
"$PY" -W ignore plot_corner_by_grid.py --run "$RUN" --label "Gaia DR4 Miras (LMC W 0.686 distances), Sormani+22, T1" > "$LOGS/corners.log" 2>&1 \
  || { echo "FAILED corner plots"; tail -3 "$LOGS/corners.log"; }
echo "ALL DONE $(date '+%F %T'); size: $(du -sh $MIRA_DR4_RUNS/$RUN | cut -f1)"
