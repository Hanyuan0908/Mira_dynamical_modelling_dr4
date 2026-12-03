#!/bin/bash
# Wide-box extension of the DR4 Mira libraries (LMC Wesenheit-0.686 catalogue), launched ONLY if
# evaluate_posterior_convergence.py flags an S or bar_frac edge on the 384-point run (overnight plan, user 2026-12-03).
# The wide-box design (results/osarg_zhang2024_sormani22_widebar/design.csv, 1,374 points) has idx 0-383 identical to
# the 384-point OSARG design, so those points are hard-linked in (orbits, Fourier and re-score files) and only the 990
# new points are integrated. Then: default-grid re-score, emulator, geo20 re-score, emulator, T1, posteriors, corners.
set -u
cd "$(dirname "$0")"
PY=${PYTHON:-$HOME/miniforge3/envs/astro312/bin/python}
export MIRA_DR4_RUNS=${MIRA_DR4_RUNS:-$HOME/mira_dr4_runs}
SRC=gaia_dr4_mira_lmcw0686_sormani22
export RUN=gaia_dr4_mira_lmcw0686_sormani22_widebar MOCK=gaia_dr4_mira_lmcw0686_observed_R8.hdf5
export DESIGN=results/osarg_zhang2024_sormani22_widebar/design.csv
export THREADS=${THREADS:-5} WORKERS=${WORKERS:-2} RS_WORKERS=${RS_WORKERS:-6}
CASE=dr4_mira_lmcw_s22w
B=fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024
mkdir -p "$MIRA_DR4_RUNS/$RUN" ../results/$RUN
cp ../results/osarg_zhang2024_sormani22_widebar/design_box.json ../results/$RUN/
n=0
for f in "$MIRA_DR4_RUNS/$SRC"/traj_*.npy "$MIRA_DR4_RUNS/$SRC"/fourier_*.npz "$MIRA_DR4_RUNS/$SRC"/sfratio*.npz; do
  [ -f "$f" ] || continue
  [ -e "$MIRA_DR4_RUNS/$RUN/$(basename "$f")" ] || { ln "$f" "$MIRA_DR4_RUNS/$RUN/"; n=$((n + 1)); }
done
echo "=== $RUN: hard-linked $n files from $SRC; $(date '+%F %T') ==="
bash run_osarg_sormani22_local.sh || { echo "FAILED in the OSARG chain"; exit 1; }
LOGS=$MIRA_DR4_RUNS/$RUN/logs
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
  > "$LOGS/emulator_geo20.log" 2>&1 || { echo "FAILED geo20 emulator"; exit 1; }
OMP_NUM_THREADS=8 "$PY" -W ignore chi2_jitter_per_grid.py --case "$CASE" --n 40 > "$LOGS/T1.log" 2>&1 || { echo "FAILED T1"; exit 1; }
OMP_NUM_THREADS=8 "$PY" -W ignore compare_grid_strategies.py --run "$RUN" --case "$CASE" > "$LOGS/posteriors.log" 2>&1 \
  || { echo "FAILED posteriors"; exit 1; }
tail -6 "$LOGS/posteriors.log"
"$PY" -W ignore plot_corner_by_grid.py --run "$RUN" --label "Gaia DR4 Miras (LMC W 0.686), Sormani+22, wide box, T1" > "$LOGS/corners.log" 2>&1
OMP_NUM_THREADS=2 "$PY" -W ignore evaluate_posterior_convergence.py --run "$RUN" --case "$CASE" > "$LOGS/convergence.log" 2>&1
tail -8 "$LOGS/convergence.log"
echo "ALL DONE $(date '+%F %T'); size: $(du -sh $MIRA_DR4_RUNS/$RUN | cut -f1)"
