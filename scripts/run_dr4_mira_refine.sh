#!/bin/bash
# Overnight refinement of the DR4 Mira libraries (LMC Wesenheit-0.686 catalogue), 2026-12-04 (user: "keep yourself busy
# overnight if the emulator is not performing well and asking for other grid points"). The 384-point posteriors at T1
# triggered (evaluate_posterior_convergence.py): S at its upper edge (both grids) and geo20 not converged (no design point
# inside its 68% box; 75%-subset refits move Omega_b by up to 0.82 half-widths, width up to x3.2). The run's own design
# (results/<run>/design.csv) = the 384 OSARG points + 64 in an S slab 1.5-1.8 (same density) + 128 inside the posterior
# (Omega 31-41, phi 20-26, S 1.0-1.8, f 0.7-1.4). The 384 finished points are skipped; T1 is re-measured if the best
# point moved; then posteriors, corner plots and the convergence check again. 02:40: + 256 points in a bar_frac slab
# 0.25-0.5 (full Omega, phi, S 0.5-1.8): the default grid's slow mode (41% of the chain, Omega < 32, median bar_frac 0.67)
# runs into bar_frac 0.5 (13% of the chain below 0.6).
set -u
cd "$(dirname "$0")"
PY=${PYTHON:-$HOME/miniforge3/envs/astro312/bin/python}
export MIRA_DR4_RUNS=${MIRA_DR4_RUNS:-$HOME/mira_dr4_runs}
export RUN=gaia_dr4_mira_lmcw0686_sormani22 MOCK=gaia_dr4_mira_lmcw0686_observed_R8.hdf5
export DESIGN=results/gaia_dr4_mira_lmcw0686_sormani22/design.csv
export THREADS=${THREADS:-5} WORKERS=${WORKERS:-2} RS_WORKERS=${RS_WORKERS:-6}
CASE=dr4_mira_lmcw_s22
B=fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024
echo "=== refinement of $RUN to $(( $(wc -l < ../$DESIGN) - 1 )) points: $(date '+%F %T') ==="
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
moved=$("$PY" -c "
import pandas as pd
c = 'logLs_${B}_sfratio'
a = pd.read_csv('../results/$RUN/prelim384_evals.csv'); b = pd.read_csv('../results/$RUN/evals.csv')
ia, ib = int(a.loc[a[c].idxmax(), 'idx']), int(b.loc[b[c].idxmax(), 'idx'])
print('same' if ia == ib else f'moved {ia}->{ib}')")
echo "best point: $moved"
[ "$moved" = same ] || rm -rf "$MIRA_DR4_RUNS/jitter_traj_$CASE"
OMP_NUM_THREADS=8 "$PY" -W ignore chi2_jitter_per_grid.py --case "$CASE" --n 40 > "$LOGS/T1_refined.log" 2>&1 || { echo "FAILED T1"; exit 1; }
grep -E "^grid (default|_geo20_z2_dz2) " "$LOGS/T1_refined.log"
OMP_NUM_THREADS=8 "$PY" -W ignore compare_grid_strategies.py --run "$RUN" --case "$CASE" > "$LOGS/posteriors_refined.log" 2>&1 \
  || { echo "FAILED posteriors"; exit 1; }
"$PY" -W ignore plot_corner_by_grid.py --run "$RUN" --label "Gaia DR4 Miras (LMC W 0.686), Sormani+22, 832 points, T1" > "$LOGS/corners.log" 2>&1
OMP_NUM_THREADS=4 "$PY" -W ignore evaluate_posterior_convergence.py --run "$RUN" --case "$CASE" > "$LOGS/convergence_refined.log" 2>&1
tail -12 "$LOGS/convergence_refined.log"
echo "ALL DONE $(date '+%F %T'); size: $(du -sh $MIRA_DR4_RUNS/$RUN | cut -f1)"
