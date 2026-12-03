#!/bin/bash
# Gaia DR4 Mira orbit libraries (user, 2026-12-03): the OSARG pipeline unchanged (run_osarg_sormani22_local.sh: search at
# 50 Myr, sfratio re-score K = 10 on the default grid, emulator), in the Sormani+22 family on the wide-box design
# (1,374 points: Omega 15-45, phi_b 20-30, S 0.4-1.7, bar_frac 0.1-2), then the geo20 |z| < 2 re-score and emulator.
# Rotation conventions checked first: check_dr4_mira_rotation_directions.py (PROGRESS 2026-12-03).
# Outputs: $MIRA_DR4_RUNS/gaia_dr4_mira_sormani22_widebar/ (laptop disk), results/gaia_dr4_mira_sormani22_widebar/.
set -u
cd "$(dirname "$0")"
PY=${PYTHON:-$HOME/miniforge3/envs/astro312/bin/python}
export MIRA_DR4_RUNS=${MIRA_DR4_RUNS:-$HOME/mira_dr4_runs}
export RUN=gaia_dr4_mira_sormani22_widebar MOCK=gaia_dr4_mira_observed_R8.hdf5
export DESIGN=results/osarg_zhang2024_sormani22_widebar/design.csv
export THREADS=${THREADS:-5} WORKERS=${WORKERS:-2} RS_WORKERS=${RS_WORKERS:-6}
B=fourier_stars_R0to6_vR_sigR_sigphi_m24_vphi_m024
mkdir -p ../results/$RUN && cp ../results/osarg_zhang2024_sormani22_widebar/design_box.json ../results/$RUN/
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
echo "ALL DONE $(date '+%F %T'); size: $(du -sh $MIRA_DR4_RUNS/$RUN | cut -f1)"
