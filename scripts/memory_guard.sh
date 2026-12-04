#!/bin/bash
# Memory guard (user, 2026-12-04: "You used too much memory ... Remember to have a memory guard").
#
# Two uses:
#  1. WATCHDOG for jobs already running:
#       bash memory_guard.sh watch "<regex of my processes' command lines>" [LOW] [HIGH]
#     Every 15 s reads macOS memory_pressure's "System-wide memory free percentage" and the kernel pressure level
#     (kern.memorystatus_vm_pressure_level: 1 normal, 2 warning, 4 critical). If free% < LOW (default 20) or the level
#     is critical: SIGSTOP every matching process (they keep their work; nothing is lost) and log it. When free% > HIGH
#     (default 35) and the level is below critical again: SIGCONT them. Exits once no process has matched for 2 minutes.
#     Swap "free" is NOT used: macOS adds swap files on demand, so it is not a limit. Log: ~/mira_dr4_runs/memory_guard.log
#     Only astro312 python processes are matched (the regex is anchored to that interpreter), never shells or this guard.
#  Sizing (measured 2026-12-04, top MEM incl. compressed): one rescore_empirical_selection.py worker on the 41k-star DR4
#  libraries holds ~1.25 GB, so 6 workers ~7.5 GB. Laptop: 24 GB RAM shared with other sessions -> at most ONE re-score
#  chain of <= 6 workers at a time, and nothing else heavy beside it.
#  2. GATE before starting a worker, in a chain script:
#       source memory_guard.sh; wait_for_memory [MIN_FREE_PCT]   # blocks until free% >= MIN (default 35)
# Only processes matching the regex are touched -- never other sessions' jobs.
LOG=${MEMORY_GUARD_LOG:-$HOME/mira_dr4_runs/memory_guard.log}

free_pct() { memory_pressure 2>/dev/null | awk -F': ' '/System-wide memory free percentage/ {gsub("%","",$2); print int($2)}'; }
level() { sysctl -n kern.memorystatus_vm_pressure_level 2>/dev/null || echo 1; }
PYPRE="^$HOME/miniforge3/envs/astro312/bin/python.*"

wait_for_memory() {
  local min=${1:-35} f
  while :; do
    f=$(free_pct)
    [ -n "$f" ] && [ "$f" -ge "$min" ] && [ "$(level)" -lt 4 ] && return 0
    echo "$(date '+%F %T') gate: free ${f}% (min ${min}%), pressure level $(level); waiting" >> "$LOG"
    sleep 30
  done
}

watch() {
  local pat="${PYPRE}($1)" low=${2:-20} high=${3:-35} idle=0 stopped=0 f l pids
  echo "$(date '+%F %T') watchdog start: pattern '$pat', pause below ${low}% free or at critical pressure, resume above ${high}%" >> "$LOG"
  while [ "$idle" -lt 8 ]; do
    pids=$(pgrep -f "$pat" | tr '\n' ' ')
    if [ -z "${pids// /}" ]; then idle=$((idle + 1)); sleep 15; continue; fi
    idle=0; f=$(free_pct); l=$(level)
    if [ "$stopped" -eq 0 ] && { [ "${f:-100}" -lt "$low" ] || [ "$l" -ge 4 ]; }; then
      kill -STOP $pids 2>/dev/null; stopped=1
      echo "$(date '+%F %T') PAUSED ($f% free, pressure level $l): $pids" >> "$LOG"
    elif [ "$stopped" -eq 1 ] && [ "${f:-0}" -gt "$high" ] && [ "$l" -lt 4 ]; then
      kill -CONT $pids 2>/dev/null; stopped=0
      echo "$(date '+%F %T') resumed ($f% free, pressure level $l): $pids" >> "$LOG"
    fi
    sleep 15
  done
  [ "$stopped" -eq 1 ] && kill -CONT $(pgrep -f "$pat") 2>/dev/null
  echo "$(date '+%F %T') watchdog exit (no matching process for 2 min)" >> "$LOG"
}

if [ "${BASH_SOURCE[0]}" = "$0" ]; then
  case "${1:-}" in
    watch) shift; watch "$@" ;;
    *) echo "usage: bash memory_guard.sh watch '<regex>' [LOW] [HIGH]   |   source it and call wait_for_memory [MIN]"; exit 1 ;;
  esac
fi
