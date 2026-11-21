#!/bin/sh
# Watches free memory while this project's heavy jobs run and stops THEM, and only them, if the
# machine starts to struggle. It matches on our own script paths, so another project's processes are
# never touched. Two consecutive low samples are required, so a momentary dip does not kill a run.
#
# Usage: sh scratchpad/memory_watchdog.sh <free-percent-floor> <log>
FLOOR=${1:-10}
LOG=${2:-scratchpad/watchdog.log}
OURS='notebooks/F_science/scripts/(paired_cv|identifiability|paired_train|paired_train_pg|chaperone_rescore)[.]py'
low=0
echo "watchdog started $(date '+%H:%M:%S'), floor ${FLOOR}% free" >> "$LOG"
while :; do
  pids=$(pgrep -f "$OURS" 2>/dev/null)
  [ -z "$pids" ] && { echo "$(date '+%H:%M:%S') no job of ours is running; watchdog exits" >> "$LOG"; exit 0; }
  free=$(memory_pressure 2>/dev/null | awk -F': ' '/free percentage/ {gsub(/%/,"",$2); print $2}')
  [ -z "$free" ] && free=100
  swap=$(sysctl -n vm.swapusage | awk '{gsub(/M/,"",$NF); print $NF}')
  echo "$(date '+%H:%M:%S') free ${free}%  swap_free ${swap}M  pids $(echo $pids | tr '\n' ' ')" >> "$LOG"
  if [ "$free" -lt "$FLOOR" ]; then
    low=$((low + 1))
    if [ "$low" -ge 2 ]; then
      echo "$(date '+%H:%M:%S') STOPPING our jobs: free ${free}% below ${FLOOR}% twice running" >> "$LOG"
      for p in $pids; do kill "$p" 2>/dev/null; done
      exit 1
    fi
  else
    low=0
  fi
  sleep 30
done
