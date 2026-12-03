#!/bin/bash
# 15_cap_cores.sh -- keep the running ARACNe slots (07_slots.sh 2 35) on 50 cores
# without stopping anything: every second, each ARACNe java of this user is
# re-pinned (all threads) from its launch range to a smaller one
#   slot 1: 0-34 -> 0-24      slot 2: 35-69 -> 25-49
# Cores 50-72 stay free for the gene-set analysis (node limit 75 processors).
# Stop with: pkill -f 15_cap_cores.sh
while true; do
  for p in $(pgrep -u "$USER" -f "aracne.Aracne"); do
    a=$(taskset -cp "$p" 2>/dev/null | awk '{print $NF}') || continue
    case "$a" in
      0-34)  taskset -a -cp 0-24  "$p" >/dev/null 2>&1 ;;
      35-69) taskset -a -cp 25-49 "$p" >/dev/null 2>&1 ;;
    esac
  done
  sleep 1
done
