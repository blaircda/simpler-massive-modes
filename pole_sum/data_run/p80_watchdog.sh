#!/bin/bash
# Replaces the 10 h timeout of heavy_queue.sh for the running P80 (pid given), which was detached at 21:10 on
# 2026-11-28 because the build was projected to exceed it.  New hard deadline: 2026-11-29 10:00 (then SIGTERM).
# Also aborts if MemAvailable < 600 MB.  Afterwards runs the separate verification steps.
cd "$(dirname "$0")"
PID=$1
deadline=$(date -d "2026-11-29 10:00" +%s)
while [ -d /proc/$PID ]; do
  avail=$(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo)
  if [ "$(date +%s)" -gt "$deadline" ]; then echo "$(date +%T) deadline reached, killing $PID" >> logs/p80_watchdog.log; kill $PID; fi
  if [ "$avail" -lt 600 ]; then echo "$(date +%T) MemAvailable $avail MB, killing $PID" >> logs/p80_watchdog.log; kill $PID; fi
  sleep 60
done
echo "$(date +%T) P80 process ended" >> logs/p80_watchdog.log
if grep -q "RESULT (P)" logs/P80.log; then
  timeout 1800 python3 compare_scan.py results/P80_P.jsonl > results/P80_compare_scan.txt 2>&1
  timeout 1800 python3 analyze_S.py results/P80_cases.tsv.gz > results/P80_analyze.txt 2>&1
fi
echo done > logs/heavy_queue.done
