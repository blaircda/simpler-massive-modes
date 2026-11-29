#!/bin/bash
# Pre-registered (S') run, Tier F to n = 46 (positivity_proof/STATUS.md, written before this run).
# Calls ../data_run/s_rule.py and ../data_run/analyze_S.py unmodified; outputs in positivity_proof/results/.
# Memory guard: the build is killed if its RSS exceeds 3.5 GB (logged to logs/F46_mem.log every 60 s).
cd "$(dirname "$0")/../data_run"
OUT=../positivity_proof
date > $OUT/logs/F46.start
timeout 14400 python3 s_rule.py --nmax 46 --delta full --twoNmin 0 \
  --out $OUT/results/F46 --cache ../../data/large/sk_tables/S46_full.json.gz > $OUT/logs/F46.log 2>&1 &
PID=$!
while kill -0 $PID 2>/dev/null; do
  rss=$(ps -o rss= -p $PID 2>/dev/null | tr -d ' ')
  py=$(pgrep -P $PID python3 | head -1)
  [ -n "$py" ] && rss=$(ps -o rss= -p $py | tr -d ' ')
  echo "$(date +%H:%M:%S) rss_kb=$rss avail_mb=$(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo)" >> $OUT/logs/F46_mem.log
  if [ -n "$rss" ] && [ "$rss" -gt 3584000 ]; then echo "MEMORY GUARD: killed at rss $rss kB" >> $OUT/logs/F46.log; kill $py $PID; fi
  sleep 60
done
wait $PID; echo "exit $?" >> $OUT/logs/F46.log
python3 analyze_S.py $OUT/results/F46_cases.tsv.gz > $OUT/results/F46_analyze.txt 2>&1
date > $OUT/logs/F46.done
