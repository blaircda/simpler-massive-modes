#!/bin/bash
# Heavy track, part 2 (after heavy_queue.sh): Tier F extended to n = 46 (full ball) for the post-hoc (S') record.
cd "$(dirname "$0")"
until [ -f logs/heavy_queue.done ]; do sleep 60; done
avail=$(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo)
if [ "$avail" -lt 2500 ]; then echo "skip F46: MemAvailable $avail MB" > logs/F46.log; echo done > logs/heavy_queue2.done; exit; fi
timeout 10800 python3 s_rule.py --nmax 46 --delta full --twoNmin 0 --out results/F46 --cache ../../data/large/sk_tables/S46_full.json.gz > logs/F46.log 2>&1
echo done > logs/heavy_queue2.done
