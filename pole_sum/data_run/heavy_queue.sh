#!/bin/bash
# Heavy track, strictly sequential.  1) wait for Tier W (W60); 2) Tier F (full, n <= 46);
# 3) profile delta=0 at n=60 (k <= 3) with a memory gate; 4) (P80) scan to n = 80.
cd "$(dirname "$0")"
until grep -q "RESULT (S)\|Traceback\|Error\|Killed" logs/W60.log; do sleep 30; done
sleep 5
# (S) failed at n = 19 (2026-11-28 11:35): Tier F reduced to a characterisation run (full ball, n <= 30)
timeout 7200 python3 s_rule.py --nmax 30 --delta full --twoNmin 0 --out results/F30 --cache ../../data/large/sk_tables/S30_full.json.gz > logs/F30.log 2>&1
timeout 3600 python3 prof_sk.py 60 0 3 0 > logs/prof_60_scan.log 2>&1
peak=$(grep -o "peak [0-9]* MB" logs/prof_60_scan.log | tail -1 | grep -o "[0-9]*")
pred=$(( peak * 37 / 10 ))
echo "profile n=60 delta=0 k<=3 peak ${peak} MB; predicted n=80 peak ~${pred} MB (x3.7 = table x1.66 x depth ratio)" > logs/P80_gate.log
avail=$(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo)
echo "MemAvailable ${avail} MB" >> logs/P80_gate.log
if [ "$pred" -gt 3300 ] || [ "$avail" -lt $(( pred + 800 )) ]; then
  echo "GATE: not launching n=80 (predicted ${pred} MB, available ${avail} MB); falling back to n=76" >> logs/P80_gate.log
  N=76
else
  echo "GATE: launching n=80" >> logs/P80_gate.log
  N=80
fi
timeout 36000 python3 s_rule.py --nmax $N --delta 0 --twoNmin 0 --out results/P$N --cache ../../data/large/sk_tables/S${N}_d0.json.gz > logs/P$N.log 2>&1
echo done > logs/heavy_queue.done
