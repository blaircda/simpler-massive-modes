#!/bin/bash
# Light track, part 4: closed-form r9 to n = 70, then the separate verification steps.
cd "$(dirname "$0")"
timeout 18000 python3 r9_closed.py 70 ../../data/large/r9/r9_closed_n70.json.gz > logs/r9_closed_n70.log 2>&1
if grep -q "^saved" logs/r9_closed_n70.log; then
  timeout 3600 python3 verify_r9.py ../../data/large/r9/r9_closed_n70.json.gz > results/r9_closed_n70_verify.txt 2>&1
  (cd ../.. && timeout 3600 python3 -I pole_sum/data_run/gmsz/check_big_closed.py data/large/gmsz/converted_big/super_level_225.tsv.gz data/large/r9/r9_closed_n70.json.gz 41 70 > pole_sum/data_run/results/gmsz_big_vs_closed70.txt 2>&1)
fi
echo done > logs/light_queue4.done
