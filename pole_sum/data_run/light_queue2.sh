#!/bin/bash
# Light track, part 2: after light_queue.sh, extend the spinor series to n = 130, one prime per run (memory).
cd "$(dirname "$0")"
until [ -f logs/light_queue.done ]; do sleep 30; done
for p in 0 1 2; do
  timeout 20000 python3 tight.py --which spinor --nmax 130 --primes $p --out results/tight_spinor_n130_p$p.npz > logs/tight_spinor_n130_p$p.log 2>&1
done
echo done > logs/light_queue2.done
