#!/bin/bash
# Light track, sequential: wait for the spinor n=100 run, then singlet n=100, then r9 closed form to 60.
cd "$(dirname "$0")"
until grep -q "saved\|Traceback" logs/tight_spinor_n100.log; do sleep 20; done
timeout 20000 python3 tight.py --which singlet --nmax 100 --primes 0,1,2 --out results/tight_singlet_n100_p012.npz > logs/tight_singlet_n100.log 2>&1
mkdir -p ../../data/large/r9
timeout 20000 python3 r9_closed.py 60 ../../data/large/r9/r9_closed_n60.json.gz > logs/r9_closed_n60.log 2>&1
echo done > logs/light_queue.done
