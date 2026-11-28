#!/bin/bash
# Light track, part 3: spinor to n = 160, then singlet line to n = 130; one prime per run (memory).
# Memory guard: skip a run if MemAvailable < 2500 MB at its start (logged).
cd "$(dirname "$0")"
run() {  # which nmax p
  avail=$(awk '/MemAvailable/{print int($2/1024)}' /proc/meminfo)
  if [ "$avail" -lt 2500 ]; then echo "$(date +%T) skip $1 $2 p$3: MemAvailable $avail MB" >> logs/light_queue3.log; return; fi
  echo "$(date +%T) start $1 $2 p$3 (avail $avail MB)" >> logs/light_queue3.log
  timeout 14000 python3 tight.py --which $1 --nmax $2 --primes $3 --out results/tight_$1_n$2_p$3.npz > logs/tight_$1_n$2_p$3.log 2>&1
}
for p in 0 1 2; do run spinor 160 $p; done
for p in 0 1 2; do run singlet 130 $p; done
echo done > logs/light_queue3.done
