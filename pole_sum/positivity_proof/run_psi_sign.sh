#!/bin/bash
# Residue-route Psi_l(nu) at non-dominant nu, one per BGG class j (tight.py --which custom, unmodified).
# The first j=3 weight was run by hand with the same tool: tight.py --which custom --l2 1 --nu 11,11,11 --nmax 37 --primes 0,1 --out results/psi_j3_l1_nu11_11_11
cd "$(dirname "$0")/../data_run"
R=../positivity_proof/results; L=../positivity_proof/logs
run() { nice -n 10 python3 tight.py --which custom --l2 $1 --nu $2 --nmax $3 --primes 0,1 --out $R/psi_l$1_nu${2//,/_} > $L/psi_l$1_nu${2//,/_}.log 2>&1; }
run 2 10,2,0 16
run 3 9,1,1 18
run 2 10,10,2 28
run 3 11,11,1 32
run 2 12,12,12 46
run 2 12,12,-12 46
run 3 13,13,13 52
run 3 13,13,-13 52
date > $L/psi_sign.done
