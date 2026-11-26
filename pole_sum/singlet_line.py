"""
Assessment test 4 (2026-11-10): the N = 0 line.  Prints the SO(8)'-singlet coefficient of
sum_{k>=2} (-1)^k [q^n] S_k (chirality scs).  Conjecture: adding 1 gives the number of SO(10)
singlet heads at level n (the "other heads" left to the ILP by heads_all_poles.py).
Reads no data.  Usage: singlet_line.py [nmax]
"""
import sys
from heads_band1 import S8, C8, decompose_D4
from heads_band2 import classes
from heads_all_poles import S_k, e_k
nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 12
table = {"ground": S8, "low": C8, "high": S8}
chir = lambda k, kind: table[kind]
tot = [0] * (nmax + 1)
part = {}
for k in range(2, 2 * nmax + 1):
    if e_k(k) > nmax: break
    ser = [classes(decompose_D4(p)) for p in S_k(k, 2 * nmax, chir)]
    part[k] = [ser[2 * n].get((0, 0, 0, 0), 0) for n in range(nmax + 1)]
    for n in range(nmax + 1):
        tot[n] += (-1) ** k * part[k][n]
print("singlet of sum_k (-1)^k S_k[n], n=0..:", tot)
print("partial sums over k<=K at n=nmax:", [sum((-1) ** k * part[k][nmax] for k in part if k <= K) for K in sorted(part)])
