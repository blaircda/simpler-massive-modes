"""Aside (not a criterion): plethystic log of sum_{n>=1} A_n q^(n-1) to q^4, for comparison with the
Cederwall-Palmkvist Borcherds-superalgebra generators of the D=10 pure spinor (1503.06215 sec. 6.2):
R_1..R_6 = 16, 10, 16bar, 45, 144bar, 320+126bar+10 at t^1..t^6 (alternating statistics).
Run: ../../bin/sage-run pl_aside_sage.py"""
import json, os, sys
from sage.all import WeylCharacterRing, QQ, moebius, divisors
HERE = os.path.dirname(os.path.abspath(sys.argv[0]))
R = WeylCharacterRing("D5", style="coroots", base_ring=QQ)
A = json.load(open(os.path.join(HERE, "results_A.json")))
def ch(d):
    return sum((v * R(R.space()([QQ(int(x)) / 2 for x in k.split(",")])) for k, v in d.items()), R(0))
M = 4
f = {m: ch(A[str(m + 1)]) for m in range(M + 1)}       # f_0 = 1
assert f[0] == R(0, 0, 0, 0, 0)
def adams(c, k):
    return c.adams_operation(k)
# log f = sum_m L_m q^m ;  q d/dq: m f_m = sum_{j=1}^m j L_j f_{m-j}
L = {}
for m in range(1, M + 1):
    acc = m * f[m] - sum((j * L[j] * f[m - j] for j in range(1, m)), R(0))
    L[m] = acc / m
for m in range(1, M + 1):
    pl = sum((moebius(k) / k * adams(L[m // k], k) for k in divisors(m)), R(0))
    print(f"PL q^{m}: {pl}")
