"""
Check sk_fast.py against the weight-by-weight construction heads_all_poles.S_k (chiralities scs):
irreducible classes of S_k, k = 2..kmax, at every doubled grade up to 2*nmax - k, without truncation.

Usage: check_sk_fast.py [nmax] [kmax]
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sk_fast  # noqa: E402
from heads_band1 import S8, C8, decompose_D4  # noqa: E402
from heads_band2 import classes  # noqa: E402
from heads_all_poles import S_k, e_k  # noqa: E402

nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 9
kmax = int(sys.argv[2]) if len(sys.argv) > 2 else 6
table = {"ground": S8, "low": C8, "high": S8}
B = sk_fast.Builder(2 * nmax)
bad = 0
for k in range(2, kmax + 1):
    G2 = 2 * nmax - k
    G = G2 - 2 * e_k(k)
    if G < 0:
        break
    slow = [classes(decompose_D4(p)) for p in S_k(k, G2, lambda kk, kind: table[kind])]
    F = B.internal(k, G)
    B.check_dims(k, F)
    fast = B.classes(k, F, 10 ** 6)                     # no truncation
    for D2 in range(G2 + 1):
        a = {c: v for c, v in slow[D2].items() if v}
        b = fast.get(D2, {})
        if a != b:
            bad += 1
            print(f"MISMATCH k={k} grade {D2/2}: slow {sorted(a.items())[:4]} fast {sorted(b.items())[:4]}")
    print(f"k={k}: compared doubled grades 0..{G2}")
print("agree" if not bad else f"{bad} mismatches")
