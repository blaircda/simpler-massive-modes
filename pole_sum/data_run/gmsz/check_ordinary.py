"""
Verification: converted GMSZ Ordinary/level_201 table against r9_n x (44+84+128) (Brauer-Klimyk in B4,
check_small.bk_tensor) for every level n = L <= 40 of r9_to40.json, every irrep, both directions.
Usage: check_ordinary.py ORD.tsv.gz R9JSON
"""
import gzip
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from check_small import V256, bk_tensor, r9_ref  # noqa: E402

ref = r9_ref(sys.argv[2])
nmax = max(ref)
V = V256()
got = {}
with gzip.open(sys.argv[1], "rt") as f:
    for line in f:
        L, a, b, c, d, m = (int(x) for x in line.split())
        if L > nmax:
            break
        got.setdefault(L, {})[(a, b, c, d)] = m
bad = []
cnt = 0
for n in range(1, nmax + 1):
    exp = bk_tensor(ref[n], V)
    g = got.get(n, {})
    cnt += len(set(exp) | set(g))
    bad += [(n, w, g.get(w), exp.get(w)) for w in set(exp) | set(g) if g.get(w) != exp.get(w)]
print(f"Ordinary table vs r9_n x 256 (L = n), n <= {nmax}: {cnt} irreps compared, {len(bad)} differences"
      + (f"; first {bad[:3]}" if bad else ""))
print("PASS" if not bad else "FAIL")
