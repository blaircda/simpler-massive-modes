"""
Verification-side diagnostic (never imported by a builder).  Compares a candidate class by class
(l5 -> |l5|) with the stored canonical uplift A_n (so10_uplift/data/R10.json, n <= 24; unique for
n <= 8, a canonical choice beyond) and reports, per level, min/max of (candidate - A_n) and the
number of classes where the candidate is below A_n.  Also checks Res(candidate) - R^9_n >= 0
dimensionally.  Usage: upper_bound.py CANDIDATE.json NMAX
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from chars import dim_irrep
cand = json.load(open(sys.argv[1])); nmax = int(sys.argv[2])
R10 = json.load(open(os.path.join(ROOT, "so10_uplift", "data", "R10.json")))["levels"]
cls = lambda w: tuple(w[:4]) + (abs(w[4]),)
for n in range(1, nmax + 1):
    A = {}
    for e in R10[str(n)]["canonical_R10_D5"]:
        A[cls(e["ambient2"])] = A.get(cls(e["ambient2"]), 0) + e["mult"]
    C = {}
    for w, m in cand["so10"].get(str(n - 1), []):
        C[cls(w)] = C.get(cls(w), 0) + m
    df = {k: C.get(k, 0) - A.get(k, 0) for k in set(A) | set(C)}
    below = {k: v for k, v in df.items() if v < 0}
    ex = sum(v * dim_irrep(k, "D", 5) for k, v in df.items())
    msg = f"n={n}: classes {len(A)}, min diff {min(df.values())}, below in {len(below)} classes, excess dim {ex}"
    if below:
        k = min(below, key=lambda k: (k[0], k))
        msg += f"; e.g. (N={k[0]/2}; {tuple(x/2 for x in k[1:])}) {below[k]:+d}"
    print(msg, flush=True)
