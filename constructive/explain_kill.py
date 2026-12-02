"""
Verification-side diagnosis (never imported by a builder).  At levels n <= 8 the SO(10) uplift
of R^9_n is unique up to conjugation classes (uplift_structure S8 (v)), so the SO(10) content a
candidate is missing or has in excess is determined.  Compares the candidate with the stored
canonical uplift (so10_uplift/data/R10.json) by conjugation class (l5 -> |l5|) and prints each
differing class as (N; lambda) with its depth n - N.
Usage: explain_kill.py CANDIDATE.json N
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from chars import dim_irrep
cand = json.load(open(sys.argv[1])); n = int(sys.argv[2]); assert n <= 8
R10 = json.load(open(os.path.join(ROOT, "so10_uplift", "data", "R10.json")))["levels"][str(n)]["canonical_R10_D5"]
cls = lambda w: tuple(w[:4]) + (abs(w[4]),)
A = {}
for e in R10:
    A[cls(e["ambient2"])] = A.get(cls(e["ambient2"]), 0) + e["mult"]
C = {}
for w, m in cand["so10"].get(str(n - 1), []):
    C[cls(w)] = C.get(cls(w), 0) + m
df = {k: C.get(k, 0) - A.get(k, 0) for k in set(A) | set(C) if C.get(k, 0) != A.get(k, 0)}
print(f"{cand.get('name', os.path.basename(sys.argv[1]))}, level n={n}: candidate - unique uplift, by class")
for k, v in sorted(df.items()):
    N = k[0] / 2
    print(f"  (N={N}; lambda={tuple(x / 2 for x in k[1:])})  dim {dim_irrep(k, 'D', 5)}  depth {n - N}:  {v:+d}")
