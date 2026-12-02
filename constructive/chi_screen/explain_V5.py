"""
Verification-side diagnosis of V5 (never imported by a builder; reads seen data, n <= 8 only).
 1. chi(V5) vs the stored uplift (so10_uplift/data/R10.json, unique up to conjugation class for
    n <= 8), by class (l5 -> |l5|), at n = 6, 7, 8.
 2. Levi sources (fibre degree d, doubled charge c2, SO(8) weight, mult, twist t, Bott sign) of every
    SO(10) class where chi(V5) and the uplift differ at n = 8.
Usage: explain_V5.py V5_D11.json
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
from chars import dim_irrep  # noqa: E402
from chi_engine import bott, levi_character  # noqa: E402
from run_variants import VARIANTS  # noqa: E402
from variants import content  # noqa: E402

cand = json.load(open(sys.argv[1]))
R10 = json.load(open(os.path.join(ROOT, "so10_uplift", "data", "R10.json")))["levels"]


def cls(w):
    return tuple(w[:4]) + (abs(w[4]),)


diff8 = {}
for n in (6, 7, 8):
    A, C = {}, {}
    for e in R10[str(n)]["canonical_R10_D5"]:
        A[cls(e["ambient2"])] = A.get(cls(e["ambient2"]), 0) + e["mult"]
    for w, m in cand["so10"].get(str(n - 1), []):
        C[cls(w)] = C.get(cls(w), 0) + m
    df = {k: C.get(k, 0) - A.get(k, 0) for k in set(A) | set(C) if C.get(k, 0) != A.get(k, 0)}
    print(f"n={n}: chi(V5) - uplift by class: " + (", ".join(
        f"(N={k[0]/2};{tuple(x/2 for x in k[1:])})[{dim_irrep(k,'D',5)}]:{v:+d}" for k, v in sorted(df.items())) or "none"))
    if n == 8:
        diff8 = df

X, TH, K, TW = VARIANTS["V5"]
levi = levi_character(content(X, TH, K, TW, 7), 7)
print("Levi sources of the differing classes at n=8 (q-degree 7):")
for (d, c2, lam, m) in sorted(levi):
    for t in range(0, 8 - d):
        if d + t != 7:
            continue
        w, s = bott((c2 + 2 * t,) + tuple(lam))
        if w is not None and cls(w) in diff8:
            print(f"  Levi d={d} c={c2/2:+g} lam={tuple(x/2 for x in lam)} mult {m:+d}, t={t} -> "
                  f"{s*m:+d} x (N={w[0]/2};{tuple(x/2 for x in w[1:])})")
