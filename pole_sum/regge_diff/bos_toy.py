"""
Bosonic toy (warm-up allowed by the brief): drop every fermion, i.e. take the t^0 part of the plus-convention
tables (window and high fermions absent, ground state 8_v only):
    hatS_k^bos = q^(e_k) (1-q^k)/(1-q) prod_{j != k} 1/det_8v(1 - q^j g) [8_v]_(k even).
(1) Bosonic analogue of Theorem Z:  sum_k (-1)^k q^((k-1) l2) hatS_k^bos(lam)  -- is it 0 (or a delta) for every
    class?  Report the first classes/grades where it is not.
(2) Bott-degree concentration of the bosonic Regge complexes R^bos(lam, j) for every class with l2 <= LMAX and
    every j = l2 mod 1, 1/2 <= j <= l2 + 3, at every doubled grade <= P.
Input: results/shat_t_plus_P{P}.json.gz (sk_t.py).  Usage: bos_toy.py [P=30] [LMAX2=6]
"""
import gzip
import json
import os
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
P = int(sys.argv[1]) if len(sys.argv) > 1 else 30
LMAX2 = int(sys.argv[2]) if len(sys.argv) > 2 else 6
from conc_test import conc, bott  # noqa: E402

raw = json.load(gzip.open(os.path.join(HERE, "results", f"shat_t_plus_P{P}.json.gz"), "rt"))
S = defaultdict(lambda: defaultdict(dict))      # S[k][D2][class] (F = 0 only)
for k, rows in raw["S"].items():
    for D2, f, c, v in rows:
        if f == 0:
            S[int(k)][D2][tuple(c)] = v
classes = sorted({c for k in S for g in S[k].values() for c in g})

# (1)
nz = []
for c in classes:
    for p2 in range(P + 1):
        tot = sum((-1) ** k * S[k].get(p2 - (k - 1) * c[0], {}).get(c, 0) for k in S if p2 - (k - 1) * c[0] >= 0)
        if tot:
            nz.append((c, p2, tot))
print(f"(1) bosonic Theorem Z: {len(classes)} classes, D2 <= {P}: {len(nz)} nonzero (class, grade) entries")
byc = defaultdict(list)
for c, p2, tot in nz:
    byc[c].append((p2, tot))
for c in sorted(byc, key=lambda c: (c[0], c))[:8]:
    print("   ", c, byc[c][:6])
print("    classes with l2 > 0 where it fails:", sum(1 for c in byc if c[0] > 0), "of", sum(1 for c in classes if c[0] > 0))

# (2)
stats = Counter()
ex = []
for c in classes:
    if c[0] > LMAX2:
        continue
    for j2 in range(c[0] % 2 or 2, c[0] + 7, 2):
        d0 = bott(c, j2)
        ok = True
        for p2 in range(P + 1):
            x = {}
            for k in S:
                D2 = p2 - (k - 1) * j2
                if D2 >= 0 and S[k].get(D2, {}).get(c):
                    x[k - 1] = S[k][D2][c]
            r = conc(x, d0)
            if r:
                ok = False
                if len(ex) < 10:
                    ex.append((c, j2, d0, p2, r, dict(sorted(x.items()))))
                break
        stats[("pass" if ok else "fail", "dominant" if j2 > c[0] else ("j=l2" if j2 == c[0] else "j<l2"))] += 1
print(f"(2) bosonic Bott-degree concentration, classes with 2*l2 <= {LMAX2}:")
for k, v in sorted(stats.items()):
    print("   ", k, v)
for e in ex:
    print("    first failure (class, 2j, d0, p2, why, terms):", e)
