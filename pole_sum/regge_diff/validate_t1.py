"""
Verification step for sk_t.py (separate from the builder, as CLAUDE.md rule 1 asks).

(1) t = 1 against ../sk_fast.py, class by class: S_k = (1 - q^(k-1)) hatS_k(t=1), merged over the sign of l5
    (sk_fast's class key), for 2 <= k <= KCMP and every doubled grade D2 <= PCMP, both conventions.
    sk_fast is run here (its formula, recomputed), never read from stored tables.
(2) Theorem Z as a check of hatS_1 = Z_8 built from its product formula (not from Theorem Z):
        sum_{k>=1} (-1)^k q^((k-1) l2) hatS_k(lam) = -delta_{lam,0} q/(1-q)      (t = 1, signed classes)
    at every doubled grade <= PZ, all classes.
(3) t-refinement sanity: at t = -1 (fermion parity), conventions plus and hole agree class by class.
Usage: validate_t1.py [PCMP=24] [KCMP=8] [PZ=24]
"""
import os
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import sk_t  # noqa: E402
import sk_fast  # noqa: E402

PCMP = int(sys.argv[1]) if len(sys.argv) > 1 else 24
KCMP = int(sys.argv[2]) if len(sys.argv) > 2 else 8
PZ = int(sys.argv[3]) if len(sys.argv) > 3 else 24
P = max(PCMP, PZ)
KMAX = P  # every sector that reaches grade P (e_k <= P/2)

tabs = {conv: sk_t.build(P, KMAX, conv, log=lambda s: None) for conv in ("plus", "hole")}


def t_eval(tab, k, t):
    """{D2: {signed class: value at fugacity t}}"""
    out = defaultdict(lambda: defaultdict(int))
    for (D2, f), cl in tab[k].items():
        for c, v in cl.items():
            out[D2][c] += v * t ** f
    return out


# (1)
B = sk_fast.Builder(PCMP, log=lambda s: None)
bad1 = n1 = 0
for k in range(2, KCMP + 1):
    G = PCMP - 2 * sk_fast.e_k(k)
    if G < 0:
        break
    Ff = B.internal(k, G)
    fast = B.classes(k, Ff, 10 ** 6)
    for conv in ("plus", "hole"):
        h = t_eval(tabs[conv], k, 1)
        for D2 in range(PCMP + 1):
            mine = defaultdict(int)
            for c, v in h.get(D2, {}).items():
                mine[c[:3] + (abs(c[3]),)] += v
            for c, v in h.get(D2 - 2 * (k - 1), {}).items():
                mine[c[:3] + (abs(c[3]),)] -= v
            mine = {c: v for c, v in mine.items() if v}
            n1 += 1
            if mine != fast.get(D2, {}):
                bad1 += 1
                if bad1 < 5:
                    print("MISMATCH", conv, k, D2)
print(f"(1) t=1 vs sk_fast, k=2..{KCMP}, D2<={PCMP}, both conventions: {n1 - bad1}/{n1} grade tables agree")

# (2)
h1 = {k: t_eval(tabs["plus"], k, 1) for k in tabs["plus"]}
classes = set()
for k in h1:
    for D2, cl in h1[k].items():
        classes.update(cl)
bad2 = n2 = 0
for c in sorted(classes):
    for p2 in range(PZ + 1):
        tot = 0
        for k in h1:
            D2 = p2 - (k - 1) * c[0]
            if D2 < 0:
                continue
            tot += (-1) ** k * h1[k].get(D2, {}).get(c, 0)
        rhs = -1 if (c == (0, 0, 0, 0) and p2 >= 2 and p2 % 2 == 0) else 0
        n2 += 1
        if tot != rhs:
            bad2 += 1
            if bad2 < 5:
                print("THEOREM Z FAIL", c, p2, tot, rhs)
print(f"(2) Theorem Z with product-formula Z_8, {len(classes)} signed classes, D2<={PZ}: {n2 - bad2}/{n2}")

# (3)
bad3 = n3 = 0
for k in tabs["plus"]:
    a, b = t_eval(tabs["plus"], k, -1), t_eval(tabs["hole"], k, -1)
    for D2 in set(a) | set(b):
        n3 += 1
        if {c: v for c, v in a.get(D2, {}).items() if v} != {c: v for c, v in b.get(D2, {}).items() if v}:
            bad3 += 1
print(f"(3) t=-1: plus == hole: {n3 - bad3}/{n3}")
print("ALL PASS" if not (bad1 or bad2 or bad3) else "FAILURES")
