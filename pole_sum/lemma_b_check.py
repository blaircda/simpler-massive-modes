"""
Direct check of Lemma B (pole_sum/PROOF_A_B.md):

    Res^{SO(8)'}_{SO(7)} S_k = (1 + q + ... + q^(k-1)) c_k R_k,     k >= 2,

class by class.  S_k comes from sk_fast.py (SO(8)', chiralities scs), c_k R_k from prop_a_check.py
(SO(7), built from the S17 product).  The restriction uses the D4 -> B3 interlacing rule
l1 >= m1 >= l2 >= m2 >= l3 >= m3 >= |l4| on irreducible classes (doubled coordinates).
Reads no data.  Usage: lemma_b_check.py [kmax] [doubled grade max]
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sk_fast  # noqa: E402
import prop_a_check as pa  # noqa: E402


def branch(l):
    """D4 irrep (doubled, l4 signed) -> list of B3 irreps (doubled), by interlacing."""
    l1, l2, l3, l4 = l
    return [(m1, m2, m3) for m1 in range(l2, l1 + 1, 2) for m2 in range(l3, l2 + 1, 2)
            for m3 in range(abs(l4), l3 + 1, 2)]


kmax = int(sys.argv[1]) if len(sys.argv) > 1 else 16
G2 = int(sys.argv[2]) if len(sys.argv) > 2 else 36
Bs = sk_fast.Builder(G2)
Bb = pa.B3(G2)
bad = 0
for k in range(2, kmax + 1):
    G = G2 - 2 * sk_fast.e_k(k)
    if G < 0:
        break
    F = Bs.internal(k, G)
    Bs.check_dims(k, F)
    T = Bs.T
    res = {}
    for d, f in enumerate(F):
        irr = T.decompose(f)
        for i in irr[:T.size].nonzero()[0]:
            w = tuple(int(x) for x in T.W[i])
            for m in branch(w):
                key = (d + 2 * sk_fast.e_k(k), m)
                res[key] = res.get(key, 0) + int(irr[i])
    Fb = Bb.ckRk(k, G)
    rhs = {}
    for d, f in enumerate(Fb):
        for j in range(k):                              # (1 + q + ... + q^(k-1))
            dd = d + 2 * j
            if dd > G:
                break
            irr = Bb.T.decompose(f)
            for i in irr[:Bb.T.size].nonzero()[0]:
                key = (dd + 2 * pa.e_k(k), tuple(int(x) for x in Bb.T.W[i]))
                rhs[key] = rhs.get(key, 0) + int(irr[i])
    res = {a: v for a, v in res.items() if v}
    rhs = {a: v for a, v in rhs.items() if v}
    ok = res == rhs
    bad += not ok
    print(f"k={k}: doubled grades <= {G2}, {len(res)} (grade, SO(7) class) entries: "
          + ("agree" if ok else f"DIFFER at {sorted(set(res.items()) ^ set(rhs.items()))[:4]}"), flush=True)
print("Lemma B: agree" if not bad else f"Lemma B: {bad} values of k differ")
