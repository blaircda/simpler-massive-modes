"""
The non-polar remainder of the restriction identity (pole_sum/PROOF_A_B.md, section 4).

Once Proposition A, Lemma B and the Regge-limit identity A_inf = Z_8 are used, the restriction
identity Res A_n = R9_n (all n, every SO(9) dominant weight) is equivalent to

  (Pi_j)   Res_mu [Z_8 |_(l2>j)] = (1-q) sum_{k>=2} (-1)^k q^((k-1)(j+1)) / ((1-q^k)(1-q^(k-1)))
                                         * Res_mu [S_k |_(l2>j)]

for every SO(7) weight mu and every j >= mu_1 with j = mu_1 mod 1, where |_(l2>j) keeps the SO(8)'
classes with l_2 > j before restricting.  This script tests (Pi_j) as power series to doubled grade G (test 1).

For mu_1 <= j < l_2 the interlacing condition l2 >= mu1 >= l3 >= mu2 >= l4 >= mu3 >= |l5| does not
involve l_2, so (Pi_j) for all mu with mu_1 <= j is equivalent (unitriangular inclusion-exclusion over
the lower rows) to the SO(8)' tail identity, for every lower part (l3, l4, l5) with l3 <= j:

  (Pi'_j)  sum_{l2>j} Z_8(l2,l3,l4,l5) = (1-q) sum_k (-1)^k q^((k-1)(j+1)) / ((1-q^k)(1-q^(k-1)))
                                              * sum_{l2>j} S_k(l2,l3,l4,l5)          (test 2).
Reads no data.  Usage: remainder_check.py [G]
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sk_fast  # noqa: E402
from boundary_check import branch  # noqa: E402


def sliced(B, F, offset, G, shift_fn=None):
    """{doubled grade: {l2: {B3 irrep: mult}}} of a D4 series F (internal grades, plus offset)."""
    T = B.T
    out = {}
    for d, f in enumerate(F):
        irr = T.decompose(f)
        for i in np.nonzero(irr[:T.size])[0]:
            w = tuple(int(x) for x in T.W[i])
            dd = d + offset
            if dd > G:
                continue
            r = out.setdefault(dd, {}).setdefault(w[0], {})
            for m in branch(w):
                r[m] = r.get(m, 0) + int(irr[i])
    return out


def classes(B, F, offset, G):
    """{doubled grade: {signed D4 class: mult}}."""
    T = B.T
    out = {}
    for d, f in enumerate(F):
        if d + offset > G:
            continue
        irr = T.decompose(f)
        for i in np.nonzero(irr[:T.size])[0]:
            out.setdefault(d + offset, {})[tuple(int(x) for x in T.W[i])] = int(irr[i])
    return out


def main():
    G = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    B = sk_fast.Builder(G)
    T = B.T
    # Z_8 (8_s), doubled grades <= G
    F = [T.zeros() for _ in range(G - 1)]
    F[0][T.index[(0, 0, 0, 0)]] = 1
    for j in range(2, (G - 2) // 2 + 1):
        B.boson_inv(F, 2 * j, G - 2)
    a = 3
    while a <= G - 2:
        B.fermion(F, a, "s", G - 2)
        a += 2
    Z8 = sliced(B, F, 2, G)
    Z8c = classes(B, F, 2, G)
    Sk, Skc = {}, {}
    for k in range(2, 2 * G):
        Gk = G - 2 * sk_fast.e_k(k)
        if Gk < 0:
            break
        Fk = B.internal(k, Gk)
        Sk[k] = sliced(B, Fk, 2 * sk_fast.e_k(k), G)
        Skc[k] = classes(B, Fk, 2 * sk_fast.e_k(k), G)

    def res_gt(ser, d, j2):
        out = {}
        for l2, r in ser.get(d, {}).items():
            if l2 > j2:
                for m, v in r.items():
                    out[m] = out.get(m, 0) + v
        return out

    bad, checked = [], 0
    for j2 in range(0, G + 1):
        # RHS series: (1-q) sum_k (-1)^k q^((k-1)(j+1)) / ((1-q^k)(1-q^(k-1))) Res[S_k|l2>j]
        rhs = {}
        for k, ser in Sk.items():
            sg = 1 if k % 2 == 0 else -1
            sh = (k - 1) * (j2 + 2)
            if sh > G:
                continue
            # coefficients of 1/((1-q^k)(1-q^(k-1))) * (1-q), doubled grades
            c = [0] * (G + 1)
            for a1 in range(0, G + 1, 2 * k):
                for a2 in range(0, G + 1 - a1, 2 * (k - 1)):
                    c[a1 + a2] += 1
            c = [c[d] - (c[d - 2] if d >= 2 else 0) for d in range(G + 1)]
            for d0 in range(G + 1 - sh):
                base = res_gt(ser, d0, j2)
                if not base:
                    continue
                for e in range(0, G + 1 - sh - d0, 2):
                    if c[e]:
                        dd = d0 + sh + e
                        r = rhs.setdefault(dd, {})
                        for m, v in base.items():
                            r[m] = r.get(m, 0) + sg * c[e] * v
        for d in range(G + 1):
            lhs = res_gt(Z8, d, j2)
            r = rhs.get(d, {})
            for m in set(lhs) | set(r):
                if m[0] <= j2 and (m[0] - j2) % 2 == 0:
                    checked += 1
                    if lhs.get(m, 0) != r.get(m, 0):
                        bad.append((j2, d, m, lhs.get(m, 0), r.get(m, 0)))
    print(f"(1) (Pi_j) to doubled grade {G}: {checked} non-zero (j, grade, mu) entries compared; "
          + ("all agree" if not bad else f"{len(bad)} DIFFER, e.g. {bad[:6]}"), flush=True)

    # (2) SO(8)' tail form, per lower part (l3, l4, l5)
    def tail(ser, d, j2):
        out = {}
        for c, v in ser.get(d, {}).items():
            if c[0] > j2 and c[1] <= j2:
                out[c[1:]] = out.get(c[1:], 0) + v
        return out
    bad2, checked2 = [], 0
    for j2 in range(0, G + 1):
        rhs = {}
        for k, ser in Skc.items():
            sg = 1 if k % 2 == 0 else -1
            sh = (k - 1) * (j2 + 2)
            if sh > G:
                continue
            c = [0] * (G + 1)
            for a1 in range(0, G + 1, 2 * k):
                for a2 in range(0, G + 1 - a1, 2 * (k - 1)):
                    c[a1 + a2] += 1
            c = [c[d] - (c[d - 2] if d >= 2 else 0) for d in range(G + 1)]
            for d0 in range(G + 1 - sh):
                base = tail(ser, d0, j2)
                for e in range(0, G + 1 - sh - d0, 2):
                    if c[e] and base:
                        r = rhs.setdefault(d0 + sh + e, {})
                        for m, v in base.items():
                            r[m] = r.get(m, 0) + sg * c[e] * v
        for d in range(G + 1):
            lhs = tail(Z8c, d, j2)
            r = rhs.get(d, {})
            for m in set(lhs) | set(r):
                if (m[0] - j2) % 2 == 0:
                    checked2 += 1
                    if lhs.get(m, 0) != r.get(m, 0):
                        bad2.append((j2, d, m, lhs.get(m, 0), r.get(m, 0)))
    print(f"(2) (Pi'_j) tail form to doubled grade {G}: {checked2} non-zero (j, grade, lower part) entries; "
          + ("all agree" if not bad2 else f"{len(bad2)} DIFFER, e.g. {bad2[:6]}"))


if __name__ == "__main__":
    main()
