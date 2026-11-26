"""
The Regge limit of the conjectured uplift (pole_sum/PROOF_A_B.md, section 4).

With the truncation l_2 <= N, the heads of Conjecture C have generating function, per SO(8)' class,
    E(q, y; lambda_8) = delta_{lambda_8,0} q/(1-q) + sum_{k>=2} (-1)^k S_k(lambda_8) (q^(k-1) y)^(l_2) / (1 - q^(k-1) y),
and A = E / (1 - y).  The Regge limit (N -> infinity at fixed D) is the residue at y = 1:
    A_inf(lambda_8) = delta_{lambda_8,0} q/(1-q) + sum_{k>=2} (-1)^k S_k(lambda_8) q^((k-1) l_2) / (1 - q^(k-1)).
Tests, class by class to doubled grade G:
  (1) A_inf >= 0;
  (2) Res^{SO(8)'}_{SO(7)} A_inf = Z_Regge (S15)  [the y = 1 part of the restriction identity];
  (3) A_inf = Z_8 = q prod_{k>=2} 1/det_8v(1-q^k g) prod_{k>=1} det_8x(1+q^(k+1/2) g), x = s or c.
Reads no data.  Usage: regge_limit_check.py [G (doubled grade, default 30)]
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sk_fast  # noqa: E402
import prop_a_check as pa  # noqa: E402
from boundary_check import branch  # noqa: E402


def main():
    G = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    B = sk_fast.Builder(G)
    T = B.T
    Ainf = {}
    # delta term: one SO(10) singlet head at N = 0 at every level n >= 1, i.e. q/(1-q)
    for d0 in range(2, G + 1, 2):
        Ainf[(d0, (0, 0, 0, 0))] = 1
    for k in range(2, 2 * G):
        Gk = G - 2 * sk_fast.e_k(k)
        if Gk < 0:
            break
        F = B.internal(k, Gk)
        sg = 1 if k % 2 == 0 else -1
        for d, f in enumerate(F):
            irr = T.decompose(f)
            for i in np.nonzero(irr[:T.size])[0]:
                w = tuple(int(x) for x in T.W[i])
                d0 = d + 2 * sk_fast.e_k(k) + (k - 1) * w[0]        # times q^((k-1) l2), doubled
                while d0 <= G:                                       # / (1 - q^(k-1))
                    key = (d0, w)
                    Ainf[key] = Ainf.get(key, 0) + sg * int(irr[i])
                    d0 += 2 * (k - 1)
    Ainf = {a: v for a, v in Ainf.items() if v}
    neg = {a: v for a, v in Ainf.items() if v < 0}
    print(f"(1) A_inf to doubled grade {G}: {len(Ainf)} (grade, class) entries; "
          + ("all >= 0" if not neg else f"{len(neg)} NEGATIVE, e.g. {sorted(neg.items())[:5]}"), flush=True)

    # (2) restriction vs Z_Regge = c_1 R_1
    Bb = pa.B3(G)
    Fr = Bb.ckRk(1, G - 2)
    zr = {}
    for d, f in enumerate(Fr):
        irr = Bb.T.decompose(f)
        for i in np.nonzero(irr[:Bb.T.size])[0]:
            zr[(d + 2, tuple(int(x) for x in Bb.T.W[i]))] = int(irr[i])
    res = {}
    for (d, w), v in Ainf.items():
        for m in branch(w):
            res[(d, m)] = res.get((d, m), 0) + v
    res = {a: v for a, v in res.items() if v}
    diff = sorted(set(res.items()) ^ set(zr.items()))
    print("(2) Res A_inf = Z_Regge: " + ("agree" if not diff else f"DIFFER, e.g. {diff[:6]}"), flush=True)

    # (3) A_inf vs Z_8 with either spinor chirality (signed l5 and merged)
    for kind in ("s", "c"):
        F = [T.zeros() for _ in range(G - 1)]                      # Z_8 / q, doubled grades 0..G-2
        F[0][T.index[(0, 0, 0, 0)]] = 1
        for j in range(2, (G - 2) // 2 + 1):
            B.boson_inv(F, 2 * j, G - 2)
        a = 3
        while a <= G - 2:
            B.fermion(F, a, kind, G - 2)
            a += 2
        z8 = {}
        for d, f in enumerate(F):
            irr = T.decompose(f)
            for i in np.nonzero(irr[:T.size])[0]:
                z8[(d + 2, tuple(int(x) for x in T.W[i]))] = int(irr[i])
        A1 = Ainf
        signed = A1 == z8

        def merge(dct):
            out = {}
            for (d, w), v in dct.items():
                kk = (d, w[:3] + (abs(w[3]),))
                out[kk] = out.get(kk, 0) + v
            return out
        merged = merge(A1) == merge(z8)
        first = sorted(set(merge(A1).items()) ^ set(merge(z8).items()))[:4]
        print(f"(3) A_inf vs Z_8 with 8_{kind}: signed classes {'agree' if signed else 'differ'}; "
              f"conjugation classes {'agree' if merged else 'differ, e.g. ' + str(first)}", flush=True)


if __name__ == "__main__":
    main()
