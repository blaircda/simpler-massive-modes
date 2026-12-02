"""
Our side of the AABN comparison: A_n, n <= NMAX, as signed SO(10) classes, chiralities `scs`.

A_n is built from the Conjecture-C head formula (pole_sum/STATUS.md, "Claim under test"):
    E_n(N; lam8) = delta_{N,0} delta_{lam8,0} + sum_{k>=2} (-1)^k mult_{lam8} [q^(n-kN)] S_k ,   l2 <= N,
with S_k from ../sk_fast.py (formula, chiralities scs, not re-fitted), and the Regge sum
    A_n(N; lam8) = sum_{m>=0} E_{n-m}(N-m; lam8).
SO(10) class (N; l2, l3, l4, l5) = highest weight in orthogonal coordinates, l5 SIGNED (no chirality merge).

Reads no data, no baseline, no stored uplift.  Independent check: dim A_n = sum_{i<=n} dim r9_i with
dim r9_i = [q^i] prod((1+q^m)/(1-q^m))^8 / 16 (light-cone count / 256), computed here.

Output (stdout): JSON {n: {"2N,2l2,2l3,2l4,2l5": mult}}.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import sk_fast  # noqa: E402
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "so10_uplift"))
from weights import dim_irrep  # noqa: E402

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 5


def signed_classes(B, k, G):
    """{doubled grade of S_k (offset incl.): {signed doubled D4 hw: mult}}."""
    F = B.internal(k, G)
    B.check_dims(k, F)
    T = B.T
    out = {}
    for d, f in enumerate(F):
        irr = T.decompose(f)
        cl = {}
        for i in irr[:T.size].nonzero()[0]:
            v = int(irr[i])
            assert v > 0
            cl[tuple(int(x) for x in T.W[i])] = v
        out[d + 2 * sk_fast.e_k(k)] = cl
    return out


def main():
    ks = [k for k in range(2, 2 * NMAX + 1) if sk_fast.depth(k, NMAX, 0) >= 0]
    B = sk_fast.Builder(max(sk_fast.depth(k, NMAX, 0) for k in ks), log=lambda s: None)
    S = {k: signed_classes(B, k, sk_fast.depth(k, NMAX, 0)) for k in ks}

    def head(n, twoN, lam):
        """E_n(N; lam), doubled N and lam; lam with lam[0] <= twoN."""
        tot = 1 if (twoN == 0 and lam == (0, 0, 0, 0)) else 0
        for k, ser in S.items():
            cl = ser.get(2 * n - k * twoN)
            if cl:
                tot += (1 if k % 2 == 0 else -1) * cl.get(lam, 0)
        return tot

    # all candidate lam: union of S_k supports, plus 0
    lams = {(0, 0, 0, 0)}
    for ser in S.values():
        for cl in ser.values():
            lams |= set(cl)
    E = {}
    for n in range(1, NMAX + 1):
        for twoN in range(0, 2 * n + 1):
            for lam in lams:
                if lam[0] > twoN or (lam[0] - twoN) % 2:
                    continue
                if twoN == 0 and lam != (0, 0, 0, 0):
                    continue
                v = head(n, twoN, lam)
                if v:
                    E[(n, twoN, lam)] = v
    A = {}
    for n in range(1, NMAX + 1):
        An = {}
        for (m, twoN, lam), v in E.items():
            # E_m(N0; lam) contributes to A_n(N0 + (n - m); lam)
            if m <= n:
                key = (twoN + 2 * (n - m),) + lam
                An[key] = An.get(key, 0) + v
        A[n] = {k: v for k, v in An.items() if v}

    # independent dimension check
    c = [1] + [0] * NMAX
    for m in range(1, NMAX + 1):
        for _ in range(8):
            for d in range(NMAX, m - 1, -1):     # (1 + q^m)
                c[d] += c[d - m]
            for d in range(m, NMAX + 1):         # 1/(1 - q^m)
                c[d] += c[d - m]
    cum = 0
    for n in range(1, NMAX + 1):
        assert c[n] % 16 == 0
        cum += c[n] // 16
        dA = sum(v * dim_irrep(k, "D", 5) for k, v in A[n].items())
        assert all(v > 0 for v in A[n].values()), f"negative class at n={n}"
        assert dA == cum, (n, dA, cum)
        print(f"n={n}: dim A_n = {dA} = dim R9_n ok, {len(A[n])} classes", file=sys.stderr)
    print(json.dumps({n: {",".join(map(str, k)): v for k, v in sorted(A[n].items())} for n in A}, indent=1))


if __name__ == "__main__":
    main()
