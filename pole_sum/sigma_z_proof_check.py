"""
Executed check of the proof of (S_r), r <= 4, and hence (Sigma_Z), in PROOF_Z.md section 7.2.

Everything is formal in y_1..y_r (total y-degree <= D) with exact integer q-series truncated at q^Q.
Notation as in PROOF_Z.md:  F_r(w) = prod_{n>=1} prod_i (1 + y_i q^n w)(1 + y_i q^n / w),
    mu_k = Lambda[w^k F_r] = sum_p (-1)^p q^(-p(p+1)/2) [w^(2p-k)] F_r.
For fixed y-degree every mu_k is a finite sum, so no convergence question arises.

Steps checked (each is a line of the proof, actually computed here, not assumed):
  (a) reflection   mu_{-k} = -mu_{k-2}                       (Lemma 7.2(i))
  (b) q-shift      q^(m-1) sum_k e_k mu_{m-k} = sum_k e_k mu_{m-4+k}, m = -1..3   (Lemma 7.2(ii))
  (c) annihilator  (1 - e_4) mu_1 + (e_1 - e_3) mu_0 = 0      (Ann_r), r = 1..4
  (d) q-difference L(y_1/q) (1 - e_4) = prod_{j>=2} (1 - y_1 y_j) L(y_1),  L = mu_0
  (e) conclusion   L = prod_{n>=1} prod_{i<j}(1 - q^n y_i y_j) / (1 - q^n y_1..y_4)   (S_r), r = 1..4
Reads no data.  Usage: sigma_z_proof_check.py [D] [Q]
"""
import itertools
import sys
from collections import defaultdict


def series_mul(a, b, N):
    """a, b: dict exp -> int (exp >= some bound); product truncated at exp <= N."""
    out = defaultdict(int)
    for i, x in a.items():
        if i > N:
            continue
        for j, y in b.items():
            if i + j <= N:
                out[i + j] += x * y
    return {k: v for k, v in out.items() if v}


def inv_qpoch(a, N):
    """1/(q;q)_a as a power series to q^N."""
    s = {0: 1}
    for j in range(1, a + 1):
        geo = {k * j: 1 for k in range(N // j + 1)}
        s = series_mul(s, geo, N)
    return s


def build_F(r, D, N):
    """{(n, d): series}: coefficient of w^n y^d in F_r, total degree |d| <= D, q^N."""
    inv = [inv_qpoch(a, N) for a in range(D + 1)]
    one = {}  # single species: (n, deg) -> series
    for a in range(D + 1):
        for b in range(D + 1 - a):
            e = a * (a + 1) // 2 + b * (b + 1) // 2
            if e > N:
                continue
            s = series_mul(inv[a], inv[b], N - e)
            one[(a - b, a + b)] = {k + e: v for k, v in s.items()}
    F = {(0, ()): {0: 1}}
    for _ in range(r):
        G = defaultdict(dict)
        for (n, d), s in F.items():
            for (n1, d1), s1 in one.items():
                if sum(d) + d1 > D:
                    continue
                key = (n + n1, d + (d1,))
                prod = series_mul(s, s1, N)
                acc = G[key]
                for k, v in prod.items():
                    acc[k] = acc.get(k, 0) + v
        F = {k: {e: v for e, v in s.items() if v} for k, s in G.items()}
    return F


def mu(F, k, D, Q):
    """mu_k as {d: Laurent series truncated at q^Q}."""
    out = defaultdict(lambda: defaultdict(int))
    for (n, d), s in F.items():
        m = n + k  # [w^(2p-k)] F = coefficient with n = 2p - k
        if m % 2:
            continue
        p = m // 2
        sh = -p * (p + 1) // 2
        sg = 1 if p % 2 == 0 else -1
        for e, v in s.items():
            if e + sh <= Q:
                out[d][e + sh] += sg * v
    return {d: {e: v for e, v in s.items() if v} for d, s in out.items()}


def clean(A):
    return {d: {e: v for e, v in s.items() if v} for d, s in A.items() if any(s.values())}


def add(A, B, c=1):
    out = defaultdict(lambda: defaultdict(int))
    for X, f in ((A, 1), (B, c)):
        for d, s in X.items():
            for e, v in s.items():
                out[d][e] += f * v
    return clean(out)


def mono(A, ydeg, qexp, coef, D, Q):
    """coef * q^qexp * y^ydeg * A, truncated."""
    out = defaultdict(lambda: defaultdict(int))
    for d, s in A.items():
        dd = tuple(x + y for x, y in zip(d, ydeg))
        if sum(dd) > D:
            continue
        for e, v in s.items():
            if e + qexp <= Q:
                out[dd][e + qexp] += coef * v
    return clean(out)


def esym(r, k):
    """e_k(y_1..y_r) as list of exponent tuples."""
    out = []
    for S in itertools.combinations(range(r), k):
        out.append(tuple(1 if i in S else 0 for i in range(r)))
    return out


def times_poly(A, poly, D, Q):
    """poly: list of (ydeg, qexp, coef)."""
    out = {}
    for yd, qe, c in poly:
        out = add(out, mono(A, yd, qe, c, D, Q))
    return out


def lowval(A):
    return min((min(s) for s in A.values() if s), default=None)


def main():
    D = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    Q = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    pmax = (D + 6) // 2 + 1
    N = Q + pmax * (pmax + 1) // 2 + 2
    allok = True
    for r in range(1, 5):
        F = build_F(r, D, N)
        M = {k: mu(F, k, D, Q) for k in range(-6, 5)}
        zero = tuple([0] * r)
        e = {k: esym(r, k) for k in range(0, 5)}
        # (a) reflection
        oka = all(add(M[-k], M[k - 2]) == {} for k in range(-2, 5))
        # (b) q-shift relations
        okb = True
        for m in range(-1, 4):
            lhs, rhs = {}, {}
            for k in range(0, 5):
                for yd in e[k]:
                    if m - k in M:
                        lhs = add(lhs, mono(M[m - k], yd, m - 1, 1, D, Q - abs(m - 1) - 1))
                    if m - 4 + k in M:
                        rhs = add(rhs, mono(M[m - 4 + k], yd, 0, 1, D, Q - abs(m - 1) - 1))
            # compare up to a safe common truncation
            Qc = Q - abs(m - 1) - 1
            diff = add(lhs, rhs, -1)
            diff = clean({d: {x: v for x, v in s.items() if x <= Qc} for d, s in diff.items()})
            okb &= diff == {}
        # (c) annihilator (1 - e_4) mu_1 + (e_1 - e_3) mu_0
        ann = add(M[1], times_poly(M[1], [(yd, 0, -1) for yd in e[4]], D, Q))
        ann = add(ann, times_poly(M[0], [(yd, 0, 1) for yd in e[1]] + [(yd, 0, -1) for yd in e[3]], D, Q))
        okc = ann == {}
        # (d) q-difference in y_1: L(y_1/q)(1 - e_4) = prod_{j>=2}(1 - y_1 y_j) L
        L = M[0]
        Ls = clean({d: {x - d[0]: v for x, v in s.items()} for d, s in L.items()})  # y_1 -> y_1/q
        Ls = clean({d: {x: v for x, v in s.items() if x <= Q - D} for d, s in Ls.items()})
        lhs = add(Ls, times_poly(Ls, [(yd, 0, -1) for yd in e[4]], D, Q - D))
        poly = [(zero, 0, 1)]
        for j in range(1, r):
            yd = tuple(1 if i in (0, j) else 0 for i in range(r))
            new = []
            for y0, q0, c0 in poly:
                new.append((y0, q0, c0))
                new.append((tuple(a + b for a, b in zip(y0, yd)), q0, -c0))
            poly = new
        rhs = times_poly(L, poly, D, Q - D)
        okd = add(lhs, rhs, -1) == {}
        # (e) (S_r): L = P, P = prod_n prod_{i<j}(1 - q^n y_i y_j) / (1 - q^n Y)
        P = {zero: {0: 1}}
        for n in range(1, Q + 1):
            for i, j in itertools.combinations(range(r), 2):
                yd = tuple(1 if t in (i, j) else 0 for t in range(r))
                P = add(P, mono(P, yd, n, -1, D, Q))
            if r == 4:  # times 1/(1 - q^n Y) = sum_k q^(nk) Y^k
                acc = P
                term = P
                for kk in range(1, D // 4 + 1):
                    term = mono(term, (1, 1, 1, 1), n, 1, D, Q)
                    acc = add(acc, term)
                P = acc
        oke = add(L, P, -1) == {}
        if r == 4:  # negative controls: these must FAIL, or the check has no teeth
            P0 = {zero: {0: 1}}
            for n in range(1, Q + 1):
                for i, j in itertools.combinations(range(r), 2):
                    yd = tuple(1 if t in (i, j) else 0 for t in range(r))
                    P0 = add(P0, mono(P0, yd, n, -1, D, Q))
            ctl1 = add(L, P0, -1) != {}
            ctl2 = add(M[1], times_poly(M[0], [(yd, 0, 1) for yd in e[1]] + [(yd, 0, -1) for yd in e[3]], D, Q)) != {}
            print(f"     controls: product without 1/(1-q^n Y) differs: {ctl1}; Ann_4 without e_4 term fails: {ctl2}")
            allok &= ctl1 and ctl2
        v = lowval(L)
        print(f"r={r} (y-degree <= {D}, q^{Q}; lowest q-power in mu_0 = {v}): "
              f"(a) reflection {'ok' if oka else 'FAIL'}; (b) q-shift {'ok' if okb else 'FAIL'}; "
              f"(c) Ann_{r} {'ok' if okc else 'FAIL'}; (d) q-difference {'ok' if okd else 'FAIL'}; "
              f"(e) (S_{r}) {'ok' if oke else 'FAIL'}", flush=True)
        allok &= oka and okb and okc and okd and oke
    print("all steps hold" if allok else "SOME STEP FAILS")


if __name__ == "__main__":
    main()
