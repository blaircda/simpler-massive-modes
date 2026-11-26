"""
Is the truncation l_2 <= N of Conjecture C the parabolic BGG rule?

For an SO(10) virtual character X, K10(X) = det_8v(1 - z^(-1) g) X restricted to SO(2) x SO(8)' is
    K10(V_lambda) = sum_{w in W^P} det(w) z^((w.lambda)_1) chi_{(w.lambda)'},
W^P the 10 minimal coset representatives of W(D4)\\W(D5), w.lambda = w(lambda + rho) - rho.  So the
coefficients b(M; mu_8) of K10(X) on SO(8)'-dominant weights are alternating:
    b(w.lambda) = det(w) b(lambda),  and b = 0 where mu + rho is singular.

The untruncated pole sum at level n,
    U_n(M; mu_8) = delta_{M,0} delta_{mu_8,0} + sum_{k>=2} (-1)^k mult_{mu_8} [q^(n-kM)] S_k,
is defined on every SO(8)'-dominant mu_8 and M >= 0 (parity of mu_8 matching 2M).  Its values at
SO(10)-dominant weights (l_2 <= M) are the heads of Conjecture C.  This script tests whether its
values at the remaining weights (l_2 > M >= 0) are the BGG images of the kept ones, i.e. whether
U_n = K10(heads at level n) for M >= 0.  Signed l_5 throughout (no merging of conjugation classes).
Test (a): the full sum; test (b): each pole k separately (and the delta term alone).
Reads no data.  Usage: bgg_check.py [nmax]
"""
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sk_fast  # noqa: E402

RHO = (8, 6, 4, 2, 0)


def images(lam):
    """Non-trivial W^P images (doubled, first entry >= 0) of a dominant D5 weight, with det(w)."""
    v = [a + r for a, r in zip(lam, RHO)]
    out = []
    for i in range(5):
        for eps in (1, -1):
            if i == 0 and eps == 1:
                continue
            rest = v[:i] + v[i + 1:]
            if eps == -1:
                rest[3] = -rest[3]
            w = [eps * v[i]] + rest
            mu = tuple(a - r for a, r in zip(w, RHO))
            if mu[0] >= 0:
                out.append((mu, -1 if i % 2 else 1))
    return out


def dominant(mu):
    return mu[0] >= mu[1]


def untruncated(nmax, log):
    """{k: {doubled grade: {signed D4 class: mult}}} without truncation, grades <= 2 nmax."""
    ks = [k for k in range(2, 2 * nmax + 1) if 2 * nmax - 2 * sk_fast.e_k(k) >= 0]
    B = sk_fast.Builder(2 * nmax, log=log)
    out = {}
    for k in ks:
        G = 2 * nmax - 2 * sk_fast.e_k(k)
        F = B.internal(k, G)
        B.check_dims(k, F)
        ser = {}
        for d, f in enumerate(F):
            irr = B.T.decompose(f)
            nz = np.nonzero(irr[:B.T.size])[0]
            if len(nz):
                ser[d + 2 * sk_fast.e_k(k)] = {tuple(int(x) for x in B.T.W[i]): int(irr[i]) for i in nz}
        out[k] = ser
    return out


def level(S, n, ks, delta):
    U = {}
    if delta and n >= 0:
        U[(0, 0, 0, 0, 0)] = 1
    for k in ks:
        ser = S[k]
        sgn = 1 if k % 2 == 0 else -1
        for twoM in range(0, 2 * n + 1):
            cl = ser.get(2 * n - k * twoM)
            if not cl:
                continue
            for c, v in cl.items():
                if (c[0] - twoM) % 2 == 0:
                    key = (twoM,) + c
                    U[key] = U.get(key, 0) + sgn * v
    return {a: v for a, v in U.items() if v}


def compare(U):
    P = {}
    for lam, v in U.items():
        if dominant(lam):
            for mu, s in images(lam):
                P[mu] = P.get(mu, 0) + s * v
    P = {a: v for a, v in P.items() if v}
    nd = {a: v for a, v in U.items() if not dominant(a)}
    bad = sorted(set(nd.items()) ^ set(P.items()))
    return len(nd), bad


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 16
    t0 = time.time()
    S = untruncated(nmax, lambda s: None)
    print(f"built untruncated S_k, k = 2..{max(S)} [{time.time() - t0:.0f}s]", flush=True)
    ks = sorted(S)
    fails_a, fails_b = [], {}
    for n in range(1, nmax + 1):
        nnd, bad = compare(level(S, n, ks, True))
        if bad:
            fails_a.append(n)
        line = f"n={n}: (a) {nnd} non-dominant entries; " + ("BGG images" if not bad else f"{len(bad)} mismatches, e.g. {bad[:3]}")
        perpole = []
        for k in ks:
            nk, bk = compare(level(S, n, [k], False))
            if bk:
                fails_b.setdefault(k, []).append(n)
                perpole.append(k)
        line += "; (b) poles failing alone: " + (str(perpole) if perpole else "none")
        print(line, flush=True)
    print(f"(a) full pole sum: " + ("alternating at every n" if not fails_a else f"fails at n = {fails_a}"))
    print(f"(b) single poles failing: {fails_b if fails_b else 'none'}  [{time.time() - t0:.0f}s]")


if __name__ == "__main__":
    main()
