"""
Checks for the singlet-line identity (Sigma_Z) of PROOF_Z.md, section 7, in the sharper form (S_r).

For r fermion species y_1..y_r let F_r(w) = prod_{n>=1} prod_i (1 + y_i q^n w)(1 + y_i q^n / w) and
    Lambda[F] = sum_p (-1)^p q^(-p(p+1)/2) [w^(2p)] F.
(S_r):  Lambda[F_r] = prod_{n>=1} prod_{i<j} (1 - q^n y_i y_j)                    (r <= 3)
(S_4):  Lambda[F_4] = prod_{n>=1} prod_{i<j} (1 - q^n y_i y_j) / (1 - q^n y_1 y_2 y_3 y_4).
(Sigma_Z) is (S_4) at y_1 y_2 y_3 y_4 = 1 (PROOF_Z.md section 7, Step 1).
  (a) (S_1), (S_2), (S_3): exact in q, with y formal, to order q^Q;
  (b) (S_4) at generic complex y (|y_i| != 1, prod y != 1), through the sampling form
      2 (q;q)^3 Lambda[F] = pi_0 sum_u (-1)^u u q^(u^2/2) (q^(u/2) - q^(-u/2)) F(q^(u/2)),
      evaluated as two well-poised bilateral series (Step 3).
Reads no data.  Usage: sigma_z_check.py
"""
import itertools
import random
from collections import defaultdict

import mpmath as mp


def exact(r, Q):
    """Lambda[F_r] / prod_{n,i<j}(1 - q^n y_i y_j) to order q^Q, y formal: returns dict (q-exp, y-exps) -> coeff."""
    Qt = Q + 3 * Q + 12
    poly = {(0, 0, (0,) * r): 1}

    def mul_lin(poly, qe, we, i):
        out = defaultdict(int)
        for (a, b, c), v in poly.items():
            out[(a, b, c)] += v
            if a + qe <= Qt:
                cc = list(c)
                cc[i] += 1
                out[(a + qe, b + we, tuple(cc))] += v
        return {k: v for k, v in out.items() if v}
    for n in range(1, Qt + 1):
        for i in range(r):
            poly = mul_lin(poly, n, 1, i)
            poly = mul_lin(poly, n, -1, i)
    S = defaultdict(int)
    for (a, b, c), v in poly.items():
        if b % 2:
            continue
        p = b // 2
        e = a - p * (p + 1) // 2
        if e <= Q:
            S[(e, c)] += (1 if p % 2 == 0 else -1) * v
    D = {k: v for k, v in S.items() if v}
    for n in range(1, Q + 1):
        for i, j in itertools.combinations(range(r), 2):
            yc = [0] * r
            yc[i] += 1
            yc[j] += 1
            out = defaultdict(int)
            for (e, c), v in D.items():
                k = 0
                while e + k * n <= Q:
                    out[(e + k * n, tuple(ci + k * yi for ci, yi in zip(c, yc)))] += v
                    k += 1
            D = {kk: vv for kk, vv in out.items() if vv}
    return D


def generic_r4(seed, q, J=300, S=60):
    random.seed(seed)
    y = [mp.exp(1j * random.uniform(0, 6.28)) * mp.mpf(random.uniform(0.8, 1.2)) for _ in range(4)]

    def poch(x, n):
        if n >= 0:
            return mp.fprod([1 - x * q ** j for j in range(n)])
        return 1 / mp.fprod([1 - x * q ** (-j) for j in range(1, -n + 1)])

    def pinf(x):
        return mp.fprod([1 - x * q ** j for j in range(J)])

    def pieces(y):
        Y = mp.fprod(y)
        b = [-1 / t for t in y]
        bo = [bi * mp.sqrt(q) for bi in b]
        C = lambda s, bb, a: mp.fprod([poch(bi, s) / poch(a * q / bi, s) for bi in bb])  # noqa: E731
        Te = sum(s * (1 - q ** (2 * s)) * (q * Y) ** s * C(s, b, 1) for s in range(-S, S + 1))
        To = sum((2 * s + 1) * (1 - q ** (2 * s + 1)) * (q * Y) ** s * C(s, bo, q) for s in range(-S, S + 1))
        F1 = mp.fprod([pinf(-q * t) ** 2 for t in y])
        Fh = mp.fprod([pinf(-q * mp.sqrt(q) * t) * pinf(-mp.sqrt(q) * t) for t in y])
        return -2 * F1 * Te + Fh * To
    lhs = (pieces(y) + pieces([-t for t in y])) / 2
    Y = mp.fprod(y)
    rhs = 2 * pinf(q) ** 3 * mp.fprod([pinf(q * y[i] * y[j]) for i in range(4) for j in range(i + 1, 4)]) / pinf(q * Y)
    return abs(lhs / rhs - 1)


def main():
    for r, Q in ((1, 10), (2, 8), (3, 7)):
        D = exact(r, Q)
        ok = D == {(0, (0,) * r): 1}
        print(f"(a) (S_{r}) exact to q^{Q}: " + ("holds" if ok else f"FAILS: {sorted(D.items())[:6]}"), flush=True)
    mp.mp.dps = 40
    q = mp.mpf("0.2") * mp.exp(0.5j)
    for seed in (5, 11):
        print(f"(b) (S_4) at generic y (seed {seed}): relative deviation {mp.nstr(generic_r4(seed, q), 3)}", flush=True)


if __name__ == "__main__":
    main()
