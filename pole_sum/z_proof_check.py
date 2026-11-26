"""
Numerical checks of the steps in pole_sum/PROOF_Z.md (the Regge-limit identity (Z)).

On the SO(8)' torus, x is the fugacity of the first coordinate (the one that carries l_2), v = x^(1/2),
and the SO(6) torus has spinor weights y (the 4, even number of minus signs) and y^(-1) (the 4bar).
All functions are evaluated as convergent products at a numerical q (|q| = 0.21) and random torus
points; nothing is fitted.  Checks:
  (a) rescaling:  S_k(q^(k-1) x) = Z_8(x) R_k(x)  (Lemma Z1), k = 2..8;
  (b) the residue identity  sum_{k=1}^{m} W_k(q^-m) = 0  and the pairing W_(m+1-k) = -W_k at
      x = q^-m, both square roots v = +-q^(-m/2), m = 2..12 (Lemma Z2);
  (c) the singlet-line identity (Sigma_Z) at two torus points, sum over |u| <= 60.
Reads no data.  Usage: z_proof_check.py
"""
import itertools
import random

import mpmath as mp

mp.mp.dps = 40
q = mp.mpf("0.21") * mp.exp(0.3j)
J = 300


def torus(seed):
    random.seed(seed)
    a = [mp.exp(1j * random.uniform(0, 6.28)) for _ in range(3)]
    s = [mp.sqrt(t) for t in a]
    Y = [s[0] ** e[0] * s[1] ** e[1] * s[2] ** e[2]
         for e in itertools.product((1, -1), repeat=3) if e.count(-1) % 2 == 0]
    return a, Y


a, Y = torus(1)
Yb = [1 / y for y in Y]


def det6(t):
    return mp.fprod([(1 - t * ai) * (1 - t / ai) for ai in a])


def det8v(t, x):
    return (1 - t * x) * (1 - t / x) * det6(t)


def det8s(t, v):        # 8_s = v 4 + v^-1 4bar
    return mp.fprod([1 + t * v * y for y in Y] + [1 + t / v * y for y in Yb])


def det8c(t, v):        # 8_c = v 4bar + v^-1 4
    return mp.fprod([1 + t * v * y for y in Yb] + [1 + t / v * y for y in Y])


def Z8(v):
    x, r = v * v, q
    for k in range(2, J):
        r /= det8v(q ** k, x)
    for k in range(1, J):
        r *= det8s(q ** (k + mp.mpf(1) / 2), v)
    return r


def Sk(k, v):
    x = v * v
    r = q ** (k // 2 + 1) * (1 - q ** (k - 1)) * (1 - q ** k) / (1 - q)
    for j in range(1, J):
        if j != k:
            r /= det8v(q ** j, x)
    m = 1
    while 2 * m < k:
        r *= det8c(q ** (mp.mpf(k) / 2 - m), v)
        m += 1
    if k % 2 == 0:
        r *= (x + 1 / x + sum(ai + 1 / ai for ai in a)) + sum(v * y for y in Y) + sum(y / v for y in Yb)
    for i in range(1, J):
        r *= det8s(q ** (mp.mpf(k) / 2 + i), v)
    return r


def G(k, v):
    return mp.fprod([1 + q ** (i + mp.mpf(1) / 2) * v * y for i in range(0, k - 1) for y in Yb])


def H(k, v):
    return mp.fprod([1 + q ** (i + mp.mpf(1) / 2) * v * y for i in range(1, k) for y in Y])


def Rk(k, v):
    x = v * v
    return ((-1) ** (k - 1) * (1 - q ** (k - 1)) * (1 - q ** k) / (1 - q) * det6(q ** k) / det6(q)
            * (1 - q ** (k - 1) * x) * (1 - q ** (2 * k - 1) * x) / ((1 - x) * (1 - q * x)) * G(k, v) / H(k, v))


def W(k, v):
    x = v * v
    if k == 1:
        return det6(1 / x)
    return ((1 - q ** k) / (1 - q) * det6(q ** k) * det6(q ** (1 - k) / x) / det6(q)
            * (1 - q ** (k - 1) * x) * (1 - q ** (2 * k - 1) * x) / ((1 - x) * (1 - q * x)) * G(k, v) / H(k, v))


def main():
    v0 = mp.mpf("1.3") * mp.exp(0.7j)
    worst = max(abs(Sk(k, q ** (mp.mpf(k - 1) / 2) * v0) / (Z8(v0) * Rk(k, v0)) - 1) for k in range(2, 9))
    print(f"(a) S_k(q^(k-1) x) = Z_8(x) R_k(x), k = 2..8: max relative deviation {mp.nstr(worst, 3)}")

    wsum, wpair = 0, 0
    for m in range(2, 13):
        for s in (1, -1):
            v = s * q ** (-mp.mpf(m) / 2)
            Ws = {k: W(k, v) for k in range(1, m + 2)}
            scale = max(abs(w) for w in Ws.values())
            wsum = max(wsum, abs(sum(Ws[k] for k in range(1, m + 1))) / scale)
            wpair = max(wpair, max(abs(Ws[k] + Ws[m + 1 - k]) for k in range(1, m + 1)) / scale,
                        abs(Ws[m + 1]) / scale)
    print(f"(b) m = 2..12, both roots: |sum_(k<=m) W_k(q^-m)| / max|W_k| <= {mp.nstr(wsum, 3)}; "
          f"pairing and W_(m+1) = 0 to {mp.nstr(wpair, 3)}")

    for seed in (1, 7):
        aa, YY = torus(seed)
        d6 = lambda t: mp.fprod([(1 - t * ai) * (1 - t / ai) for ai in aa])  # noqa: E731
        lhs = 0
        for u in range(-60, 61):
            if u == 0:
                continue
            w = q ** (mp.mpf(u) / 2)
            P = [mp.fprod([(1 + e * y * q ** (n + 1) * w) * (1 + e * y * q ** (n + 1) / w)
                           for y in YY for n in range(J)]) for e in (1, -1)]
            lhs += (-1) ** u * u * q ** (mp.mpf(u * u) / 2) * (w - 1 / w) * (P[0] + P[1]) / 2
        rhs = 2 * mp.fprod([1 - q ** j for j in range(1, J)]) ** 2 * mp.fprod([d6(q ** j) for j in range(1, J)])
        print(f"(c) (Sigma_Z) at torus point {seed}: relative deviation {mp.nstr(abs(lhs / rhs - 1), 3)} "
              f"(truncation |u| <= 60 contributes ~|q|^30)")


if __name__ == "__main__":
    main()
