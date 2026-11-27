"""
Executed check of the proof of the tail identity (Pi'_j) (PROOF_A_B.md section 4.5).

All functions on the SO(8)' torus restricted to SO(2)_x x SO(6), x = v^2, at a numerical q and a
random SO(6) torus point; Laurent coefficients in v on |v| = 1 by FFT.  K_8(chi) = det_6(1 - g/x) chi.
For a function F and j in Z/2, tail_j(F) = sum_{l > j, l = j mod 1} [x^l] K_8(F).

  (1) Lemma Z2 for tails: for k >= 2 (k = 1 is Z_8),
        tail_j(S^_k) = (-1)^(k+1) sum_{m>=k} q^((m-k+1)(j+1)) / (1 - q^(m-k+1)) pi_(2j)(zeta_m W_k(q^-m)),
      with S^_k = S_k / (1 - q^(k-1)), computed independently on both sides;
  (2) the row identity of the proof:  sum_{k=1}^{m} pi(zeta_m W_k(q^-m)) / ((1-q^k)(1-q^(m+1-k))) = 0;
  (3) (Pi'_j) itself, as functions on the SO(6) torus (so for every lower part at once):
        tail_j(Z_8) = (1-q) sum_{k>=2} (-1)^k q^((k-1)(j+1)) / (1-q^k) tail_j(S^_k),
      for j = -1/2, 0, 1/2, 1, 3/2, 2 (the proof covers every j > -1).  j = -1 is printed too: there the
      tail contains l = 0, the double series is only conditionally convergent, and the identity must fail;
      negative control: the same with 1/(1-q^k) replaced by 1/(1-q^(k-1)) must fail.
Reads no data.  Usage: tail_proof_check.py
"""
import itertools

import mpmath as mp
import numpy as np

q = 0.21 * np.exp(0.3j)
sq = np.sqrt(q)
J = 160
NF = 512
rng = np.random.default_rng(3)
A = np.exp(1j * rng.uniform(0, 2 * np.pi, 3))
s = np.sqrt(A)
Y = np.array([s[0] ** e[0] * s[1] ** e[1] * s[2] ** e[2]
              for e in itertools.product((1, -1), repeat=3) if e.count(-1) % 2 == 0])


def qp(t, e):
    """q^(e) for half-integer e (e given as float multiple of 1/2)."""
    return sq ** int(round(2 * e))


def det6(t):
    return np.prod([(1 - t * a) * (1 - t / a) for a in A], axis=0)


def det8v(t, x):
    return (1 - t * x) * (1 - t / x) * det6(t)


def det8s(t, v, Ys=Y):
    out = 1
    for y in Ys:
        out = out * (1 + t * v * y) * (1 + t / (v * y))
    return out


def det8c(t, v, Ys=Y):
    out = 1
    for y in Ys:
        out = out * (1 + t * v / y) * (1 + t * y / v)
    return out


def e_k(k):
    return k // 2 + 1


def Shat(k, v):
    x = v * v
    r = q ** e_k(k) * (1 - q ** k) / (1 - q) * np.ones_like(v)
    for jj in range(1, J):
        if jj != k:
            r = r / det8v(q ** jj, x)
    m = 1
    while 2 * m < k:
        r = r * det8c(qp(q, k / 2 - m), v)
        m += 1
    if k % 2 == 0:
        r = r * (x + 1 / x + np.sum(A + 1 / A) + sum(v * y for y in Y) + sum(1 / (v * y) for y in Y))
    for i in range(1, J):
        r = r * det8s(qp(q, k / 2 + i), v)
    return r


def Z8(v):
    x = v * v
    r = q * np.ones_like(v)
    for jj in range(2, J):
        r = r / det8v(q ** jj, x)
    for i in range(1, J):
        r = r * det8s(qp(q, i + 0.5), v)
    return r


def K8(F, v):
    x = v * v
    return np.prod([(1 - a / x) * (1 - 1 / (a * x)) for a in A], axis=0) * F


vgrid = np.exp(2j * np.pi * np.arange(NF) / NF)


def laurent(vals):
    """c[n] = [v^n], n in -NF/2..NF/2-1."""
    c = np.fft.fft(vals) / NF
    return {n: c[n % NF] for n in range(-NF // 2, NF // 2)}


def tail(c, j2):
    """sum over n = 2l > j2 = 2j with n = j2 mod 2."""
    return sum(val for n, val in c.items() if n > j2 and (n - j2) % 2 == 0)


# residue terms in mpmath: at v = +-q^(-m/2) the factors are of size |q|^(-m^2/4) and overflow doubles
mp.mp.dps = 30
qm = mp.mpc(q)
sqm = mp.sqrt(qm)
Am = [mp.mpc(a) for a in A]
Ym = [mp.mpc(y) for y in Y]


def det6m(t):
    return mp.fprod([(1 - t * a) * (1 - t / a) for a in Am])


def Wm(k, v):
    x = v * v
    if k == 1:
        return det6m(1 / x)
    G = mp.fprod([1 + sqm ** (2 * i + 1) * v / y for i in range(0, k - 1) for y in Ym])
    H = mp.fprod([1 + sqm ** (2 * i + 1) * v * y for i in range(1, k) for y in Ym])
    return ((1 - qm ** k) / (1 - qm) * det6m(qm ** k) * det6m(qm ** (1 - k) / x) / det6m(qm)
            * (1 - qm ** (k - 1) * x) * (1 - qm ** (2 * k - 1) * x) / ((1 - x) * (1 - qm * x)) * G / H)


_zc = {}


def zetam(m, v):
    key = (m, v)
    if key not in _zc:
        x, r = v * v, qm
        for jj in range(2, J):
            r /= (1 - qm ** jj / x) * det6m(qm ** jj) if jj == m else (1 - qm ** jj * x) * (1 - qm ** jj / x) * det6m(qm ** jj)
        for i in range(1, J):
            r *= mp.fprod([(1 + sqm ** (2 * i + 1) * v * y) * (1 + sqm ** (2 * i + 1) / (v * y)) for y in Ym])
        _zc[key] = r
    return _zc[key]


def a_mk(m, k, j2):
    """pi_(2j)(zeta_m W_k(q^-m)): (f(+) + (-1)^(2j) f(-)) / 2."""
    vp = sqm ** (-m)
    fp = zetam(m, vp) * Wm(k, vp)
    fm = zetam(m, -vp) * Wm(k, -vp)
    return complex((fp + (-1) ** (j2 % 2) * fm) / 2)


def finite(z):
    if not np.isfinite(z):
        raise SystemExit(f"non-finite value {z}")
    return z


def main():
    Kmax = 26
    cZ = laurent(K8(Z8(vgrid), vgrid))
    cS = {k: laurent(K8(Shat(k, vgrid), vgrid)) for k in range(2, Kmax + 1)}
    # (1) Lemma Z2 for tails, k = 2..6, j = 0, 1/2, 1
    Mmax = 60
    worst1 = 0
    for j2 in (0, 1, 2):
        for k in range(2, 7):
            lhs = tail(cS[k], j2)
            rhs = (-1) ** (k + 1) * sum(q ** ((m - k + 1) * (j2 + 2) / 2) / (1 - q ** (m - k + 1)) * a_mk(m, k, j2)
                                        for m in range(k, Mmax))
            worst1 = max(worst1, finite(abs(lhs - rhs) / abs(lhs)))
    print(f"(1) tail_j(S^_k) = residue expansion, k = 2..6, j = 0, 1/2, 1: max relative deviation {worst1:.2e}",
          flush=True)
    # (2) row identity
    worst2, scale2 = 0, 0
    for j2 in (0, 1):
        for m in range(2, 30):
            terms = [a_mk(m, k, j2) / ((1 - q ** k) * (1 - q ** (m + 1 - k))) for k in range(1, m + 1)]
            sc = max(abs(t) for t in terms)
            worst2 = max(worst2, finite(abs(sum(terms)) / sc))
    print(f"(2) sum_k pi(zeta_m W_k(q^-m)) / ((1-q^k)(1-q^(m+1-k))) = 0, m = 2..29, both parities: "
          f"max |sum| / max|term| = {worst2:.2e}", flush=True)
    # (3) (Pi'_j) as functions on the torus
    for j2 in (-2, -1, 0, 1, 2, 3, 4):
        lhs = tail(cZ, j2)
        rhs = (1 - q) * sum((-1) ** k * q ** ((k - 1) * (j2 + 2) / 2) / (1 - q ** k) * tail(cS[k], j2)
                            for k in range(2, Kmax + 1))
        ctl = (1 - q) * sum((-1) ** k * q ** ((k - 1) * (j2 + 2) / 2) / (1 - q ** (k - 1)) * tail(cS[k], j2)
                            for k in range(2, Kmax + 1))
        for z in (lhs, rhs, ctl):
            finite(z)
        print(f"(3) j = {j2 / 2:4}: tail_j(Z_8) = {complex(lhs):.12f}; |LHS - RHS| / |LHS| = "
              f"{abs(lhs - rhs) / abs(lhs):.2e}; control (1-q^(k-1)) off by {abs(lhs - ctl) / abs(lhs):.2e}",
              flush=True)
    print("done")


if __name__ == "__main__":
    main()
