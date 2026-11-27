"""
Executed check of the singlet-line limit argument of PROOF_Z.md section 7 (the "Abel step", now
written as a partial-sum argument, Proposition 7.1).

a_{m,k} = pi_0( zeta_m W_k(q^-m) ), m >= max(k, 2), is the (m,k) term of the double series for
D(0) = -sum_k sum_m a_{m,k}  (l = 0, so q^(ml) = 1).  With b_{k,s} = a_{2k+s,k}:
  (1) the closed form of a_{m,k} (Lemma 7.0) agrees with zeta_m W_k computed from the products of
      z_proof_check.py;
  (2) the uniform bound |b_{k,s}| <= C |q|^(|s|/2) (k >= 1, s >= -k): prints max |b| |q|^(-|s|/2);
  (3) b_{k,s} -> alpha_s as k -> infinity (closed form of alpha_s in PROOF_Z.md section 7);
  (4) the partial sums sum_{k<=K} c_k, c_k = sum_m a_{m,k}, against the limit
      sum_{s>=0} (s+1) alpha_s of Proposition 7.1, and that limit against q/(1-q) (equivalent to (Sigma_Z));
  (5) the region decomposition used in the proof: sum_{k<=K} c_k = Sigma_A - Sigma_B exactly.
All at numerical q (|q| = 0.21) and a random torus point (seed 1 of z_proof_check.py), as functions
on the torus.  Reads no data.  Usage: abel_step_check.py
"""
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import z_proof_check as zp  # noqa: E402  (library use only: products det6, det8v, det8s, W)

q = zp.q
J = zp.J
half = mp.mpf(1) / 2


def zeta(m, v):
    """[(1 - q^m x) Z_8(x)] at x = v^2 = q^-m, from the products."""
    x, r = v * v, q
    for j in range(2, J):
        if j == m:
            r /= (1 - q ** j / x) * zp.det6(q ** j)
        else:
            r /= zp.det8v(q ** j, x)
    for i in range(1, J):
        r *= zp.det8s(q ** (i + half), v)
    return r


_D6 = None


def D6f():
    global _D6
    if _D6 is None:
        _D6 = mp.fprod([zp.det6(q ** j) for j in range(1, J)])
    return _D6


def poch(z, n=None):
    if n is None:
        n = J
    return mp.fprod([1 - z * q ** j for j in range(n)])


_cache = {}


def cached(key, fn):
    if key not in _cache:
        _cache[key] = fn()
    return _cache[key]


def a_closed(m, k, eps):
    """Closed form (Lemma 7.0) of zeta_m W_k(q^-m) at v = eps q^(-m/2); y -> eps y."""
    Ys = [eps * y for y in zp.Y]
    s = m - 2 * k
    D6 = D6f()
    pre = (q * (-1) ** m * q ** ((m - 2) * (m - 1) // 2)
           / (poch(q, m - 2) * cached("pq", lambda: poch(q)) * cached(("pm", m), lambda: poch(q ** (m + 2)))) / D6
           * zp.det6(q ** k) * zp.det6(q ** (m + 1 - k)) * (1 - q ** k) / (1 - q)
           * (1 - q ** (k - 1 - m)) * (1 - q ** (2 * k - 1 - m)) / ((1 - q ** (-m)) * (1 - q ** (1 - m))))
    hi = cached(("hi", s, eps), lambda: mp.fprod([poch(-y * q ** ((1 - s) * half)) for y in Ys]))  # (-y q^((1-s)/2); q)_inf
    lo = mp.fprod([poch(-y * q ** ((s + 3) * half), k - 1) for y in Ys])    # (-y q^((s+3)/2); q)_(k-1)
    tail = cached(("tail", m, eps),
                  lambda: mp.fprod([1 + q ** (i + half + m * half) / y for i in range(1, J - m // 2) for y in Ys]))
    g = q ** (-2 * (k - 1) * (k + s + 1))
    return pre * hi * lo * tail * g


def a_prod(m, k, eps):
    v = eps * q ** (-mp.mpf(m) / 2)
    return zeta(m, v) * zp.W(k, v)


def a(m, k):
    return (a_closed(m, k, 1) + a_closed(m, k, -1)) / 2


def alpha(s):
    D6 = D6f()
    pre = ((-1) ** (s + 1) * (q ** (mp.mpf(s * s + 3 * s + 4) / 2) - q ** (mp.mpf(s * s + s + 2) / 2))
           / ((1 - q) * poch(q) ** 2 * D6))
    out = 0
    for eps in (1, -1):
        out += mp.fprod([poch(-eps * y * q ** ((1 - s) * half)) * poch(-eps * y * q ** ((3 + s) * half))
                         for y in zp.Y])
    return pre * out / 2


def main():
    # (1) closed form vs products
    dev = 0
    for m in range(2, 15):
        for eps in (1, -1):
            row = {k: (a_closed(m, k, eps), a_prod(m, k, eps)) for k in range(1, m + 1)}
            scale = max(abs(y) for x, y in row.values())
            dev = max(dev, max(abs(x - y) for x, y in row.values()) / scale)
    print(f"(1) closed form of zeta_m W_k(q^-m) vs products, 2 <= m <= 14, both roots: "
          f"max deviation relative to the largest term of the row {mp.nstr(dev, 3)}", flush=True)

    Mmax = 64
    A = {}
    for m in range(2, Mmax + 1):
        for k in range(1, m + 1):
            A[(m, k)] = a(m, k)
    # (2) uniform bound
    worst = max(abs(v) * abs(q) ** (-abs(m - 2 * k) / mp.mpf(2)) for (m, k), v in A.items())
    print(f"(2) max over 2 <= m <= {Mmax}, 1 <= k <= m of |a_(m,k)| |q|^(-|m-2k|/2) = {mp.nstr(worst, 5)}",
          flush=True)
    # (3) b_{k,s} -> alpha_s
    al = {s: alpha(s) for s in range(-30, 31)}
    print("(3) |b_(k,s) - alpha_s| for k = 5, 10, 20, 30:", flush=True)
    for s in (-6, -3, -2, 0, 1, 4):
        row = []
        for k in (5, 10, 20, 30):
            m = 2 * k + s
            if (m, k) in A:
                row.append(mp.nstr(abs(A[(m, k)] - al[s]), 3))
        print(f"    s = {s:3d}: alpha_s = {mp.nstr(al[s], 6)}; deviations {row}", flush=True)
    anti = max(abs(al[s] + al[-s - 2]) for s in range(-28, 29))
    print(f"    antisymmetry alpha_(-s-2) = -alpha_s: max deviation {mp.nstr(anti, 3)}; "
          f"alpha_(-1) = {mp.nstr(abs(al[-1]), 3)}", flush=True)
    # (4) partial sums
    limit = sum((s + 1) * (al[s] if s in al else alpha(s)) for s in range(0, 81))
    target = q / (1 - q)
    print(f"(4) sum_(s>=0) (s+1) alpha_s = {mp.nstr(limit, 12)};  q/(1-q) = {mp.nstr(target, 12)};  "
          f"difference {mp.nstr(abs(limit - target), 3)}", flush=True)
    for K in (2, 4, 8, 12, 16, 20):
        c = sum(A[(m, k)] for k in range(1, K + 1) for m in range(max(k, 2), Mmax + 1))
        # (5) region decomposition: A = {k <= K, m > 2K}, B = {K < k <= m <= 2K}
        SA = sum(A[(m, k)] for k in range(1, K + 1) for m in range(2 * K + 1, Mmax + 1))
        SB = sum(A[(m, k)] for m in range(2, 2 * K + 1) for k in range(K + 1, m + 1))
        Zrow = max(abs(sum(A[(m, k)] for k in range(1, m + 1))) for m in range(2, 2 * K + 1))
        print(f"    K = {K:2d}: sum_(k<=K) c_k = {mp.nstr(c, 12)}  |minus limit| = {mp.nstr(abs(c - limit), 3)}; "
              f"|sum - (Sigma_A - Sigma_B)| = {mp.nstr(abs(c - (SA - SB)), 3)}; "
              f"max_m |sum_k a_(m,k)| = {mp.nstr(Zrow, 3)}", flush=True)
    print("done")


if __name__ == "__main__":
    main()
