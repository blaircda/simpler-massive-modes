"""
Item 1 of the audit follow-up (Corollary D, the case N = 0): numerical support for the GL(2) swap at j = 0,

    H_0(l', .) = - q^(l') * HH_(l')(0, .)          (l' >= 1 integer),

as functions on the SO(6) torus (hence for every SO(6) weight nu'), where both sides are their DEFINING series,
summed over the pole index k on the outside:

    H_0(l', .)     = sum_{k>=1} sum_{m>=max(k,2)} q^((m-k+1) l') a_{m,k},
    HH_(l')(0, .)  = sum_{k>=1} sum_{m>=max(k,2)} q^((k-1) l')   a_{m,k},
    a_{m,k} = pi_0( zeta_m W_k(q^-m) ),  pi_0 f = (f(v=+q^(-m/2)) + f(v=-q^(-m/2)))/2.

zeta_m and W_k are built from the defining products (PROOF_Z.md sec. 1, Lemma Z1), not from Lemma 7.0.
The proof (PROOF_POS.md sec. 7.2) reorders both double series by Cor. 7.0(i), |a_{m,k}| <= C |q|^(|m-2k|/2),
and applies Lemma Z3 (a_{m,m+1-k} = -a_{m,k}) at fixed m.  The check prints, for K = 4, 8, ..., KMAX, the
k-outer partial sums truncated at k <= K and the residual |H_0 + q^l' HH_l'|, which must decay roughly like
|q|^(K/2) (the tail bound of the proof).
Control: at l' = 0 the same two series are the singlet line (H_0(0) vs -H_0(0)); there the reordering is NOT
allowed (Theorem Z, sec. 7: the k-first sum is sum_s (s+1) alpha_s, the m-first sum is 0) and the residual
must stay of order 1.
Usage: cor_d_n0_convergence.py [KMAX=28] [q_abs=0.3]
"""
import sys
import random
import mpmath as mp

mp.mp.dps = 30
KMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 28
QABS = float(sys.argv[2]) if len(sys.argv) > 2 else 0.3
q = mp.mpf(QABS) * mp.exp(0.5j)
M = 2 * KMAX + int(2 * 16 / -mp.log10(QABS)) + 6       # inner m cutoff (tail < |q|^16 relative)
J = M + 70                                               # mode cutoff of the infinite products

rng = random.Random(20261204)
ang = [rng.uniform(0, 2 * mp.pi) for _ in range(3)]
y = [mp.exp(1j * a) for a in ang]
y.append(1 / (y[0] * y[1] * y[2]))                      # weights of the SO(6) spinor 4, prod y = 1
six = [y[a] * y[b] for a in range(4) for b in range(a + 1, 4)]

# powers of q: QH[n] = (q^(1/2))^n, built by repeated multiplication (one consistent branch of q^(1/2))
_sq = mp.sqrt(q)
QH = {0: mp.mpc(1)}
for n in range(1, 2 * J + 4 * M + 20):
    QH[n] = QH[n - 1] * _sq
    QH[-n] = QH[-n + 1] / _sq
Q = lambda e: QH[int(round(2 * e))]          # q^e for e in (1/2)Z


def det6(c):
    r = mp.mpc(1)
    for w in six:
        r *= (1 - c * w)
    return r


_B6 = None


def B6():
    """prod_{j>=2} 1/det6(1 - q^j g), independent of m."""
    global _B6
    if _B6 is None:
        r = mp.mpc(1)
        for j in range(2, J):
            r /= det6(Q(j))
        _B6 = r
    return _B6


def zeta(m, eps):
    x = Q(-m)
    v = eps * Q(-m / 2)
    r = q
    for j in range(2, J):
        if j != m:
            r /= (1 - Q(j) * x)
        r /= (1 - Q(j) / x)
    r *= B6()
    for i in range(1, J):
        for yy in y:
            r *= (1 + Q(i + 0.5) * v * yy) * (1 + Q(i + 0.5) / (v * yy))
    return r


def Wk(k, m, eps):
    x = Q(-m)
    v = eps * Q(-m / 2)
    r = (1 - Q(k)) / (1 - q) * det6(Q(k)) * det6(Q(1 - k) / x) / det6(q)
    r *= (1 - Q(k - 1) * x) * (1 - Q(2 * k - 1) * x) / ((1 - x) * (1 - q * x))
    for i in range(0, k - 1):
        for yy in y:
            r *= (1 + Q(i + 0.5) * v / yy)
    for i in range(1, k):
        for yy in y:
            r /= (1 + Q(i + 0.5) * v * yy)
    return r


def main():
    print(f"cor_d_n0_convergence: q = {mp.nstr(q, 6)}, |q| = {QABS}, KMAX = {KMAX}, inner m <= {M}, modes < {J}")
    a = {}
    z = {m: (zeta(m, 1), zeta(m, -1)) for m in range(2, M + 1)}
    MZ3 = min(M, 40)                     # full k-range only where Lemma Z3 is sanity-checked
    for m in range(2, M + 1):
        for k in range(1, (m if m <= MZ3 else min(m, KMAX)) + 1):
            a[(m, k)] = (z[m][0] * Wk(k, m, 1) + z[m][1] * Wk(k, m, -1)) / 2
    # sanity: Lemma Z3 at fixed m, and the Cor. 7.0(i) bound
    z3 = max(abs(sum(a[(m, k)] for k in range(1, m + 1))) for m in range(2, MZ3 + 1))
    ratio = max(abs(a[(m, k)]) / QABS ** (abs(m - 2 * k) / 2) for (m, k) in a)
    print(f"  Lemma Z3: max_(m<=40) |sum_k a_(m,k)| = {mp.nstr(z3, 3)};  max |a_(m,k)| / |q|^(|m-2k|/2) = {mp.nstr(ratio, 4)}")
    ok = True
    for lp in (0, 1, 2, 3):
        print(f"  l' = {lp}" + ("   (CONTROL: singlet line, reordering not allowed)" if lp == 0 else ""))
        last = None
        for K in list(range(4, KMAX + 1, 4)):
            H0 = sum(Q((m - k + 1) * lp) * a[(m, k)] for k in range(1, K + 1) for m in range(max(k, 2), M + 1))
            HH = sum(Q((k - 1) * lp) * a[(m, k)] for k in range(1, K + 1) for m in range(max(k, 2), M + 1))
            res = abs(H0 + Q(lp) * HH)
            print(f"    K = {K:3d}: |H_0| = {mp.nstr(abs(H0), 8):>12s}  |q^l' HH| = {mp.nstr(abs(Q(lp) * HH), 8):>12s}"
                  f"  residual = {mp.nstr(res, 3):>10s}   |q|^(K/2) = {QABS ** (K / 2):.2e}")
            last = res
        mfirst = abs(sum(Q((m - k + 1) * lp) * a[(m, k)] + Q(lp) * Q((k - 1) * lp) * a[(m, k)]
                         for m in range(2, MZ3 + 1) for k in range(1, m + 1)))
        print(f"    m-outer order, m <= {MZ3} (cancels at each m by Lemma Z3): residual = {mp.nstr(mfirst, 3)}")
        if lp == 0:
            ok &= last > 1e-3
        else:
            ok &= last < 2 * QABS ** (KMAX / 2)
    print("RESULT:", "PASS" if ok else "FAIL",
          "(residual -> 0 for l' >= 1 at the predicted rate; stays O(1) for the l' = 0 control)")


if __name__ == "__main__":
    main()
