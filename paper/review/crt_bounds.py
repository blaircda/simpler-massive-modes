"""A priori bounds that make the CRT reconstructions of Thms 6.1 and 6.2 exact.

Reads no data. Prints log2 of each bound next to log2 of half the CRT modulus.

Part A (Thm 6.1, the S_k build to n=80, moduli 2^64 and 2^31-1).
  For k>=2, S_k = (1+q+...+q^{k-2})(1-q^k) F_k, with F_k a genuine Fock-space
  character (q^{e_k}, bosons 8_v at modes j!=k, fermion window, ground states,
  high fermions).  The irreducible multiplicity of a class in [q^d]F_k is at most
  the weight multiplicity there, which is at most the coefficient of the
  projection to the first two torus coordinates (all coefficients are >= 0).
  Coefficientwise F_k <= q^{e_k} * B * U * G, where
    B = prod_{j>=1} 1/det_{8v}(1-q^j g)      (all boson modes),
    U = prod_{a in Z/2, a>0} det_8(1+q^a g)  (8_s and 8_c project identically),
    G = 8_v + 8_s                            (ground states; used for every k).
  Hence |mult_lambda [q^d] S_k| <= 2(k-1) * max_{d'<=d-e_k} X(d'),
  X(d') = max over (a,b) of the coefficient of q^{d'} z1^a z2^b in B*U*G.
  Computed in float64 (all terms positive; relative rounding error < 1e-9,
  far below the margin).

Part B (Thm 6.2, the residue-form tight series, moduli = products of the
  primes of pole_sum/data_run/tight.py).
  By Cor. 5.4 / Lemma 5.3, |E_n| <= sum over blocks of the dimension series
  of the positive block products.  Each block is bounded coefficientwise by
  q^{v_s} [s+1]_q K(q), with v_s = 1+s/2 (s even), (3+s)/2 (s odd), and
    K = 16 (q;q)_inf^{-2} prod_j (1-q^j)^{-6} prod_{e in Z/2, e>0} (1+q^e)^16,
  since every positive fermion exponent of a block occurs at most 4 times for
  each of the 4 weights y, the boson products omit factors of (q;q)_inf^2
  prod (1-q^j)^6, and the factor (1-q^{s+1}) of Cor. 5.4 cancels one factor of
  (q;q)_inf.  Exact integer arithmetic.
"""
import math
import sys
import numpy as np

def log2(x):
    return math.log2(x) if x > 0 else float("-inf")

# ---------------- Part A ----------------
def part_a(nmax=80):
    G2 = 2 * nmax                      # doubled grade
    R = G2 + 4                         # doubled coordinate range
    W = 2 * R + 1
    P = np.zeros((G2 + 1, W, W))
    P[0, R, R] = 1.0
    vw = [(2, 0), (-2, 0), (0, 2), (0, -2)] + [(0, 0)] * 4   # 8_v projected (doubled)
    sw = [(1, 1), (1, -1), (-1, 1), (-1, -1)] * 2            # 8_s / 8_c projected

    def shift(A, a, b):
        out = np.zeros_like(A)
        sa = slice(max(a, 0), W + min(a, 0)); da = slice(max(-a, 0), W + min(-a, 0))
        sb = slice(max(b, 0), W + min(b, 0)); db = slice(max(-b, 0), W + min(-b, 0))
        out[..., sa, sb] = A[..., da, db]
        return out

    # ground states G = 8_v + 8_s
    Q = np.zeros_like(P)
    for (a, b) in vw + sw:
        Q += shift(P, a, b)
    P = Q
    # fermions U: factor (1 + q^e z^w), doubled grade step g = 2e >= 1
    for g in range(1, G2 + 1):
        for (a, b) in sw:
            P[g:] = P[g:] + shift(P[:-g], a, b)
    # bosons B: factor 1/(1 - q^j z^w), doubled step 2j
    for j in range(1, nmax + 1):
        g = 2 * j
        for (a, b) in vw:
            for t in range(g, G2 + 1):          # in increasing grade: geometric series
                P[t] += shift(P[t - g], a, b)
    X = P.reshape(G2 + 1, -1).max(axis=1)
    Xcum = np.maximum.accumulate(X)
    best = 0.0; arg = None
    for k in range(2, 2 * nmax + 2):
        ek = k // 2 + 1
        if 2 * ek > G2:
            break
        val = 2 * (k - 1) * Xcum[G2 - 2 * ek] * (1 + 1e-6)
        if val > best:
            best, arg = val, k
    M = 2**64 * (2**31 - 1)
    print(f"Part A (n<={nmax}): bound on |class multiplicity of S_k| = 2^{log2(best):.2f} (worst k={arg});"
          f" half modulus 2^{log2(M/2):.2f}; margin {log2(M/2)-log2(best):.1f} bits")
    return best

# ---------------- Part B ----------------
def series_K(D):
    """K(q) in doubled grades 0..D, exact integers."""
    K = [0] * (D + 1); K[0] = 16
    def mul_inv(step, power):      # multiply by (1 - q^step)^{-power}
        for _ in range(power):
            for t in range(step, D + 1):
                K[t] += K[t - step]
    def mul_plus(step, power):     # multiply by (1 + q^step)^{power}
        for _ in range(power):
            for t in range(D, step - 1, -1):
                K[t] += K[t - step]
    for j in range(1, D // 2 + 1):
        mul_inv(2 * j, 8)          # (q;q)^-2 and prod (1-q^j)^-6
    for g in range(1, D + 1):
        mul_plus(g, 16)            # (1+q^e)^16, e = g/2
    return K

def part_b(n_sp=160, n_si=130, primes=(2147483647, 2147483629, 2147483587, 2147483579)):
    D = 2 * max(n_sp, n_si)
    K = series_K(D)
    cum = [0] * (D + 2)            # cum[t] = sum_{i<=t} K[i]
    for t in range(D + 1):
        cum[t + 1] = cum[t] + K[t]
    def sK(s, t):                  # [q^{t/2}] [s+1]_q K = sum_{i=0}^{s} K[t-2i]
        if t < 0:
            return 0
        return sum(K[t - 2 * i] for i in range(s + 1) if t - 2 * i >= 0)
    def v2(s):                     # doubled valuation of a block
        return 2 + s if s % 2 == 0 else 3 + s
    M3 = primes[0] * primes[1] * primes[2]
    M4 = M3 * primes[3]
    # spinor, l = 1/2: weight q^{m l + k - 1}, m = 2k + s, s >= 0
    sp = {}
    for n in range(1, n_sp + 1):
        tot = 0
        for k in range(1, 2 * n + 2):
            for s in range(0, 2 * n + 2):
                t = 2 * n - 1 - (2 * k + s) - 2 * (k - 1) - v2(s)
                if t < 0:
                    break
                tot += sK(s, t)
        sp[n] = tot
    # singlet: weight q^{k-1}, m >= max(k,2), s = m - 2k, s = -1 gives 0
    si = {}
    for n in range(1, n_si + 1):
        tot = 0
        for k in range(1, 2 * n + 3):
            for m in range(max(k, 2), 4 * n + 4):
                s = m - 2 * k
                if s == -1:
                    continue
                st = s if s >= 0 else -s - 2
                t = 2 * n - 2 * (k - 1) - v2(st)
                if t < 0:
                    if s >= 0:
                        break
                    continue
                tot += sK(st, t)
        si[n] = tot
    def report(name, d, M, label):
        worst = max(d.values()); nw = max(d, key=lambda x: d[x])
        last_ok = max((n for n in d if all(d[m] < M // 2 for m in range(1, n + 1))), default=0)
        print(f"Part B {name}: max bound 2^{log2(worst):.2f} at n={nw}; half modulus ({label}) 2^{log2(M/2):.2f};"
              f" bound < M/2 for every n <= {last_ok}")
    report("spinor (merged)", sp, M3, "3 primes")
    report("spinor (merged)", sp, M4, "4 primes")
    report("singlet line", si, M3, "3 primes")
    # Part C: the edge series for n <= 80 are computed twice, by the S_k build
    # (moduli 2^64 and 2^31-1 = primes[0]) and by the residue form (primes[0..2]);
    # the two results agree (P80_vs_tight_singlet.txt, spinor_merged.txt), so the
    # true value is congruent to the common value modulo the lcm.
    L = 2**64 * primes[0] * primes[1] * primes[2]
    wsp = max(sp[n] for n in range(1, 81)); wsi = max(si[n] for n in range(1, 81))
    print(f"Part C (n<=80): lcm of the two moduli = 2^{log2(L):.2f}, half 2^{log2(L/2):.2f};"
          f" a priori bounds: spinor 2^{log2(wsp):.2f}, singlet 2^{log2(wsi):.2f};"
          f" both below: {wsp < L//2 and wsi < L//2}")
    for n in (70, 80, 100, 130, 136, 142, 143, 160):
        if n in sp:
            print(f"  spinor n={n}: bound 2^{log2(sp[n]):.2f}" + (f"; singlet bound 2^{log2(si[n]):.2f}" if n in si else ""))

def part_d(path="../../data/sk_tables/S80_d0.json.gz"):
    """Comparison step (reads the committed S_k class table): the largest
    reconstructed |class multiplicity| in the n<=80 build."""
    import gzip, json
    d = json.load(gzip.open(path))
    mx = max(abs(e[4]) for t in d["S"].values() for lst in t.values() for e in lst)
    print(f"Part D: largest reconstructed |class multiplicity| in S80_d0 = {mx} = 2^{log2(mx):.2f}")

if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "ab"
    if "b" in which:
        part_b()
    if "a" in which:
        part_a()
    if "d" in which:
        part_d()
