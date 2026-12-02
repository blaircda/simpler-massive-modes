"""
Product-level checks of the spectral-flow charge (convergent products at |q| = 0.3, random torus points).

Fugacities: tau_h on high 8_s fermions, sigma on 8_v bosons, tau_2 on N2 (Z_8-frame v.4bar occupation, see
levi_t.py).  For a single charge Q = h n_h + beta N_B + a2 N2:  tau_h = tau^h, sigma = tau^beta, tau_2 = tau^a2.

(a) tau-refined Lemma Z1 (step 1 of the brief: the charge is conserved by the flow).  With
        T_k(x) = (-1)^k det_6(1 - q^(1-k) x^-1 g) hatS_k(q^(k-1) x)       (no charge on the BGG factor),
    check  -T_k / Z_8 = W_k(x; tau_h, sigma, tau_2)  with the closed form
        W_k = (1-q^k)/(1-q) det_6(1 - sigma q^k g)/det_6(1 - sigma q g) det_6(1 - q^(1-k) x^-1 g)
              * prod_{m=2}^{k-1}(1 - sigma q^m x) (1 - sigma q^(2k-1) x)^[k>=2] / prod_{i=0}^{k-2}(1 - sigma^-1 q^i x)
              * sigma^-(k-1) * G_k(tau_2) / H_k(tau_h),
        G_k = prod_{i=0}^{k-2} prod_y (1 + tau_2 q^(i+1/2) v y^-1),  H_k = prod_{i=1}^{k-1} prod_y (1 + tau_h q^(i+1/2) v y).
    At sigma = tau = 1 this is PROOF_Z Lemma Z1.  No tau monomial appears: N2 is exactly conserved.
(b) Test (ii), GKM congruences.  T_k and T_{k'} (k' = m+1-k) share the Z_8 boson pole x_m = sigma^-1 q^-m.
    Residue cancellation modulo (1 - chi), chi = sigma q^m x, with sector offsets b_k means
        tau^(b_k) W_k(x_m) + tau^(b_k') W_k'(x_m) = 0     for both roots v = +-x_m^(1/2), all y.
    i.e. W_k(x_m)/W_k'(x_m) = -tau^delta for one integer delta, independent of q and y.
    Adjacent sectors (k, k+1) are m = 2k; all pairs with m <= 12 are also reported.
Usage: gkm_check.py
"""
import cmath
import itertools
import math
import random
import sys

V8 = [tuple(2 * s if i == k else 0 for i in range(4)) for k in range(4) for s in (1, -1)]
SP = list(itertools.product((1, -1), repeat=4))
S8 = [w for w in SP if w.count(-1) % 2 == 0]
C8 = [w for w in SP if w.count(-1) % 2 == 1]
SIX = [w for w in V8 if w[0] == 0]
J = 90


def mono(s, w):
    r = 1
    for si, wi in zip(s, w):
        r *= si ** wi
    return r


def hatS(k, s, q, th, sg, t2, skip_x_mode=None):
    """hatS_k at torus point s (s[0] = v, x = v^2); skip_x_mode: drop the 8_v boson factor of weight (+2,0,0,0)
    at that mode (the common pole)."""
    r = q ** (k // 2 + 1) * (1 - q ** k) / (1 - q)
    for j in range(1, J):
        if j == k:
            continue
        for w in V8:
            if skip_x_mode == j and w == (2, 0, 0, 0):
                continue
            r /= (1 - sg * q ** j * mono(s, w))
    M = 0
    for m in range(1, (k + 1) // 2):
        if 2 * m >= k:
            continue
        M += 1
        a = k / 2 - m
        for w in C8:
            r *= (1 + (t2 if w[0] > 0 else 1 / t2) * q ** a * mono(s, w))
    r *= t2 ** (4 * M)
    if k % 2 == 0:
        r *= sum(t2 ** (w[0] + 2) * mono(s, w) for w in V8 + S8)
    for i in range(1, J):
        for w in S8:
            r *= (1 + th * q ** (k / 2 + i) * mono(s, w))
    return r


def det6(c, s):
    r = 1
    for w in SIX:
        r *= (1 - c * mono(s, w))
    return r


def T_over(k, s, q, th, sg, t2, m=None):
    """-T_k/Z_8 at s, computed from the products.  If m is given, the common pole factor (Z_8 boson x at mode m,
    = sector-k boson x at mode m-k+1 after the flow) is removed from both."""
    sk = list(s)
    sk[0] = s[0] * q ** ((k - 1) / 2)
    jk = None if m is None else m - k + 1
    Tk = (-1) ** k * det6(q ** (1 - k) / s[0] ** 2, s) * hatS(k, sk, q, th, sg, t2, skip_x_mode=jk)
    Z = hatS(1, s, q, th, sg, t2, skip_x_mode=m)
    return -Tk / Z


def W_cf(k, s, q, th, sg, t2):
    v = s[0]
    x = v * v
    ys = [mono(s, (0,) + w[1:]) for w in S8 if w[0] == 1]    # the four y of 4 (weights of v.4 divided by v)
    r = (1 - q ** k) / (1 - q) * det6(sg * q ** k, s) / det6(sg * q, s) * det6(q ** (1 - k) / x, s)
    for mm in range(2, k):
        r *= (1 - sg * q ** mm * x)
    if k >= 2:                                   # Z_8 has no x-boson at mode 1, so k = 1 lacks nothing
        r *= (1 - sg * q ** (2 * k - 1) * x)
    for i in range(0, k - 1):
        r /= (1 - q ** i * x / sg)
    r *= sg ** (-(k - 1))
    for i in range(0, k - 1):
        for y in ys:
            r *= (1 + t2 * q ** (i + 0.5) * v / y)
    for i in range(1, k):
        for y in ys:
            r /= (1 + th * q ** (i + 0.5) * v * y)
    return r


def rand_s(rng):
    return [cmath.exp(1j * rng.uniform(0, 2 * math.pi)) for _ in range(4)]


def charges():
    out = []
    for h, b, a2 in itertools.product(range(-3, 4), repeat=3):
        v = (h, b, a2)
        if v == (0, 0, 0) or math.gcd(math.gcd(abs(h), abs(b)), abs(a2)) != 1:
            continue
        if next(x for x in v if x != 0) < 0:
            continue
        out.append(v)
    return out


def main():
    rng = random.Random(20261202)
    q = 0.3 * cmath.exp(0.4j)
    tau = 1.27 * cmath.exp(0.9j)
    print("== (a) tau-refined Lemma Z1: -T_k/Z_8 = W_k closed form ==")
    worst = 0
    for k in range(1, 8):
        for trial in range(3):
            s = rand_s(rng)
            s[0] *= 0.9                       # generic |x|
            th, sg, t2 = tau ** rng.choice([1, 2, -1]), tau ** rng.choice([0, 1, -1]), tau ** rng.choice([1, -2, 3])
            a = T_over(k, s, q, th, sg, t2)
            b = W_cf(k, s, q, th, sg, t2)
            worst = max(worst, abs(a / b - 1))
    print(f"  k = 1..7, 3 random points x random charge fugacities each: max |ratio - 1| = {worst:.2e} "
          f"-> {'PASS' if worst < 1e-9 else 'FAIL'}")
    print("  (k = 1: W_1 = det_6(1 - x^-1 g) exactly)")
    if len(sys.argv) > 1 and sys.argv[1] == "a":
        return

    print("\n== (b) test (ii): GKM residue congruences  W_k(x_m) / W_{m+1-k}(x_m) = -tau^delta ? ==")
    pts = [rand_s(rng) for _ in range(3)]
    qs = [q, 0.22 * cmath.exp(-1.1j)]
    taus = [1.37, 0.71]                       # real tau: log(-r)/log(tau) has no branch ambiguity

    def ratio(k, kp, m, s, qq, tt, ch):
        h, b, a2 = ch
        th, sg, t2 = tt ** h, tt ** b, tt ** a2
        xm = 1 / (sg * qq ** m)
        res = []
        for sgn in (1, -1):
            ss = list(s)
            ss[0] = sgn * cmath.sqrt(xm)
            res.append(W_cf(k, ss, qq, th, sg, t2) / W_cf(kp, ss, qq, th, sg, t2))
        return res

    def verdict(k, kp, m, ch):
        """None if W_k/W_kp = -tau^delta for one integer delta at all sample points; else a reason."""
        deltas = set()
        for s in pts:
            for qq in qs:
                for tt in taus:
                    for r in ratio(k, kp, m, s, qq, tt, ch):
                        d = cmath.log(-r) / cmath.log(tt)
                        dr = round(d.real)
                        if abs(d - dr) > 1e-7:
                            return f"not a monomial (e.g. ratio {r:.4g})"
                        deltas.add(dr)
        return None if len(deltas) == 1 else f"delta varies {sorted(deltas)}"

    print("  control, tau = 1 (Lemma Z3):")
    ok1 = True
    for k in range(1, 7):
        for s in pts:
            for sgn in (1, -1):
                ss = list(s)
                ss[0] = sgn * cmath.sqrt(1 / q ** (2 * k))
                r = W_cf(k, ss, q, 1, 1, 1) / W_cf(k + 1, ss, q, 1, 1, 1)
                ok1 &= abs(r + 1) < 1e-9
    print(f"    W_k(q^-2k) = -W_(k+1)(q^-2k) at tau = 1: {'PASS' if ok1 else 'FAIL'}")

    chs = charges()
    print(f"  {len(chs)} primitive charge vectors (h, beta, a2) in [-3,3]^3 up to sign")
    passing = []
    for ch in chs:
        adj = [verdict(k, k + 1, 2 * k, ch) for k in range(1, 7)]
        if all(a is None for a in adj):
            allp = [verdict(k, m + 1 - k, m, ch) for m in range(2, 13) for k in range(1, (m + 1) // 2 + 1)
                    if k != m + 1 - k]
            passing.append((ch, sum(a is None for a in allp), len(allp)))
        first = next((k for k, a in enumerate(adj, 1) if a is not None), None)
        if ch in [(0, 0, 1), (1, 0, 1), (1, 0, 0), (0, 1, 0), (1, 1, 0), (1, 2, 1), (0, 1, 1), (1, 0, -1)]:
            print(f"   (h, beta, a2) = {ch}: adjacent pairs k=1..6: "
                  + ("all congruent" if first is None else f"first failure k={first},{first + 1}: {adj[first - 1]}"))
    print(f"  charge vectors passing every adjacent congruence k = 1..6: {[(p[0]) for p in passing] or 'none'}")
    for ch, n, N in passing:
        print(f"   {ch}: all pairs m <= 12: {n}/{N} congruent")
        h, b, a2 = ch
        ds = []
        for k in range(1, 7):
            r = W_cf(k, [cmath.sqrt(1 / q ** (2 * k))] + pts[0][1:], q, 1.37 ** h, 1.37 ** b, 1.37 ** a2) / \
                W_cf(k + 1, [cmath.sqrt(1 / q ** (2 * k))] + pts[0][1:], q, 1.37 ** h, 1.37 ** b, 1.37 ** a2)
            ds.append(round((cmath.log(-r) / math.log(1.37)).real))
        print(f"     adjacent delta_k (W_k/W_(k+1) = -tau^delta_k), k = 1..6: {ds}"
              f" -> residue cancellation needs b_(k+1) - b_k = delta_k")


if __name__ == "__main__":
    main()
