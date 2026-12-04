"""
Item 2 of the audit follow-up (AUDIT_0312.md sec. 3.5): the block formula of pole_sum/complex/NOTE.md sec. 6,

    b(m,k) = q^(1-(k-1)k') LC(k,k'),        m >= 2,  1 <= k <= m/2,  k' = m+1-k,  s = m-2k >= 0,

where b(m,k) = zeta_m W_k(q^-m) at v = +q^(-m/2) and LC is the COV-LC fixed-point product at (z,x) = (q^-k, q^-k').

(a) Symbolic in general (k, s) (sympy): every step of the written proof.
    bosons:   z- and x-boson flips, their sign and q-power, the conjugate bosons, the ghosts, the Kostant kernel,
              and the multiset identity  {1..m}\\{k,k'} + {m+1} + [m+2,inf) + {k,k'} = [1,inf);
    fermions: the three exponent alignments;
    monomial: (s^2+s+2)/2 - [C(k,2)+C(k',2)-(s+1)] = 1-(k-1)k'  and the total sign (-1)^s (-1)^m = +1.
(b) Exact, untruncated comparison of infinite products for every (m,k) with m <= MMAX.  A product is a sign, a
    monomial and a finite list of factor families (1 - q^e g^w)^(-n) / (1 + q^e g^w)^n over arithmetic
    progressions of e (step 1), finite or infinite.  Negative-exponent factors are flipped.  Two products are
    compared by expanding every family below a cut E beyond all finite ends and infinite starts, and comparing the
    infinite tails by (kind, weight, e mod 1, multiplicity).  This is an exact identity of formal infinite
    products, with no series truncation (unlike fpmatch.py, which compares exponents <= 34).
    Three products per (m,k): DEF (zeta_m W_k from the defining products of PROOF_Z.md sec. 1 and Lemma Z1),
    L3 ((-1)^s times Lemma 3 of PROOF_POS.md), LC (COV-LC of complex/NOTE.md sec. 6).  Checked:
    DEF == (-1)^s L3, and DEF == q^(1-(k-1)k') LC.
(c) Negative controls: LC with the ghost started at t = 1; the monomial q^(-(k-1)k'); LC without 1/(1-q).
Nothing is imported from pole_sum/complex; no data are read.
Usage: fpmatch_proof.py [MMAX=40]
"""
import sys
import itertools
from fractions import Fraction as Fr
from collections import defaultdict
import sympy as sp

MMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 40
INF = None

# SO(6) torus weights in the orthogonal basis
Z3 = (Fr(0),) * 3
SIX = [tuple(Fr(sg) if i == a else Fr(0) for i in range(3)) for a in range(3) for sg in (1, -1)]
FOUR = [tuple(Fr(s, 2) for s in sg) for sg in itertools.product((1, -1), repeat=3) if sg.count(-1) % 2 == 0]
neg = lambda w: tuple(-a for a in w)
add = lambda a, b: tuple(x + y for x, y in zip(a, b))
FOURB = [neg(y) for y in FOUR]


class Prod:
    """sign * q^e0 * g^w0 * prod families.  family: (kind, w, e_start, length or None, n):
       kind 'B': prod_{r<length} (1 - q^(e_start+r) g^w)^(-n);  kind 'F': prod (1 + q^(e_start+r) g^w)^n."""

    def __init__(self):
        self.sign, self.e0, self.w0 = 1, Fr(0), Z3
        self.fam = []

    def mono(self, e, sign=1):
        self.e0 += Fr(e)
        self.sign *= sign
        return self

    def add(self, kind, ws, e, length, n=1):
        for w in ws:
            self.fam.append((kind, w, Fr(e), length, n))
        return self

    def mul(self, o, power=1):
        p = Prod()
        p.sign = self.sign * (o.sign ** (power % 2))
        p.e0 = self.e0 + power * o.e0
        p.w0 = add(self.w0, tuple(power * a for a in o.w0))
        p.fam = self.fam + [(kd, w, e, L, power * n) for (kd, w, e, L, n) in o.fam]
        return p

    def normal(self):
        """flip negative exponents, expand below the cut, tails by key.  Returns a hashable normal form."""
        sign, e0, w0 = self.sign, self.e0, self.w0
        E = Fr(0)
        for (kd, w, e, L, n) in self.fam:
            E = max(E, e + (L if L is not None else 0) + 1, -e + 1)
        E = Fr(int(E) + 2)
        single = defaultdict(int)
        tails = defaultdict(int)
        for (kd, w, e, L, n) in self.fam:
            r = 0
            while (L is None or r < L) and e + r < E:
                ee, ww = e + r, w
                if ee < 0 or (ee == 0 and ww < Z3):
                    if kd == "B":    # 1/(1-W)^n = (-W^-1)^n / (1-W^-1)^n
                        sign *= (-1) ** (n % 2)
                        e0 -= n * ee
                        w0 = add(w0, tuple(-n * a for a in ww))
                    else:            # (1+W)^n = W^n (1+W^-1)^n
                        e0 += n * ee
                        w0 = add(w0, tuple(n * a for a in ww))
                    ee, ww = -ee, neg(ww)
                assert not (kd == "B" and ee == 0 and ww == Z3), "pole at q^0"
                single[(kd, ww, ee)] += n
                r += 1
            if L is None:
                tails[(kd, w, e % 1)] += n
            # finite families never reach E by construction of E
        single = {k: v for k, v in single.items() if v}
        tails = {k: v for k, v in tails.items() if v}
        return (sign, e0, w0, frozenset(single.items()), frozenset(tails.items()))


def DEF(m, k):
    """zeta_m W_k(q^-m) at v = +q^(-m/2) from the defining products (x-variable of T_k)."""
    p = Prod().mono(1)                                   # Z_8 prefactor q
    # Z_8 x-bosons 1/(1 - q^j x), j >= 2, at x = q^-m, with (1 - q^m x) removed;  1/(1 - q^j/x)
    if m > 2:
        p.add("B", [Z3], 2 - m, m - 2)                   # j = 2..m-1
    p.add("B", [Z3], 1, INF)                              # j = m+1.. : exponent j-m >= 1
    p.add("B", [Z3], 2 + m, INF)                          # 1/x bosons
    p.add("B", SIX, 2, INF)                               # 6-bosons j >= 2
    # Z_8 fermions prod_{i>=1} det_{8s}(1+q^(i+1/2) g), 8s = v 4 + v^-1 4b, v = q^(-m/2)
    p.add("F", FOUR, Fr(3, 2) - Fr(m, 2), INF)
    p.add("F", FOURB, Fr(3, 2) + Fr(m, 2), INF)
    # W_k(x): (1-q^k)/(1-q) det6(1-q^k g) det6(1-q^(1-k) x^-1 g)/det6(1-qg) (1-q^(k-1)x)(1-q^(2k-1)x)/((1-x)(1-qx))
    p.add("B", [Z3], k, 1, -1).add("B", [Z3], 1, 1, 1)
    p.add("B", SIX, k, 1, -1).add("B", SIX, 1 - k + m, 1, -1).add("B", SIX, 1, 1, 1)
    p.add("B", [Z3], k - 1 - m, 1, -1).add("B", [Z3], 2 * k - 1 - m, 1, -1)
    p.add("B", [Z3], -m, 1, 1).add("B", [Z3], 1 - m, 1, 1)
    # G_k = prod_{i=0}^{k-2} prod_y (1 + q^(i+1/2) v y^-1);  1/H_k = prod_{i=1}^{k-1} prod_y (1 + q^(i+1/2) v y)^-1
    if k >= 2:
        p.add("F", FOURB, Fr(1, 2) - Fr(m, 2), k - 1)
        p.add("F", FOUR, Fr(3, 2) - Fr(m, 2), k - 1, -1)
    return p


def L3(m, k):
    """Lemma 3 closed form, = (-1)^s b(m,k)."""
    s, kp = m - 2 * k, m + 1 - k
    p = Prod().mono(Fr(s * s + s + 2, 2))
    p.add("B", [Z3], s + 1, 1, -1).add("B", [Z3], 1, 1, 1)          # [s+1]_q
    for j in range(1, m + 1):
        if j not in (k, kp):
            p.add("B", [Z3], j, 1)
    p.add("B", [Z3], 1, INF).add("B", [Z3], m + 2, INF)            # (q;q)_inf (q^(m+2);q)_inf
    p.add("B", SIX, 1, INF)
    p.add("B", SIX, k, 1, -1).add("B", SIX, kp, 1, -1)              # remove modes k, k' of the 6-bosons
    p.add("F", FOUR, Fr(1 - s, 2), INF)
    if k >= 2:
        p.add("F", FOUR, Fr(s + 3, 2), k - 1)
    p.add("F", FOURB, 1 + Fr(m + 1, 2), INF)
    return p


def LC(m, k, ghost_t0=0, with_1mq=True):
    """COV-LC at z = q^-k, x = q^-k'."""
    kp = m + 1 - k
    p = Prod()
    # z bosons 1/(1 - q^j z), j >= 1, j != k ; 1/z bosons ; same for x ; 6-bosons ; ghosts (q;q)^2
    if k > 1:
        p.add("B", [Z3], 1 - k, k - 1)
    p.add("B", [Z3], 1, INF)
    p.add("B", [Z3], 1 + k, INF)
    if kp > 1:
        p.add("B", [Z3], 1 - kp, kp - 1)
    p.add("B", [Z3], 1, INF)
    p.add("B", [Z3], 1 + kp, INF)
    p.add("B", SIX, 1, INF)
    p.add("B", [Z3], 1, INF, -2)
    # Kostant kernel (1 - x/z)(1 - 1/(zx)) det6(1 - g/z) det6(1 - g/x)
    p.add("B", [Z3], k - kp, 1, -1).add("B", [Z3], k + kp, 1, -1)
    p.add("B", SIX, k, 1, -1).add("B", SIX, kp, 1, -1)
    if with_1mq:
        p.add("B", [Z3], 1, 1, 1)
    zx, zox = Fr(k + kp, 2), Fr(kp - k, 2)
    p.add("F", FOURB, 1 + zx, INF)       # (zx)^-1/2 4b,     r >= 1
    p.add("F", FOUR, 1 - zox, INF)       # z^-1/2 x^1/2 4,   r >= 1
    p.add("F", FOUR, 1 + zox, INF)       # z^1/2 x^-1/2 4,   r >= 1
    p.add("F", FOUR, ghost_t0 + zx, INF, -1)   # / prod_{t >= t0} (zx)^-1/2 4
    return p


def part_a():
    k, s, j = sp.symbols("k s j", integer=True, positive=True)
    kp = k + s + 1
    m = 2 * k + s
    q = sp.Symbol("q")
    C2 = lambda a: a * (a - 1) / 2
    res = {}
    # z bosons j < k flipped: 1/(1-q^(j-k)) = -q^(k-j)/(1-q^(k-j)); total q-power sum_{j=1}^{k-1}(k-j) = C(k,2)
    res["z flip power C(k,2)"] = sp.simplify(sp.summation(k - j, (j, 1, k - 1)) - C2(k)) == 0
    res["x flip power C(k',2)"] = sp.simplify(sp.summation(kp - j, (j, 1, kp - 1)) - C2(kp)) == 0
    # flip count (k-1)+(k'-1) = m-1 -> sign (-1)^(m-1); kernel (1-q^(k-k')) = -q^-(s+1)(1-q^(s+1)) adds one sign
    res["flip count = m-1"] = sp.simplify((k - 1) + (kp - 1) - (m - 1)) == 0
    res["kernel factor"] = sp.simplify((1 - q ** (k - kp)) + q ** (-(s + 1)) * (1 - q ** (s + 1))) == 0
    res["k+k' = m+1"] = sp.simplify(k + kp - (m + 1)) == 0
    # multiset {1..m}\{k,k'} + {m+1} + [m+2,inf) + {k,k'} = [1,inf):  needs 1 <= k < k' <= m
    res["1 <= k < k' <= m"] = sp.simplify(kp - k - (s + 1)) == 0 and sp.simplify(m - kp - (k - 1)) == 0
    # fermions
    res["(zx)^-1/2 = q^((m+1)/2)"] = sp.simplify((k + kp) / sp.Integer(2) - (m + 1) / sp.Integer(2)) == 0
    res["r-(s+1)/2 = (1-s)/2 + (r-1)"] = sp.simplify((kp - k) / sp.Integer(2) - (s + 1) / sp.Integer(2)) == 0
    res["(m+1)/2 = (s+1)/2 + k  (ghost t <-> r = t+k)"] = sp.simplify((m + 1) / sp.Integer(2)
                                                                       - (s + 1) / sp.Integer(2) - k) == 0
    res["window r=1..k-1 -> (s+3)/2 + (r-1)"] = sp.simplify((1 + (s + 1) / sp.Integer(2)) - (s + 3) / sp.Integer(2)) == 0
    # monomial
    mono = (s ** 2 + s + 2) / sp.Integer(2) - (C2(k) + C2(kp) - (s + 1)) - (1 - (k - 1) * kp)
    res["monomial identity"] = sp.expand(mono) == 0
    # sign: LC bosons carry (-1)^(m-1) * (-1) = (-1)^m; b = (-1)^s * L3 and L3 = (-1)^m q^(...) LC -> (-1)^(s+m)=+1
    res["(-1)^(s+m) = +1"] = sp.simplify((s + m - 2 * k) - 2 * s) == 0
    print("(a) symbolic steps for general (k, s), s >= 0, k >= 1 (sympy):")
    for kk, v in res.items():
        print(f"    {kk}: {v}")
    return all(res.values())


def part_b():
    n = 0
    bad1, bad2 = [], []
    c_ghost = c_mono = c_1mq = 0
    for m in range(2, MMAX + 1):
        for k in range(1, m // 2 + 1):
            s, kp = m - 2 * k, m + 1 - k
            n += 1
            d = DEF(m, k).normal()
            l3 = L3(m, k).mono(0, (-1) ** s).normal()
            if d != l3:
                bad1.append((m, k))
            lc = LC(m, k).mono(1 - (k - 1) * kp).normal()
            if d != lc:
                bad2.append((m, k))
            if LC(m, k, ghost_t0=1).mono(1 - (k - 1) * kp).normal() != d:
                c_ghost += 1
            if LC(m, k).mono(-(k - 1) * kp).normal() != d:
                c_mono += 1
            if LC(m, k, with_1mq=False).mono(1 - (k - 1) * kp).normal() != d:
                c_1mq += 1
    print(f"(b) exact untruncated product identities, all (m,k) with 2 <= m <= {MMAX}, 1 <= k <= m/2: {n} blocks")
    print(f"    DEF == (-1)^s * Lemma 3: {n - len(bad1)}/{n}" + (f"  mismatches {bad1[:5]}" if bad1 else ""))
    print(f"    DEF == q^(1-(k-1)k') * COV-LC: {n - len(bad2)}/{n}" + (f"  mismatches {bad2[:5]}" if bad2 else ""))
    print(f"(c) controls (must all differ): ghost from t=1: {c_ghost}/{n};  monomial q^(-(k-1)k'): {c_mono}/{n};"
          f"  without 1/(1-q): {c_1mq}/{n}")
    return not bad1 and not bad2 and c_ghost == n and c_mono == n and c_1mq == n


if __name__ == "__main__":
    a = part_a()
    b = part_b()
    print("RESULT:", "PASS" if a and b else "FAIL")
