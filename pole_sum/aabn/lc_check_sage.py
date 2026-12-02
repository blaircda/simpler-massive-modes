"""
Convention check (not a criterion): reproduce AABN sec. 6.2 from the transcribed tables.
Twist t -> t~ with K = 2 mu_1 on (lambda, omega, theta, p) and K = 4 mu_1 on the non-zero modes of dx
(AABN eq. (twist); mu_1 = light-cone boost weight = first orthogonal coordinate), then restrict to SO(8)
(drop mu_1).  AABN claim:  Z~_h = (-t~^2 + t~^6) Z_lc,h,
    Z_lc = (8_v - 8_a) prod_n (1-q^n)^{8_s} / (1-q^n)^{8_v}   (8_a = the other spinor).
Checked for h <= HMAX as SO(8) weight multisets, for both spinor assignments.
Run: ../../bin/sage-run lc_check_sage.py [HMAX]
"""
import itertools
import json
import os
import sys
from collections import defaultdict

from sage.all import WeylCharacterRing

HERE = os.path.dirname(os.path.abspath(sys.argv[0]))
HMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 3
R = WeylCharacterRing("D5", style="coroots")
tab = json.load(open(os.path.join(HERE, "aabn_tables.json")))
_wm = {}


def wts(a):
    """doubled weights of irrep with Dynkin labels a."""
    a = tuple(a)
    if a not in _wm:
        _wm[a] = {tuple(int(2 * x) for x in w.to_vector()): int(m) for w, m in R(*a).weight_multiplicities().items()}
    return _wm[a]


def twist(chi_terms, tpow, kfac):
    """[(coeff, dynkin)] at t^tpow -> {(t~ power, 8-weight): mult}; t~ power = tpow + kfac*mu1 (mu1 doubled/2)."""
    out = defaultdict(int)
    for c, a in chi_terms:
        for w, m in wts(a).items():
            out[(tpow + kfac * w[0] // 2, w[1:])] += c * m
    return out


def mul(A, B):
    out = defaultdict(int)
    for (ta, wa), x in A.items():
        for (tb, wb), y in B.items():
            out[(ta + tb, tuple(p + q for p, q in zip(wa, wb)))] += x * y
    return {k: v for k, v in out.items() if v}


def add(A, B):
    out = defaultdict(int, A)
    for k, v in B.items():
        out[k] += v
    return {k: v for k, v in out.items() if v}


# twisted pure-spinor numerators (K = 2 mu_1 -> t~ power += doubled mu_1)
Ptw = {}
for h in range(HMAX + 1):
    acc = {}
    for tp, c, a, d in tab["P"][str(h)]:
        acc = add(acc, twist([(c, a)], tp, 2))
    Ptw[h] = acc

# single-mode twisted characters
S16 = wts((0, 0, 0, 0, 1))
S16b = wts((0, 0, 0, 1, 0))
Vw = wts((1, 0, 0, 0, 0))


def mode_factor(n, maxq):
    """prod over one mode number n of Lambda_{-q^n t}(16) Lambda_{-q^n/t}(16bar) Sym_{q^n}(10), twisted;
    returns {qdeg: {(t~, w8): mult}}.  Built letter by letter (weights)."""
    F = {0: {(0, (0, 0, 0, 0)): 1}}
    letters = []
    for w in S16:
        letters.append(("f", 1 + w[0], w[1:]))         # theta_{-n}: t^1, K = 2 mu1 -> + doubled mu1
    for w in S16b:
        letters.append(("f", -1 + w[0], w[1:]))        # p_{-n}: t^-1
    for w in Vw:
        letters.append(("b", 2 * w[0], w[1:]))         # dx_{-n}: K = 4 mu1 -> 2 * doubled mu1
    for kind, tt, w8 in letters:
        newF = defaultdict(dict)
        for qd, X in F.items():
            powers = [0, 1] if kind == "f" else list(range(0, (maxq - qd) // n + 1))
            for p in powers:
                q2 = qd + n * p
                if q2 > maxq:
                    break
                sgn = (-1) ** p if kind == "f" else 1
                for (ta, wa), x in X.items():
                    key = (ta + p * tt, tuple(a + p * b for a, b in zip(wa, w8)))
                    newF[q2][key] = newF[q2].get(key, 0) + sgn * x
        F = {q: {k: v for k, v in X.items() if v} for q, X in newF.items()}
    return F


Free = {0: {(0, (0, 0, 0, 0)): 1}}
for n in range(1, HMAX + 1):
    M = mode_factor(n, HMAX)
    new = defaultdict(dict)
    for a, X in Free.items():
        for b, Y in M.items():
            if a + b <= HMAX:
                new[a + b] = add(new[a + b], mul(X, Y))
    Free = dict(new)

# light-cone side
V8 = [tuple(2 * s if i == k else 0 for i in range(4)) for k in range(4) for s in (1, -1)]
SP = list(itertools.product((1, -1), repeat=4))
S8 = [w for w in SP if w.count(-1) % 2 == 0]
C8 = [w for w in SP if w.count(-1) % 2 == 1]


def lc(Sferm, Ganti):
    """(8_v - 8_a) prod (1-q^n)^{Sferm} / (1-q^n)^{8_v}, 8_a = Ganti; {qdeg: {w8: mult}}."""
    F = {0: {(0, 0, 0, 0): 1}}
    for n in range(1, HMAX + 1):
        for w in Sferm:
            new = defaultdict(lambda: defaultdict(int))
            for q, X in F.items():
                for k, v in X.items():
                    new[q][k] += v
                    if q + n <= HMAX:
                        new[q + n][tuple(a + b for a, b in zip(k, w))] -= v
            F = new
        for w in V8:
            new = defaultdict(lambda: defaultdict(int))
            for q, X in F.items():
                for k, v in X.items():
                    p = 0
                    while q + n * p <= HMAX:
                        new[q + n * p][tuple(a + p * b for a, b in zip(k, w))] += v
                        p += 1
            F = new
    out = {}
    for q, X in F.items():
        acc = defaultdict(int)
        for k, v in X.items():
            for w in V8:
                acc[tuple(a + b for a, b in zip(k, w))] += v
            for w in Ganti:
                acc[tuple(a + b for a, b in zip(k, w))] -= v
        out[q] = {k: v for k, v in acc.items() if v}
    return out


LC = {"S-osc 8s, ground 8v-8c": lc(S8, C8), "S-osc 8c, ground 8v-8s": lc(C8, S8)}
for h in range(HMAX + 1):
    Zt = {}
    for hp in range(h + 1):
        Zt = add(Zt, mul(Ptw[hp], Free[h - hp]))
    by_t = defaultdict(dict)
    for (tt, w), m in Zt.items():
        by_t[tt][w] = m
    by_t = {k: v for k, v in by_t.items() if any(v.values())}
    tpows = sorted(by_t)
    res = []
    for name, L in LC.items():
        lch = {k: v for k, v in L.get(h, {}).items() if v}
        ok = (set(tpows) <= {2, 6}) and by_t.get(2, {}) == {k: -v for k, v in lch.items()} \
            and by_t.get(6, {}) == lch
        res.append(f"{name}: {ok}")
    print(f"h={h}: surviving t~ powers {tpows} (expect 2, 6); " + "; ".join(res))
