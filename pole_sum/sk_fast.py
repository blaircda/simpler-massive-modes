"""
Dominant-weight construction of the pole characters S_k (k >= 2) of FABLE_ASSESSMENT_NOVEMBER.md, 3.3:

    S_k = q^(e_k) (1-q^(k-1))(1-q^k)/(1-q) * prod_{j>=1, j != k} 1/det_8v(1 - q^j g) * Phi_k,
    e_k = floor(k/2) + 1,
    Phi_k = prod_{1<=m<k/2} det_8c(1 + q^(k/2-m) g) * [8_v + 8_s]_(k even) * prod_{i>=1} det_8s(1 + q^(k/2+i) g).

Same formula as heads_all_poles.S_k with chiralities "scs", but characters are stored as
W(D4)-dominant weight multiplicities on so10_uplift.weights.DomTable, and every factor is applied
as a recurrence in the grade:
    1/det_8v(1 - t^a g):  X_d = F_d + sum_i (-1)^(i+1) Lambda^i(8_v) X_(d-a i)   (ascending d)
    det_8x(1 + t^a g):    Y_d = F_d + sum_i Lambda^i(8_x) F_(d-a i)            (descending d)
Grades are doubled (t = q^(1/2)).  Only the 169 shifts that occur in Lambda^*(8_v), Lambda^*(8_s),
Lambda^*(8_c) are needed.

Exactness: every partial product is a product of a subset of the letters, so at doubled grade d its
weights have doubled norm <= d + 10 (bosons: norm <= grade; fermions: at most 8 of them at grade 1/2
exceed it by 1 each; ground states +2).  The table radius is chosen accordingly, so no truncation
error can occur.  The dimension of every grade is checked against an independent scalar recurrence.

Reads no data.  Output: {k: {doubled grade: {class (l2, l3, l4, |l5|) doubled: mult}}}, keeping only
classes with doubled l2 <= (2 nmax - grade) / k (the truncation l2 <= N at the largest level).
"""
import itertools
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "so10_uplift"))
from weights import DomTable  # noqa: E402

V8 = [tuple(2 * s if i == k else 0 for i in range(4)) for k in range(4) for s in (1, -1)]
SP = list(itertools.product((1, -1), repeat=4))
S8 = [w for w in SP if w.count(-1) % 2 == 0]
C8 = [w for w in SP if w.count(-1) % 2 == 1]
HEADROOM = (1 << 62) // 512


def e_k(k):
    return k // 2 + 1


def exterior(ws):
    """Lambda^i of a weight list: {i: {weight: mult}}, i = 1..len(ws)."""
    out = {}
    for i in range(1, len(ws) + 1):
        d = {}
        for c in itertools.combinations(ws, i):
            s = tuple(sum(x) for x in zip(*c))
            d[s] = d.get(s, 0) + 1
        out[i] = d
    return out


EXT = {"v": exterior(V8), "s": exterior(S8), "c": exterior(C8)}


def depth(k, nmax, twoNmin=1):
    """Doubled-grade depth of the internal series (S_k without q^(e_k)) needed for n <= nmax."""
    return 2 * nmax - k * twoNmin - 2 * e_k(k)


class Builder:
    def __init__(self, Gmax, log=print):
        self.T = DomTable("D", 4, (Gmax + 10) ** 2)
        self.Gmax = Gmax
        self.log = log
        self.orbit = None

    def mul_small(self, f, chi):
        out = self.T.zeros()
        for w, m in chi.items():
            out += m * f[self.T.gather(w)]
        return out

    def boson_inv(self, F, a, G):
        for d in range(a, G + 1):
            acc = F[d]
            for i, chi in EXT["v"].items():
                if a * i > d:
                    break
                acc = acc + (1 if i % 2 else -1) * self.mul_small(F[d - a * i], chi)
            F[d] = acc

    def fermion(self, F, a, kind, G):
        for d in range(G, a - 1, -1):
            acc = F[d]
            for i, chi in EXT[kind].items():
                if a * i > d:
                    break
                acc = acc + self.mul_small(F[d - a * i], chi)
            F[d] = acc

    def internal(self, k, G):
        """Weight multiplicities of S_k / q^(e_k) at doubled grades 0..G."""
        T = self.T
        F = [T.zeros() for _ in range(G + 1)]
        F[0][T.index[(0, 0, 0, 0)]] = 1
        for j in range(1, G // 2 + 1):
            if j != k:
                self.boson_inv(F, 2 * j, G)
        m = 1
        while 2 * m < k:
            self.fermion(F, k - 2 * m, "c", G)
            m += 1
        a = k + 2
        while a <= G:
            self.fermion(F, a, "s", G)
            a += 2
        for d in range(G, 2 * k - 1, -1):              # (1 - q^k)
            F[d] = F[d] - F[d - 2 * k]
        if k > 2:                                       # (1 - q^(k-1)) / (1 - q)
            for d in range(2, G + 1):
                F[d] = F[d] + F[d - 2]
            for d in range(G, 2 * (k - 1) - 1, -1):
                F[d] = F[d] - F[d - 2 * (k - 1)]
        if k % 2 == 0:                                  # ground states 8_v + 8_s
            gs = {w: 1 for w in V8 + S8}
            F = [self.mul_small(f, gs) for f in F]
        for f in F:
            assert np.abs(f).max() < HEADROOM, "int64 headroom"
            f[T.ZERO] = 0
        return F

    def check_dims(self, k, F):
        """Compare orbit-weighted dimensions with an independent scalar recurrence."""
        if self.orbit is None:
            self.orbit = np.array([orbit_size_D4(tuple(int(x) for x in w)) for w in self.T.W] + [0],
                                  dtype=object)
        G = len(F) - 1
        ref = scalar_dims(k, G)
        for d in range(G + 1):
            got = int(sum(int(x) * int(o) for x, o in zip(F[d][np.nonzero(F[d])[0]], self.orbit[np.nonzero(F[d])[0]])))
            assert got == ref[d], (k, d, got, ref[d])

    def classes(self, k, F, nmax):
        """Irreducible classes by doubled grade of S_k (offset included), truncated as in the docstring."""
        T = self.T
        out = {}
        for d, f in enumerate(F):
            D2 = d + 2 * e_k(k)
            lmax = (2 * nmax - D2) // k
            if lmax < 0:
                continue
            irr = T.decompose(f)
            nz = np.nonzero(irr[:T.size])[0]
            cl = {}
            for i in nz:
                w = tuple(int(x) for x in T.W[i])
                v = int(irr[i])
                assert v > 0, f"S_{k} not a genuine character at doubled grade {D2}: {w} -> {v}"
                if w[0] <= lmax:
                    key = w[:3] + (abs(w[3]),)
                    cl[key] = cl.get(key, 0) + v
            if cl:
                out[D2] = cl
        return out


def scalar_dims(k, G):
    """Dimension series of the internal S_k (doubled grades), by an independent scalar recurrence."""
    F = [0] * (G + 1)
    F[0] = 1

    def boson(a):
        for _ in range(8):
            for d in range(a, G + 1):
                F[d] += F[d - a]

    def ferm(a):
        for _ in range(8):
            for d in range(G, a - 1, -1):
                F[d] += F[d - a]
    for j in range(1, G // 2 + 1):
        if j != k:
            boson(2 * j)
    m = 1
    while 2 * m < k:
        ferm(k - 2 * m)
        m += 1
    a = k + 2
    while a <= G:
        ferm(a)
        a += 2
    for d in range(G, 2 * k - 1, -1):
        F[d] -= F[d - 2 * k]
    if k > 2:
        for d in range(2, G + 1):
            F[d] += F[d - 2]
        for d in range(G, 2 * (k - 1) - 1, -1):
            F[d] -= F[d - 2 * (k - 1)]
    if k % 2 == 0:
        F = [16 * x for x in F]
    return F


def orbit_size_D4(w):
    s = set()
    for p in itertools.permutations(w):
        for sg in itertools.product((1, -1), repeat=4):
            if sg.count(-1) % 2 == 0:
                s.add(tuple(p[i] * sg[i] for i in range(4)))
    return len(s)


def build_all(nmax, twoNmin=1, check=True, log=print):
    ks = [k for k in range(2, 2 * nmax + 1) if depth(k, nmax, twoNmin) >= 0]
    B = Builder(max(depth(k, nmax, twoNmin) for k in ks), log=log)
    out = {}
    for k in ks:
        F = B.internal(k, depth(k, nmax, twoNmin))
        if check:
            B.check_dims(k, F)
        out[k] = B.classes(k, F, nmax)
        log(f"  S_{k}: depth {depth(k, nmax, twoNmin)}, {sum(len(c) for c in out[k].values())} classes kept")
    return out
