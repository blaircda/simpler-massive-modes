"""
Region-restricted, overflow-safe builder of the pole characters S_k (chiralities scs).

The formula, the factor order, the recurrences and the truncation are those of ../sk_fast.py, which is
imported and not modified (EXT, V8, S8, e_k, depth, scalar_dims, orbit_size_D4).  Two changes:

1. Region.  Only the classes with doubled l2 <= lmax_d = (2 nmax - d - 2 e_k) // k are kept at internal
   doubled grade d, so the final weight multiplicities are needed only on the cube {max|w_i| <= R_d},
   R_d = lmax_d + 12 (Weyl alternation reads lambda + rho - w rho, and 2 rho_1 = 12 doubled).  Every
   operation of the construction transfers grade d' -> d >= d' through weights of max-coordinate
   <= d - d' (boson letter (2,0,0,0) at doubled grade >= 2; fermion letter (1,1,1,1) at doubled grade >= 1;
   the scalar factors (1-q^k), (1-q^(k-1))/(1-q) move grades without weights), plus 2 for the ground states.
   So, at every stage, the values on
        cube(R'_d),   R'_d = max_{d'' >= d} (R_d'' + d'' - d) + 2,
   depend only on values on cube(R'_d') at lower grades.  We also use the norm bound of sk_fast
   (doubled norm <= d + 10 for every product of letters at grade d): rows outside it are exactly zero.
   Each grade is computed on region_d = cube(R'_d) intersect ball(d + 10) only; the table holds every
   row of every region, and lookups that leave the table are lookups of rows with norm > d' + 10,
   which are exactly zero.

2. Exact arithmetic.  The construction is Z-linear (sums, differences, small integer multiples), so it is
   run twice: in int64 with silent wrap-around (exact mod 2^64) and mod P = 2^31 - 1.  Every reported
   class multiplicity is reconstructed by CRT, centred in (-2^94, 2^94); its magnitude is asserted
   < 2^90 so the reconstruction is unambiguous with margin.

Checks inside: at every grade d where region_d is the whole ball (no cube cut), the orbit-weighted
dimension is compared with sk_fast.scalar_dims (mod 2^64 and mod P).  Every class multiplicity of S_k
must be > 0 (S_k is a genuine character), else an exception.  Output keys are signed D4 dominant
weights (l2, l3, l4, l5) (doubled); merged() gives sk_fast's chirality-merged keys.

Reads no data.
"""
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
POLE = os.path.dirname(HERE)
sys.path.insert(0, POLE)
import sk_fast  # noqa: E402
from sk_fast import EXT, V8, S8, e_k, depth  # noqa: E402

P = 2147483647
TWO64 = 1 << 64
INV64 = pow(TWO64, -1, P)


def crt(a, b):
    """v = a mod 2^64 (a an int64), v = b mod P  ->  centred v."""
    a = int(a) % TWO64
    t = ((int(b) - a) * INV64) % P
    v = a + TWO64 * t
    M = TWO64 * P
    if v > M // 2:
        v -= M
    assert abs(v) < (1 << 90), "CRT range"
    return v


def plan(k, nmax, twoNmin):
    """Internal depth G and per-grade (lmax_d, R'_d) for S_k."""
    G = depth(k, nmax, twoNmin)
    lmax = [(2 * nmax - d - 2 * e_k(k)) // k for d in range(G + 1)]
    Rp = [None] * (G + 1)
    best = None
    for d in range(G, -1, -1):
        if best is not None:
            best += 1
        if lmax[d] >= 0:
            cand = lmax[d] + 12
            best = cand if best is None else max(best, cand)
        Rp[d] = None if best is None else best + 2
    return G, lmax, Rp


def table_r(k, nmax, twoNmin):
    G, lmax, Rp = plan(k, nmax, twoNmin)
    r = 0
    for d in range(G + 1):
        if Rp[d] is not None:
            r = max(r, min(d + 10, 2 * Rp[d]))
    return r


class RegionBuilder:
    def __init__(self, nmax, twoNmin=0, log=print):
        self.nmax, self.twoNmin, self.log = nmax, twoNmin, log
        self.ks = [k for k in range(2, 2 * nmax + 1) if depth(k, nmax, twoNmin) >= 0]
        r = max(table_r(k, nmax, twoNmin) for k in self.ks)
        t0 = time.time()
        self.T = sk_fast.DomTable("D", 4, r * r)
        T = self.T
        self.W0 = T.W[:, 0].copy()
        self.norm2 = (T.W * T.W).sum(axis=1)
        log(f"table: doubled radius {r}, {T.size} dominant weights [{time.time() - t0:.1f}s]")
        self.orbit = None
        from weights import alternation_shifts
        self.alt = alternation_shifts("D", 4)
        self.g = {}

    def gather(self, w):
        g = self.g.get(w)
        if g is None:
            g = self.T.gather(w)
            self.T._cache.pop(tuple(w), None)     # keep one copy only
            g = g.astype(np.int32)
            g[g == self.T.ZERO] = -1      # every array carries a trailing permanent zero
            self.g[w] = g
        return g

    def gather_rows(self, w, rows):
        """Uncached gather restricted to `rows` (used for the Weyl alternation)."""
        X = self.T.W[rows] - np.array(w, dtype=np.int64)
        g = self.T.lookup(self.T.dominate(X))
        g[g == self.T.ZERO] = -1
        return g

    # ---------------------------------------------------------------- arithmetic on one residue ring
    def run(self, k, mod):
        """Weight multiplicities of S_k / q^(e_k) on region_d at every grade, in Z/2^64 (mod=None) or Z/P."""
        T = self.T
        G, lmax, Rp = plan(k, self.nmax, self.twoNmin)
        idx = []
        for d in range(G + 1):
            if Rp[d] is None:
                idx.append(np.zeros(0, dtype=np.int64))
            else:
                idx.append(np.nonzero((self.W0 <= Rp[d]) & (self.norm2 <= (d + 10) ** 2))[0])
        F = [np.zeros(T.size + 1, dtype=np.int64) for _ in range(G + 1)]
        F[0][T.index[(0, 0, 0, 0)]] = 1

        def red(x):
            return x if mod is None else x % mod

        def mul_into(acc, src, chi, rows, sign):
            for w, m in chi.items():
                acc += (sign * m) * src[self.gather(w)[rows]]
            return acc

        def boson_inv(a):
            for d in range(a, G + 1):
                rows = idx[d]
                if not len(rows):
                    continue
                acc = F[d][rows].copy()
                for i, chi in EXT["v"].items():
                    if a * i > d:
                        break
                    acc = mul_into(acc, F[d - a * i], chi, rows, 1 if i % 2 else -1)
                F[d][rows] = red(acc)

        def fermion(a, kind):
            for d in range(G, a - 1, -1):
                rows = idx[d]
                if not len(rows):
                    continue
                acc = F[d][rows].copy()
                for i, chi in EXT[kind].items():
                    if a * i > d:
                        break
                    acc = mul_into(acc, F[d - a * i], chi, rows, 1)
                F[d][rows] = red(acc)

        for j in range(1, G // 2 + 1):
            if j != k:
                boson_inv(2 * j)
        m = 1
        while 2 * m < k:
            fermion(k - 2 * m, "c")
            m += 1
        a = k + 2
        while a <= G:
            fermion(a, "s")
            a += 2
        for d in range(G, 2 * k - 1, -1):              # (1 - q^k)
            F[d][idx[d]] = red(F[d][idx[d]] - F[d - 2 * k][idx[d]])
        if k > 2:                                       # (1 - q^(k-1)) / (1 - q)
            for d in range(2, G + 1):
                F[d][idx[d]] = red(F[d][idx[d]] + F[d - 2][idx[d]])
            for d in range(G, 2 * (k - 1) - 1, -1):
                F[d][idx[d]] = red(F[d][idx[d]] - F[d - 2 * (k - 1)][idx[d]])
        if k % 2 == 0:                                  # ground states 8_v + 8_s
            gs = {w: 1 for w in V8 + S8}
            for d in range(G + 1):
                rows = idx[d]
                if len(rows):
                    out = np.zeros(T.size + 1, dtype=np.int64)
                    out[rows] = red(mul_into(np.zeros(len(rows), dtype=np.int64), F[d], gs, rows, 1))
                    F[d] = out
        # dimension check where the region is the whole ball
        self.check_dims(k, F, idx, G, mod)
        # irreducible multiplicities of the kept classes
        res = {}
        for d in range(G + 1):
            if lmax[d] < 0:
                continue
            rows = np.nonzero((self.W0 <= lmax[d]) & (self.norm2 <= (d + 10) ** 2))[0]
            acc = np.zeros(len(rows), dtype=np.int64)
            gl = self._alt.get(d)
            if gl is None:                       # shared by the two residue passes of this k
                gl = [(c, self.gather_rows(tuple(-x for x in s), rows)) for s, c in self.alt.items()]
                self._alt[d] = gl
            for c, gr in gl:
                acc += c * F[d][gr]
            res[d] = (rows, red(acc))
        return res

    def check_dims(self, k, F, idx, G, mod):
        T = self.T
        if self.orbit is None:
            self.orbit = np.array([sk_fast.orbit_size_D4(tuple(int(x) for x in w)) for w in T.W], dtype=np.int64)
        ref = sk_fast.scalar_dims(k, G)
        nchk = 0
        for d in range(G + 1):
            ball = np.nonzero(self.norm2 <= (d + 10) ** 2)[0]
            if len(idx[d]) != len(ball):
                continue
            got = int(np.dot(F[d][ball], self.orbit[ball]))   # wraps mod 2^64 in int64
            if mod is None:
                assert (got - ref[d]) % TWO64 == 0, (k, d, "dim mod 2^64")
            else:
                assert (got - ref[d]) % mod == 0, (k, d, "dim mod P")
            nchk += 1
        self.ndimchk = nchk

    # ---------------------------------------------------------------- classes, exact
    def classes(self, k):
        self._alt = {}
        A = self.run(k, None)
        B = self.run(k, P)
        self._alt = {}
        T = self.T
        out = {}
        for d, (rows, a) in A.items():
            rows_b, b = B[d]
            nz = np.nonzero((a != 0) | (b != 0))[0]
            D2 = d + 2 * e_k(k)
            cl = {}
            for i in nz:
                v = crt(a[i], b[i])
                if v == 0:
                    continue
                w = tuple(int(x) for x in T.W[rows[i]])
                if v < 0:
                    raise ArithmeticError(f"S_{k} not a genuine character at doubled grade {D2}: {w} -> {v}")
                cl[w] = v                      # signed l5; merge with merged() if wanted
            if cl:
                out[D2] = cl
        return out


def merged(S):
    """Merge chirality partners (l5, -l5) into the class key (l2, l3, l4, |l5|), as sk_fast does."""
    out = {}
    for k, ser in S.items():
        out[k] = {}
        for D2, cl in ser.items():
            m = {}
            for w, v in cl.items():
                key = w[:3] + (abs(w[3]),)
                m[key] = m.get(key, 0) + v
            out[k][D2] = m
    return out


def build_all(nmax, twoNmin=0, log=print):
    B = RegionBuilder(nmax, twoNmin, log)
    out = {}
    for k in B.ks:
        t0 = time.time()
        out[k] = B.classes(k)
        log(f"  S_{k}: depth {depth(k, nmax, twoNmin)}, {sum(len(c) for c in out[k].values())} classes kept, "
            f"{B.ndimchk} grades dim-checked [{time.time() - t0:.1f}s]")
    return out
