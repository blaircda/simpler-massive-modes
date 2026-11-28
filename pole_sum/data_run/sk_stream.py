"""
Memory-reduced, region-parametrised builder of the pole characters S_k (chiralities scs).

Same formula, factor order, recurrences, region logic and two-ring exact arithmetic as
../positivity_scan/sk_region.py (committed, not modified), which itself runs the factor sequence of
../sk_fast.py (imported, not modified: EXT, V8, S8, e_k, depth, scalar_dims, orbit_size_D4).

Differences from sk_region.py
-----------------------------
1. Region parameter `delta` (doubled units).  At internal doubled grade d the kept classes are
       doubled l2 <= lmax_d + delta,      lmax_d = (2 nmax - d - 2 e_k) // k   (lmax_d >= 0 only),
   instead of l2 <= lmax_d (delta = 0 is exactly sk_region's region).  A class (2N; c) used at level
   n <= nmax has 2N <= lmax_d, so every class with doubled excess c0 - 2N <= delta is kept.
   The cube bound becomes R_d = lmax_d + delta + 12 and R'_d = max_{d''>=d}(R_d'' + d'' - d) + 2, by
   the same dependency argument as sk_region (every step moves grade d' -> d through weights of
   max-coordinate <= d - d', plus 2 for the ground states).  delta = None means "no cube": the region
   is the whole exact ball |w| <= d + 10 and every class is kept (= sk_fast with no truncation).
2. Memory.  (a) The dominant-weight table is re-ordered by a key (max coordinate w0 in cube modes,
   norm in full mode) so that the rows any grade can ever need form a PREFIX of the table; the array
   of grade d has only prefix_d + 1 entries (last = permanent zero), and reads of rows beyond the
   prefix return that zero.  Rows beyond prefix_d are outside cube(R'_d) or outside ball(d + 10),
   where the needed value is exactly zero (cube: never needed, by the dependency argument, because
   R'_d' >= R'_d + (d - d') for d' < d; ball: exact zero).  (b) Gather maps are int32.  (c) The Weyl
   alternation gathers are built per grade and discarded (cube modes) or cached once per shift
   (full mode, where the kept rows are the whole ball).
3. Output.  classes(k) returns {D2: (W rows (int16 array of signed dominant weights, doubled),
   values)} where values is an int64 array if every class multiplicity fits in int64 (checked: the
   int64 wrap-around value agrees with the mod-P value, and the CRT magnitude is < 2^62), else a
   Python object array of exact ints.  Positivity of every class multiplicity is asserted (S_k is a
   genuine character), as in sk_region.

Checks inside (as sk_region): at every grade where the region is the whole ball, the orbit-weighted
dimension equals sk_fast.scalar_dims mod 2^64 and mod P.

Reads no data.
"""
import os
import resource
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
POLE = os.path.dirname(HERE)
sys.path.insert(0, POLE)
sys.path.insert(0, os.path.join(os.path.dirname(POLE), "so10_uplift"))
import sk_fast  # noqa: E402
from sk_fast import EXT, V8, S8, e_k, depth  # noqa: E402
from weights import DomTable, alternation_shifts  # noqa: E402

P = 2147483647
TWO64 = 1 << 64
INV64 = pow(TWO64, -1, P)
BIG = np.iinfo(np.int32).max


def rss_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


def cur_rss_mb():
    try:
        with open("/proc/self/statm") as f:
            return int(f.read().split()[1]) * os.sysconf("SC_PAGE_SIZE") / 2**20
    except OSError:
        return -1


def plan(k, nmax, twoNmin, delta):
    """Internal depth G, per-grade lmax_d and cube bound R'_d (None: grade unused / no cube)."""
    G = depth(k, nmax, twoNmin)
    lmax = [(2 * nmax - d - 2 * e_k(k)) // k for d in range(G + 1)]
    if delta is None:
        return G, lmax, [float("inf")] * (G + 1)
    Rp = [None] * (G + 1)
    best = None
    for d in range(G, -1, -1):
        if best is not None:
            best += 1
        if lmax[d] >= 0:
            cand = lmax[d] + delta + 12
            best = cand if best is None else max(best, cand)
        Rp[d] = None if best is None else best + 2
    return G, lmax, Rp


def table_radius(ks, nmax, twoNmin, delta):
    r = 0
    for k in ks:
        G, lmax, Rp = plan(k, nmax, twoNmin, delta)
        for d in range(G + 1):
            if Rp[d] is not None:
                r = max(r, int(min(d + 10, 2 * Rp[d])))
    return r


def vcrt(a, b):
    """Vectorised CRT: a int64 (value mod 2^64, signed view), b in [0,P) -> (u, a) with v = a + 2^64 u,
    u centred mod P.  v fits int64 iff u == 0."""
    am = np.mod(a, P)
    u = np.mod((b.astype(np.int64) - am) * INV64, P)
    u = np.where(u > P // 2, u - P, u)
    return u


class StreamBuilder:
    def __init__(self, nmax, twoNmin=0, delta=0, log=print, kmax=None):
        self.nmax, self.twoNmin, self.delta, self.log = nmax, twoNmin, delta, log
        self.full = delta is None
        self.ks = [k for k in range(2, 2 * nmax + 1) if depth(k, nmax, twoNmin) >= 0]
        if kmax is not None:
            self.ks = [k for k in self.ks if k <= kmax]
        r = table_radius(self.ks, nmax, twoNmin, delta)
        t0 = time.time()
        T = DomTable("D", 4, r * r)
        Wold = T.W
        norm2 = (Wold * Wold).sum(axis=1)
        key = norm2 if self.full else Wold[:, 0]
        perm = np.lexsort((norm2, key))              # new row i = old row perm[i]
        self.Wn = Wold[perm].astype(np.int64)
        self.size = len(perm)
        newpos = np.empty(self.size + 1, dtype=np.int64)
        newpos[perm] = np.arange(self.size)
        newpos[self.size] = BIG
        self._T, self._perm, self._newpos = T, perm, newpos
        self.W0 = self.Wn[:, 0].copy()
        self.norm2 = (self.Wn * self.Wn).sum(axis=1)
        self.key = self.norm2 if self.full else self.W0
        T._cache.clear()
        T.index = None                               # not needed: free the dict
        self.alt = alternation_shifts("D", 4)
        self.g = {}
        self.ag = {}
        self.orbit = None
        self.radius = r
        log(f"table: doubled radius {r}, {self.size} dominant weights, order by "
            f"{'norm' if self.full else 'w0'} [{time.time() - t0:.1f}s, rss {cur_rss_mb():.0f} MB]")

    # ------------------------------------------------------------------ gathers in the new order
    def _gather_full(self, w):
        T = self._T
        X = self.Wn - np.array(w, dtype=np.int64)
        old = T.lookup(T.dominate(X))
        g = self._newpos[old]
        return g.astype(np.int32)

    def gather(self, w):
        g = self.g.get(w)
        if g is None:
            g = self._gather_full(w)
            self.g[w] = g
        return g

    def gather_rows(self, w, rows):
        T = self._T
        X = self.Wn[rows] - np.array(w, dtype=np.int64)
        old = T.lookup(T.dominate(X))
        return self._newpos[old].astype(np.int32)

    def alt_gather(self, s, rows):
        if self.full:
            g = self.ag.get(s)
            if g is None:
                g = self._gather_full(s)
                self.ag[s] = g
            return g[rows]
        return self.gather_rows(s, rows)

    # ------------------------------------------------------------------ one residue ring
    def prefix_len(self, bound):
        return int(np.searchsorted(self.key, bound, side="right"))

    def setup(self, k):
        G, lmax, Rp = plan(k, self.nmax, self.twoNmin, self.delta)
        npre, rows = [], []
        for d in range(G + 1):
            if Rp[d] is None:
                npre.append(0)
                rows.append(np.zeros(0, dtype=np.int64))
                continue
            if self.full:
                n = self.prefix_len((d + 10) ** 2)
                r = np.arange(n)
            else:
                n = self.prefix_len(min(Rp[d], d + 10))
                r = np.nonzero(self.norm2[:n] <= (d + 10) ** 2)[0]
            npre.append(n)
            rows.append(r)
        return G, lmax, Rp, npre, rows

    def run(self, k, mod, G, lmax, npre, idx):
        F = [np.zeros(npre[d] + 1, dtype=np.int64) for d in range(G + 1)]
        F[0][0] = 1                                   # (0,0,0,0) is row 0 in either order

        def red(x):
            return x if mod is None else x % mod

        def take(src, g):
            return src[np.minimum(g, len(src) - 1)]

        def mul_into(acc, src, chi, rows, sign):
            for w, m in chi.items():
                acc += (sign * m) * take(src, self.gather(w)[rows])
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

        def shift_add(d, d2, sign):
            rows = idx[d]
            F[d][rows] = red(F[d][rows] + sign * take(F[d2], rows))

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
            shift_add(d, d - 2 * k, -1)
        if k > 2:                                       # (1 - q^(k-1)) / (1 - q)
            for d in range(2, G + 1):
                shift_add(d, d - 2, 1)
            for d in range(G, 2 * (k - 1) - 1, -1):
                shift_add(d, d - 2 * (k - 1), -1)
        if k % 2 == 0:                                  # ground states 8_v + 8_s
            gs = {w: 1 for w in V8 + S8}
            for d in range(G + 1):
                rows = idx[d]
                if len(rows):
                    out = np.zeros(npre[d] + 1, dtype=np.int64)
                    out[rows] = red(mul_into(np.zeros(len(rows), dtype=np.int64), F[d], gs, rows, 1))
                    F[d] = out
        self.check_dims(k, F, idx, npre, G, mod)
        res = {}
        for d in range(G + 1):
            if lmax[d] < 0 or not len(idx[d]):
                continue
            rows = idx[d]
            if not self.full:
                rows = rows[self.W0[rows] <= lmax[d] + self.delta]
            acc = np.zeros(len(rows), dtype=np.int64)
            for s, c in self.alt.items():
                acc += c * take(F[d], self.alt_gather(tuple(-x for x in s), rows))
            res[d] = (rows, red(acc))
            F[d] = None                                 # alternation done for this grade
        return res

    def check_dims(self, k, F, idx, npre, G, mod):
        if self.orbit is None:
            self.orbit = np.array([sk_fast.orbit_size_D4(tuple(int(x) for x in w)) for w in self.Wn],
                                  dtype=np.int64)
        ref = sk_fast.scalar_dims(k, G)
        nchk = 0
        for d in range(G + 1):
            n = npre[d]
            ball = np.nonzero(self.norm2[:n] <= (d + 10) ** 2)[0]
            nball = int((self.norm2 <= (d + 10) ** 2).sum()) if self.full is False else None
            if self.full:
                whole = True
            else:
                whole = len(idx[d]) == nball
            if not whole:
                continue
            got = int(np.dot(F[d][ball], self.orbit[ball]))   # wraps mod 2^64 in int64
            if mod is None:
                assert (got - ref[d]) % TWO64 == 0, (k, d, "dim mod 2^64")
            else:
                assert (got - ref[d]) % mod == 0, (k, d, "dim mod P")
            nchk += 1
        self.ndimchk = nchk

    # ------------------------------------------------------------------ classes, exact
    def classes(self, k):
        G, lmax, Rp, npre, idx = self.setup(k)
        A = self.run(k, None, G, lmax, npre, idx)
        B = self.run(k, P, G, lmax, npre, idx)
        out = {}
        for d, (rows, a) in A.items():
            rb, b = B[d]
            nz = np.nonzero((a != 0) | (b != 0))[0]
            if not len(nz):
                continue
            a, b, rows = a[nz], b[nz], rows[nz]
            u = vcrt(a, b)
            if np.all(u == 0) and np.all(np.abs(a) < (1 << 62)):
                vals = a
                keep = vals != 0
                if np.any(vals < 0):
                    i = int(np.nonzero(vals < 0)[0][0])
                    raise ArithmeticError(f"S_{k} not genuine at internal grade {d}: "
                                          f"{tuple(self.Wn[rows[i]])} -> {vals[i]}")
            else:
                assert np.all(np.abs(u) < (1 << 26)), "CRT range"
                vals = np.array([int(x) + TWO64 * int(y) for x, y in zip(a, u)], dtype=object)
                keep = vals != 0
                if any(v < 0 for v in vals):
                    raise ArithmeticError(f"S_{k} not genuine at internal grade {d}")
            rows, vals = rows[keep], vals[keep]
            if len(rows):
                out[d + 2 * e_k(k)] = (self.Wn[rows].astype(np.int16), vals)
        return out


def as_dicts(cl):
    """{D2: (W, vals)} -> {D2: {signed class tuple: int}} (sk_region's format)."""
    out = {}
    for D2, (W, vals) in cl.items():
        out[D2] = {tuple(int(x) for x in w): int(v) for w, v in zip(W, vals)}
    return out


def build_all(nmax, twoNmin=0, delta=0, log=print, dicts=True, kmax=None):
    B = StreamBuilder(nmax, twoNmin, delta, log, kmax=kmax)
    out = {}
    for k in B.ks:
        t0 = time.time()
        cl = B.classes(k)
        out[k] = as_dicts(cl) if dicts else cl
        log(f"  S_{k}: depth {depth(k, nmax, twoNmin)}, {sum(len(v[1]) for v in cl.values())} classes kept, "
            f"{B.ndimchk} grades dim-checked [{time.time() - t0:.1f}s, rss {cur_rss_mb():.0f} MB, "
            f"peak {rss_mb():.0f} MB]")
    return out
