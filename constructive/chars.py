"""
Character engine for constructive/ (reads no data).

Weights are doubled orthogonal coordinates (vector e1 -> (2,0,..), spinor -> (1,..,1)),
characters are W-invariant arrays on the dominant weights of a so10_uplift.weights.DomTable.

Provides
  * orbit / mult       : products of W-invariant characters (one factor small)
  * adams_orbit        : psi^k of a single-orbit (+ optional zero weights) character
  * exp_log_graded     : plethystic exponential of a set of generators carrying a
                         q-degree d, a doubled Levi charge c2, a statistics (boson/fermion)
                         and an SO(8) (or any) orbit character; output {d: {c2: array}}
  * borel_weil         : Levi (SO(8) x GL1) irreps (c; lambda) at fibre degree d  ->
                         SO(10) irreps V_(c+t; lambda), t >= 0, c+t >= l2, at degree d+t
                         (Borel-Weil on SO(10)/P_1 for completely reducible P-modules)
  * res_D5_B4          : SO(10) -> SO(9) restriction of an irrep list (Gelfand-Tsetlin
                         interlacing), output B4 irreps
"""
import os
import sys
from itertools import permutations, product

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "so10_uplift"))
from weights import DomTable, dim_irrep, alternation_shifts  # noqa: E402,F401  (machinery only)

_ORB = {}


def orbit(typ, w):
    """All weights in the W(typ_n)-orbit of w (any representative)."""
    key = (typ, tuple(w))
    if key in _ORB:
        return _ORB[key]
    n = len(w)
    s = set()
    for p in permutations(w):
        for sg in product((1, -1), repeat=n):
            if typ == "D" and sg.count(-1) % 2:
                continue
            s.add(tuple(p[i] * sg[i] for i in range(n)))
    _ORB[key] = sorted(s)
    return _ORB[key]


def mult(T, a, b):
    """Product of W-invariant characters a*b on table T; a should have small support."""
    out = T.zeros()
    for i in np.nonzero(a[:T.size])[0]:
        w = tuple(int(t) for t in T.W[i])
        for x in orbit(T.typ, w):
            out += a[i] * b[T.gather(x)]
    out[T.ZERO] = 0
    return out


def char_from_weights(T, weights):
    """W-invariant array from a full weight list (the list must be W-stable)."""
    f = T.zeros()
    doms = {}
    for w in weights:
        d = tuple(int(t) for t in T.dominate(np.array([w]))[0])
        doms[d] = doms.get(d, 0) + 1
    for d, m in doms.items():
        osz = len(orbit(T.typ, d))
        assert m % osz == 0
        f[T.index[d]] = m // osz
    return f


def adams(T, weights, k):
    """psi^k of the character with the given (W-stable) weight list."""
    return char_from_weights(T, [tuple(k * c for c in w) for w in weights])


# ---- standard weight lists (doubled) ----
def vec_weights(n, zero=False):
    out = [tuple(2 * s if i == j else 0 for i in range(n)) for j in range(n) for s in (1, -1)]
    if zero:
        out.append(tuple([0] * n))
    return out


V8 = vec_weights(4)                                                  # 8_v of SO(8)
S8 = [w for w in product((1, -1), repeat=4) if w.count(-1) % 2 == 0]   # 8_s (D4(0,0,0,1))
C8 = [w for w in product((1, -1), repeat=4) if w.count(-1) % 2 == 1]   # 8_c
ONE4 = [(0, 0, 0, 0)]


def exp_log_graded(T, gens, dmax):
    """
    gens: list of (d, c2, stat, weights) with d >= 1 integer q-degree, c2 doubled charge,
          stat 'B' or 'F', weights a W-stable weight list on T's lattice.
    Returns F[d] = {c2: array} for 0 <= d <= dmax, with F = prod_B Sym(.) prod_F Lambda(.).
    Recursion  d F_d = sum_j G_j F_{d-j},  G_{k d_g} += d_g s_{g,k} psi^k(chi_g) t^{k c_g},
    s = 1 (boson), (-1)^{k+1} (fermion).
    """
    G = {j: {} for j in range(1, dmax + 1)}
    for (d, c2, stat, wts) in gens:
        k = 1
        while k * d <= dmax:
            s = 1 if stat == "B" else (-1) ** (k + 1)
            arr = adams(T, wts, k) * (d * s)
            dd = G[k * d]
            dd[k * c2] = dd.get(k * c2, T.zeros()) + arr
            k += 1
    F = [{0: T.zeros()}]
    F[0][0][T.index[tuple([0] * T.n)]] = 1
    for d in range(1, dmax + 1):
        acc = {}
        for j in range(1, d + 1):
            for cg, g in G[j].items():
                if not g[:T.size].any():
                    continue
                for cf, f in F[d - j].items():
                    acc[cg + cf] = acc.get(cg + cf, T.zeros()) + mult(T, g, f)
        Fd = {}
        for c2, a in acc.items():
            assert np.all(a % d == 0), "exp-log division failed"
            a = a // d
            a[T.ZERO] = 0
            if a[:T.size].any():
                Fd[c2] = a
        F.append(Fd)
    return F


def decompose_dict(T, f):
    """{dominant weight: irrep multiplicity} of a W-invariant array."""
    return T.to_dict(T.decompose(f))


def borel_weil(levi, degmax):
    """
    levi: iterable of (d, c2, lam, m): fibre degree d, doubled charge c2, D4-dominant doubled
          weight lam = (l2,l3,l4,l5), multiplicity m (may be negative for virtual input).
    Returns {degree: {D5 doubled weight: mult}} for degrees <= degmax:
      V_(c+t; lam) at degree d+t for all t >= 0 with c+t >= l2 (dominance), parity c == l2 mod 1.
    """
    out = {}
    for (d, c2, lam, m) in levi:
        if (c2 - lam[0]) % 2:
            raise ValueError(f"charge parity mismatch: c2={c2}, lam={lam}")
        t2 = max(0, lam[0] - c2)          # doubled twist needed
        t = t2 // 2
        while d + t <= degmax:
            N2 = c2 + 2 * t
            w = (N2,) + tuple(lam)
            dd = out.setdefault(d + t, {})
            dd[w] = dd.get(w, 0) + m
            t += 1
    return out


def interlace_B4(lam5):
    """SO(10) -> SO(9) branching of V_lam5 (doubled): B4 weights m with
    l1 >= m1 >= l2 >= m2 >= l3 >= m3 >= l4 >= m4 >= |l5|, all of l's parity."""
    l1, l2, l3, l4, l5 = lam5
    out = []
    for m1 in range(l2, l1 + 1, 2):
        for m2 in range(l3, l2 + 1, 2):
            for m3 in range(l4, l3 + 1, 2):
                for m4 in range(abs(l5), l4 + 1, 2):
                    out.append((m1, m2, m3, m4))
    return out


def res_D5_B4(irreps):
    """{D5 hw: mult} -> {B4 hw: mult}."""
    out = {}
    for w, m in irreps.items():
        if not m:
            continue
        for mu in interlace_B4(w):
            out[mu] = out.get(mu, 0) + m
    return {k: v for k, v in out.items() if v}


def res_D5_B4_torus(T5, T4B, f):
    """Torus-level restriction of a W(D5)-invariant array to a W(B4)-invariant array:
    m(mu) = sum_{l5} m5(dom(mu, l5))."""
    out = T4B.zeros()
    W = T4B.W
    L = int(np.sqrt(T5.r2max)) + 2
    for l5 in range(-L, L + 1):
        X = np.concatenate([W, np.full((len(W), 1), l5, dtype=np.int64)], axis=1)
        ok = (W[:, 0] - l5) % 2 == 0
        idx = T5.lookup(T5.dominate(X))
        vals = f[idx]
        vals[~ok] = 0
        out[:T4B.size] += vals
    return out
