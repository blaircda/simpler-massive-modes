"""
chi-screen builder engine (constructive/chi_screen; reads no data, imports no baseline/uplift/target file).

Input: a *Levi-graded content* = list of signed generators
    (d, c2, stat, irrep, mult)
  d     fibre degree (integer >= 1)
  c2    doubled GL1 charge (any sign)
  stat  'B' or 'F'
  irrep '1', '8v', '8s', '8c' (SO(8) irreps; 8s = D4 (0,0,0,1) = even number of minus signs)
  mult  +1 for a generator, -1 for a relation (complete-intersection convention:
        the fibre algebra's Levi character is PE[gens - rels], super-plethystically).
The base contributes Sym O(1) (y_0, charge +1, degree 1), i.e. the sum over twists t >= 0.

Output: the Bott-signed Euler characteristic
    chi = sum_{t>=0} sum_{(d,c;lam) in PE[...]} BWB( (c+t; lam) ) at degree d+t
as {degree: {D5 doubled hw: mult}}.  Bott rule (bott) copied from constructive/review/bott_chi.py.
chi is additive, so it equals the chi of ANY P-equivariant extension (non-split bundle) and any
P-equivariant algebra with this Levi character; it equals H^0 iff H^{>0} = 0.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))           # constructive/ (machinery only)
from chars import C8, ONE4, S8, V8, DomTable, adams, decompose_dict, mult  # noqa: E402

IRREP = {"1": ONE4, "8v": V8, "8s": S8, "8c": C8}
RHO = (8, 6, 4, 2, 0)  # doubled rho of D5


def bott(w):
    """BWB for D5 (doubled weights): (dominant w' , sign) or (None, 0) if w+rho singular."""
    v = [a + r for a, r in zip(w, RHO)]
    av = [abs(a) for a in v]
    if len(set(av)) < 5:
        return None, 0
    neg = sum(1 for a in v if a < 0)
    order = sorted(range(5), key=lambda i: -av[i])
    sgn = 1
    for i in range(5):
        for j in range(i + 1, 5):
            if order[i] > order[j]:
                sgn = -sgn
    s = [av[i] for i in order]
    if neg % 2 and s[4] != 0:
        s[4] = -s[4]
    return tuple(a - r for a, r in zip(s, RHO)), sgn


def exp_log_signed(T, gens, dmax):
    """Like chars.exp_log_graded, but every generator carries an integer multiplicity
    (negative = relation).  F[d] = {c2: W-invariant array (virtual)}."""
    G = {j: {} for j in range(1, dmax + 1)}
    for (d, c2, stat, wts, m) in gens:
        k = 1
        while k * d <= dmax:
            s = 1 if stat == "B" else (-1) ** (k + 1)
            arr = adams(T, wts, k) * (d * s * m)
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


def levi_character(content, dmax):
    """[(d, c2, lam, m)] Levi irreps (virtual) of PE[content] to fibre degree dmax."""
    T4 = DomTable("D", 4, max(64, 4 * dmax * dmax))
    for (d, c2, st, ir, m) in content:
        assert (c2 % 2) == (1 if ir in ("8s", "8c") else 0), f"parity: {ir} with c2={c2}"
    gens = [(d, c2, st, IRREP[ir], m) for (d, c2, st, ir, m) in content if d <= dmax]
    F = exp_log_signed(T4, gens, dmax)
    out = []
    for d in range(dmax + 1):
        for c2, arr in F[d].items():
            for lam, m in decompose_dict(T4, arr).items():
                if m:
                    out.append((d, c2, lam, m))
    return out


def bwb_chi(levi, degmax):
    out = {}
    for (d, c2, lam, m) in levi:
        t = 0
        while d + t <= degmax:
            w, s = bott((c2 + 2 * t,) + tuple(lam))
            if w is not None:
                dd = out.setdefault(d + t, {})
                dd[w] = dd.get(w, 0) + s * m
            t += 1
    return {k: {w: m for w, m in v.items() if m} for k, v in out.items()}


def chi(content, dmax):
    return bwb_chi(levi_character(content, dmax), dmax)


def dump(path, so10, dmax, meta):
    import json
    with open(path, "w") as f:
        json.dump(dict(meta, dmax=dmax,
                       so10={str(d): [[list(w), m] for w, m in sorted(v.items()) if m]
                             for d, v in so10.items()}), f, separators=(",", ":"))
