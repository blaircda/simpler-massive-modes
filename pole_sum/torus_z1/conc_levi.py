"""
Test (i) (pre-registered in STATUS.md): per-piece one-degree concentration of the Levi-refined Regge complexes.

R(lambda, j): hatS_1 <- q^j hatS_2 <- ... (hatS_k in degree k-1).  The degree k-1 term at doubled H-grade p is
m_k(lambda; n_h, N_B, N2) at D2 = p - (k-1) 2j  (levi_t.py: K_8-projected, i.e. the alternating Kostant sum).
For a charge vector ch = (h, beta, a2) and sector offsets b (b_1 = 0) the piece label is
        Q = h n_h + beta N_B + a2 N2 + b_k.
A piece passes if all its cohomology can sit in the Bott degree d0 (rank inequalities, as regge_diff/conc_test.py;
a negative entry is a failure), or is exact at a singular weight.

Also reported (not deciding):
  chi-level      : (-1)^d0 chi_Q >= 0 (chi_Q = 0 at singular weights) instead of the rank inequalities;
  E_1 double     : the honest nonnegative terms C[l] (Kostant length l) placed in total degree k-1+l;
  genuineness    : whether any m-piece (k, lambda, D2, Q) is negative;
  regge_diff deaths: whether the p = 7 (A+-, C) and p = 9 (E+-) single-state conflicts are lifted.
Input: results/levi_P{P}.pkl written by levi_t.py (this folder's builder; reads no data).
Usage: conc_levi.py [P=30] [R=30]
"""
import itertools
import math
import os
import pickle
import sys
import time
from collections import defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
P = int(sys.argv[1]) if len(sys.argv) > 1 else 30
R = int(sys.argv[2]) if len(sys.argv) > 2 else 30

PRIMARY = [("A+", (1, 1, 1, 1), 3, 0), ("A-", (1, 1, 1, -1), 3, 0),
           ("B", (0, 0, 0, 0), 4, 0), ("C", (2, 0, 0, 0), 4, 0),
           ("D+", (1, 1, 1, 1), 5, 0), ("D-", (1, 1, 1, -1), 5, 0),
           ("E+", (3, 1, 1, 1), 1, 1), ("E-", (3, 1, 1, -1), 1, 1),
           ("F+", (5, 5, 1, 1), 1, 2), ("F-", (5, 5, 1, -1), 1, 2),
           ("G+", (7, 7, 7, 1), 1, 3), ("G-", (7, 7, 7, -1), 1, 3)]
SINGULAR = [("Z:A+", (1, 1, 1, 1), 1, None), ("Z:A-", (1, 1, 1, -1), 1, None), ("Z:C", (2, 0, 0, 0), 2, None),
            ("Z:E+", (3, 1, 1, 1), 3, None), ("Z:E-", (3, 1, 1, -1), 3, None)]


def bott(c, j2):
    first = j2 + 6
    co = [c[0] + 6, c[1] + 4, c[2] + 2, abs(c[3])]
    return None if first in co else sum(1 for x in co if x > first)


for lab, c, j2, d0 in PRIMARY + SINGULAR:
    assert bott(c, j2) == d0, (lab, bott(c, j2), d0)


def charge_vectors():
    out = []
    for v in itertools.product(range(-2, 3), repeat=3):
        if v == (0, 0, 0) or math.gcd(math.gcd(abs(v[0]), abs(v[1])), abs(v[2])) != 1:
            continue
        if next(x for x in v if x != 0) < 0:
            continue
        out.append(v)
    return out


def load():
    with open(os.path.join(HERE, "results", f"levi_P{P}.pkl"), "rb") as fh:
        raw = pickle.load(fh)
    return raw["C"]


def m_of(CC):
    s = np.array([(-1) ** l for l in range(7)])
    return np.tensordot(s, CC, axes=(0, 0))


class Data:
    def __init__(self, C):
        self.C = C
        self.m = {k: {lam: m_of(CC) for lam, CC in r.items()} for k, r in C.items()}

    def pieces(self, k, lam, D2, ch, e1=False):
        """{Q (without offset): value}; e1=True: {(Q, l): value} from C[l]."""
        h, b, a2 = ch
        out = defaultdict(int)
        if e1:
            CC = self.C[k].get(lam)
            if CC is None:
                return out
            for l, nh, nb, n2 in zip(*np.nonzero(CC[:, D2])):
                out[(h * nh + b * nb + a2 * n2, int(l))] += int(CC[l, D2, nh, nb, n2])
            return out
        mm = self.m[k].get(lam)
        if mm is None:
            return out
        for nh, nb, n2 in zip(*np.nonzero(mm[D2])):
            out[h * nh + b * nb + a2 * n2] += int(mm[D2, nh, nb, n2])
        return {Q: v for Q, v in out.items() if v}


def conditions(D, classes, ch, e1=False):
    out = []
    for lab, c, j2, d0 in classes:
        for p2 in range(P + 1):
            terms = {}
            for k in D.C:
                D2 = p2 - (k - 1) * j2
                if D2 < 0 or D2 > P:
                    continue
                pc = D.pieces(k, c, D2, ch, e1)
                if pc:
                    terms[k] = pc
            if terms:
                out.append(dict(lab=lab, c=c, j2=j2, d0=d0, p2=p2, terms=terms, kmax=max(terms)))
    return out


def conc(x, d0):
    if not x:
        return None
    lo, hi = min(0, min(x)), max(x)
    if d0 is None:
        h = 0
        for M in range(lo, hi + 1):
            h = x.get(M, 0) - h
            if h < 0:
                return ("below", M, h)
        return None if h == 0 else ("chi", hi, h)
    h = 0
    for M in range(lo, d0):
        h = x.get(M, 0) - h
        if h < 0:
            return ("below", M, h)
    t = 0
    for M in range(hi, d0, -1):
        t = x.get(M, 0) - t
        if t < 0:
            return ("above", M, t)
    H = x.get(d0, 0) - h - t
    return None if H >= 0 else ("at d0", d0, H)


def chi_test(x, d0):
    chi = sum((-1) ** M * v for M, v in x.items())
    if d0 is None:
        return None if chi == 0 else ("chi", None, chi)
    return None if (-1) ** d0 * chi >= 0 else ("chi sign", d0, (-1) ** d0 * chi)


def check(cond, b, mode="rank"):
    pieces = defaultdict(lambda: defaultdict(int))
    for k, pc in cond["terms"].items():
        for key, v in pc.items():
            if isinstance(key, tuple):
                Q, l = key
                pieces[Q + b[k]][k - 1 + l] += v
            else:
                pieces[key + b[k]][k - 1] += v
    worst = None
    for Q, x in pieces.items():
        r = conc(x, cond["d0"]) if mode == "rank" else chi_test(x, cond["d0"])
        if r and (worst is None or r[2] < worst[1][2]):
            worst = (Q, r, dict(sorted(x.items())))
    return worst


def search(conds, mode="rank", cap=1):
    sectors = sorted({k for cd in conds for k in cd["terms"]} | {1})
    by_k = defaultdict(list)
    for cd in conds:
        by_k[cd["kmax"]].append(cd)
    b = {1: 0}
    found = [0, None]
    for cd in by_k[1]:
        if check(cd, b, mode):
            return 0, None

    def rec(i):
        if found[0] >= cap:
            return
        if i == len(sectors):
            found[0] += 1
            if found[1] is None:
                found[1] = dict(b)
            return
        k, prev = sectors[i], sectors[i - 1]
        for Dk in range(-R, R + 1):
            b[k] = b[prev] + Dk
            if all(check(cd, b, mode) is None for cd in by_k[k]):
                rec(i + 1)
                if found[0] >= cap:
                    break
        del b[k]
    rec(1)
    return found[0], found[1]


def pstar(conds, mode="rank"):
    """largest cutoff with a surviving universal offset vector; (p*, survivor at p*, first failing cutoff)."""
    best, surv = -1, None
    grades = sorted({cd["p2"] for cd in conds})
    for pc in grades:
        n, s = search([cd for cd in conds if cd["p2"] <= pc], mode)
        if n == 0:
            return best, surv, pc
        best, surv = pc, s
    return P, surv, None


def death_detail(conds, b, pc, mode="rank"):
    out = []
    for cd in conds:
        if cd["p2"] != pc:
            continue
        w = check(cd, {k: b.get(k, 0) for k in cd["terms"]}, mode)
        if w:
            Q, (kind, M, deficit), x = w
            out.append(f"{cd['lab']} Q={Q} [{kind} deg {M}, deficit {deficit}] piece {x}")
    return out


def main():
    t0 = time.time()
    D = Data(load())
    print(f"P={P}, R={R}; loaded levi tables, sectors {sorted(D.C)} [{time.time() - t0:.0f}s]")
    chs = charge_vectors()
    named = {(0, 0, 1): "N2", (1, 0, 1): "F_Z = n_h + N2"}
    print(f"{len(chs)} charge vectors (h, beta, a2) in [-2,2]^3, primitive, up to sign\n")

    # ungraded sanity: total m reproduces the Bott rule
    conds0 = conditions(D, PRIMARY, (0, 0, 0))
    bad = [(cd["lab"], cd["p2"]) for cd in conds0 if check(cd, {k: 0 for k in cd["terms"]})]
    print("ungraded sanity (all charges summed): primary failures:", bad or "none", f"({len(conds0)} conditions)")
    sc0 = conditions(D, SINGULAR, (0, 0, 0))
    bad = [(cd["lab"], cd["p2"]) for cd in sc0 if check(cd, {k: 0 for k in cd["terms"]})]
    print("ungraded singular weights exact:", "all" if not bad else bad)
    print("classes with content:", sorted({cd['lab'] for cd in conds0}), "\n")

    rows = []
    for ch in chs:
        conds = conditions(D, PRIMARY, ch)
        neg = [(cd["lab"], cd["p2"], k) for cd in conds for k, pc in cd["terms"].items() if min(pc.values()) < 0]
        n, surv = search(conds, "rank")
        p_r, s_r, f_r = (P, surv, None) if n else pstar(conds, "rank")
        nchi, _ = search(conds, "chi")
        p_c, _, f_c = (P, None, None) if nchi else pstar(conds, "chi")
        low = [cd for cd in conds if cd["p2"] <= 9 and cd["lab"] in ("A+", "A-", "C", "E+", "E-")]
        n9, s9 = search(low, "rank")
        rows.append((ch, n, p_r, f_r, s_r, nchi, p_c, neg, n9, s9, conds))
        tag = named.get(ch, "")
        print(f"ch={ch} {tag}: universal rank survivors {'YES' if n else 'none'}; p*={p_r}"
              + (f" (first dead cutoff {f_r})" if f_r is not None else "")
              + f"; chi-level p*={p_c}; regge_diff p<=9 deaths lifted: {'yes' if n9 else 'no'}"
              + f"; negative m-pieces: {len(neg)}" + (f" (first {min(neg, key=lambda r: r[1])})" if neg else ""),
              flush=True)
        if not n and s_r is not None and f_r is not None:
            for line in death_detail(conds, s_r, f_r)[:3]:
                print("     at the p* survivor", s_r, "->", line)

    print("\n== summary ==")
    passing = [r[0] for r in rows if r[1]]
    print("charges passing (i) on every primary class at every grade p <=", P, ":", passing or "NONE")
    lifted = [r[0] for r in rows if r[8]]
    print("charges lifting the regge_diff p=7/p=9 single-state deaths (A+-, C, E+- at p<=9):", lifted or "none")
    hist = defaultdict(int)
    for r in rows:
        hist[r[3]] += 1
    print("first dead cutoff histogram (rank):", dict(sorted(hist.items(), key=lambda kv: (kv[0] is None, kv[0] or 0))))
    best = max(rows, key=lambda r: r[2])
    print("latest-surviving charge:", best[0], "p* =", best[2])

    print("\n== secondary (1): class-dependent offsets (rank), per class p*; named charges and the latest ==")
    for ch in [(0, 0, 1), (1, 0, 1), best[0]]:
        conds = next(r[10] for r in rows if r[0] == ch)
        line = []
        for lab, *_ in PRIMARY:
            sub = [cd for cd in conds if cd["lab"] == lab]
            if not sub:
                line.append(f"{lab}: no content")
                continue
            n, _ = search(sub, "rank")
            line.append(f"{lab}: survives" if n else f"{lab}: p*={pstar(sub, 'rank')[0]}")
        print(f"  {ch}: " + "; ".join(line))

    print("\n== secondary (2): singular weights exact in every Q-piece (refined Theorem Z), chi-level ==")
    for ch in chs:
        sc = conditions(D, SINGULAR, ch)
        n, _ = search(sc, "chi")
        if n or ch in named:
            print(f"  {ch}: {'SURVIVES' if n else 'dead, p*=%d' % pstar(sc, 'chi')[0]}")
    print("  (charges not listed: dead)")

    print("\n== secondary (3): E_1 double complex (terms C[l] >= 0 in total degree k-1+l), named charges ==")
    for ch in [(0, 0, 1), (1, 0, 1)]:
        conds = conditions(D, PRIMARY, ch, e1=True)
        n, _ = search(conds, "rank")
        print(f"  {ch}: " + ("survives" if n else "dead, p*=%d" % pstar(conds, 'rank')[0]))
    print(f"\ndone [{time.time() - t0:.0f}s]")


if __name__ == "__main__":
    main()
