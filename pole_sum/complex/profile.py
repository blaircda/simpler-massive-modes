"""
Necessary-condition test for a complex with terms q^(ml) V_m (Cor. 4 / PROOF_POS sec. 7) and cohomology in
ONE degree m0, SO(6)-equivariant and grade-preserving.  If such a complex exists, then at each doubled grade d
and SO(6) irrep nu, with c_m = [chi_nu][t^d] q^(ml) V_m:
   heads  h_M = sum_{m<=M} (-1)^(M-m) c_m  >= 0  for M < m0   (rank of d out of degree M, exactness below m0)
   tails  t_M = sum_{m>=M} (-1)^(m-M) c_m  >= 0  for M > m0
(and the cohomology is (-1)^m0 * Psi).  Same test with the block grading by s = m - 2k (same parity as m).
Reports, per (l, nu, d), the set of admissible m0.  Reads no data (table from ../positivity_proof/vtable.py).
Usage: profile.py G cmax
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "positivity_proof"))
import numpy as np
import vtable

G = int(sys.argv[1]); cmax = int(sys.argv[2])
cdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "positivity_proof", "cache")
tab, D = vtable.build(G, cmax, cache_dir=cdir if os.path.exists(os.path.join(cdir, f"vtab_G{G}_c{cmax}.pkl")) else "cache")
sh = lambda c, d: vtable.tshift(c, d, G)


def blocks(l2, nu):
    """dict (m,k) -> series of the positive block q^(ml) q^(k-1)(1-q^(s+1))|b(m,k)| (doubled grades)."""
    out = {}
    for (m, k, nn), c in tab.items():
        if nn != nu or m * l2 > G:
            continue
        s = m - 2 * k
        c = c * (-1) ** s
        t = sh(c, 2 * (k - 1)) - sh(c, 2 * (k - 1) + 2 * (s + 1))
        out[(m, k)] = sh(t, m * l2)
    return out


def admissible(c):
    """c: dict degree -> nonneg int (degrees with parity = sign). returns list of admissible even m0."""
    degs = sorted(c)
    if not degs:
        return None
    lo, hi = degs[0], degs[-1]
    res = []
    for m0 in range(lo - (lo % 2), hi + 2, 2):
        ok = True
        h = 0
        for M in range(lo, m0):
            h = c.get(M, 0) - h
            if h < 0:
                ok = False; break
        if ok:
            t = 0
            for M in range(hi, m0, -1):
                t = c.get(M, 0) - t
                if t < 0:
                    ok = False; break
        if ok:
            res.append(m0)
    return res


for l2 in (1, 2, 3, 4):
    for nu in D:
        if nu[0] % 2 != l2 % 2:
            continue
        B = blocks(l2, nu)
        if not B:
            continue
        stats = {}
        for name, key in (("m", lambda m, k: m), ("s", lambda m, k: m - 2 * k)):
            fails = []; top = 0; bot = 0; ngr = 0; neg_signed = 0
            for d in range(G + 1):
                c = {}
                for (m, k), ser in B.items():
                    v = int(ser[d])
                    if v:
                        c[key(m, k)] = c.get(key(m, k), 0) + v
                if not c:
                    continue
                if any(v < 0 for v in c.values()):
                    neg_signed += 1
                ngr += 1
                a = admissible(c)
                degs = sorted(c)
                if not a:
                    fails.append(d)
                else:
                    hiev = degs[-1] - degs[-1] % 2
                    top += (hiev in a) or (degs[-1] + 1 in a)
                    bot += (degs[0] + degs[0] % 2 in a)
            stats[name] = (ngr, len(fails), fails[:6], top, bot, neg_signed)
        print(f"2l={l2} nu={nu} " + "  ".join(
            f"[{nm}] grades={v[0]} none={v[1]} first={v[2]} top_ok={v[3]} bottom_ok={v[4]}" for nm, v in stats.items()), flush=True)
