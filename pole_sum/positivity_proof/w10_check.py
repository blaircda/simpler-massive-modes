"""
Line 3 (structure): is the Conjecture-C uplift free over Sym(q.10), i.e. is
    W10 = (sum_n q^n A_n) * PE[-q.10],   W10_d = sum_k (-1)^k Lambda^k(10) (x) A_{d+1-k},
non-negative (cf. uplift_structure S19, where W9 = Z_m PE[-q.9] >= 0 for d >= 8 implies Regge monotonicity
of r^9)?  Res W10_d = W9_d.  A_n is built from the formula alone: heads = truncated pole sum (signed l5)
+ singlet line, A_n = T(A_{n-1}) + E_n.  Tensor products by Brauer-Klimyk.  Reads no data (only the
scan's own S_k cache).  Usage: w10_check.py NW
"""
import itertools, sys
import explore_load as L
sys.path.insert(0, '../positivity_scan')
import scan

NW = int(sys.argv[1]) if len(sys.argv) > 1 else 20
nmax, S = L.load(40)
assert NW <= nmax
V10 = [tuple(2 * s if i == j else 0 for i in range(5)) for j in range(5) for s in (1, -1)]
EXT = {0: {(0,) * 5: 1}}
for k in range(1, 11):
    d = {}
    for c in itertools.combinations(V10, k):
        w = tuple(sum(x) for x in zip(*c))
        d[w] = d.get(w, 0) + 1
    EXT[k] = d
RHO = (8, 6, 4, 2, 0)


def dominate_D5(v):
    """Weyl-reflect v (doubled, regular expected) to the dominant chamber; return (dom, sign) or None if singular."""
    a = list(v)
    sign = 1
    # sort by absolute value descending with sign changes in pairs
    absd = sorted(range(5), key=lambda i: -abs(a[i]))
    perm = absd
    # sign of permutation
    p = list(perm); s = 1
    for i in range(5):
        while p[i] != i:
            j = p[i]; p[i], p[j] = p[j], p[i]; s = -s
    b = [abs(a[i]) for i in perm]
    neg = sum(1 for x in a if x < 0)
    if len(set(b)) < 5:
        return None
    if neg % 2 == 1:
        if b[4] == 0:
            return None
        b[4] = -b[4]
    return tuple(b), s


def tensor(A, k):
    out = {}
    for lam, m in A.items():
        for mu, c in EXT[k].items():
            v = tuple(lam[i] + mu[i] + RHO[i] for i in range(5))
            r = dominate_D5(v)
            if r is None:
                continue
            dom, s = r
            key = tuple(dom[i] - RHO[i] for i in range(5))
            out[key] = out.get(key, 0) + s * c * m
    return out


A = {0: {}}
for n in range(1, NW + 1):
    F, _ = scan.level(S, n)
    E = {c: t for c, (t, _) in F.items() if t}
    s, _ = scan.singlet(S, n)
    if s:
        E[(0, 0, 0, 0, 0)] = s
    An = {}
    for c, m in A[n - 1].items():
        c2 = (c[0] + 2,) + c[1:]
        An[c2] = An.get(c2, 0) + m
    for c, m in E.items():
        An[c] = An.get(c, 0) + m
    A[n] = {c: m for c, m in An.items() if m}
    assert all(m > 0 for m in A[n].values())
for d in range(0, NW):
    W = {}
    for k in range(0, 11):
        if d + 1 - k < 1:
            break
        for c, v in tensor(A[d + 1 - k], k).items():
            W[c] = W.get(c, 0) + (-1) ** k * v
    W = {c: v for c, v in W.items() if v}
    neg = {c: v for c, v in W.items() if v < 0}
    print(f"d={d}: {len(W)} irreps, {len(neg)} negative", sorted(neg.items())[:8], flush=True)
