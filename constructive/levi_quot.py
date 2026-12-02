"""
Builder for the kappa-constrained Levi-Fock candidates (reads no data, imports no baseline or
uplift file, does not import verify.py).

Levi (SO(8) x GL1) Fock algebra on
    x_m  : 8_v boson,   depth m+1,    charge c_x(m) = alpha (m-1)        (alpha = None: x_1 only)
    th_m : 8_s fermion, depth m+1/2,  charge c_th(m) = 1/2 + beta (m-1)
(fibre degree = depth + charge - ... : d(x_m) = m+1+c_x(m), d(th_m) = m+1/2+c_th(m))
modulo the transverse kappa relations
    (x_i-slash th_j) = 0  in 8_c    for (i, j) in a pre-registered pair set,
where x-slash is the Clifford action 8_v x 8_s -> 8_c (Jordan-Wigner realisation on Lambda(C^4),
8_s = even part).  The quotient is an honest graded Levi module (positivity manifest); its
character is computed EXACTLY by linear algebra: for every (degree, doubled charge, fermion
number, dominant SO(8) weight) the quotient dimension is
    #monomials - rank(span{relation component * monomial})        (rank over GF(32003)).
The Levi character is decomposed into SO(8) irreps and pushed to SO(10) by Borel-Weil
(chars.borel_weil), exactly as for the split candidates.

Usage: levi_quot.py NAME ALPHA BETA PAIRS DMAX OUT.json
   ALPHA: integer or 'none';  BETA: integer;  PAIRS: 'all' | 'diag11'
"""
import json
import os
import sys
import time
from collections import defaultdict
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from chars import S8, C8, V8, DomTable, borel_weil  # noqa: E402

PRIME = 32003
CHECKW = int(os.environ.get("CHECKW", "0"))   # also compute non-dominant weight spaces to this degree


def sign_word(n_occ, k):
    """Jordan-Wigner sign (-1)^{sum_{l<k} n_l}."""
    return -1 if sum(n_occ[:k]) % 2 else 1


def slash_table():
    """List of (tau in 8c, [(vec weight, spin weight sigma in 8s, coeff)]) for x-slash theta."""
    out = []
    for tau in C8:
        terms = []
        n_tau = [1 if t > 0 else 0 for t in tau]
        for k in range(4):
            # creation a_k^dag (vector weight +e_k) on sigma with n_k = 0 -> tau with n_k = 1
            if n_tau[k] == 1:
                sig = list(tau); sig[k] = -1
                n_sig = [1 if t > 0 else 0 for t in sig]
                vw = tuple(2 if i == k else 0 for i in range(4))
                terms.append((vw, tuple(sig), sign_word(n_sig, k)))
            else:  # annihilation a_k (vector weight -e_k) on sigma with n_k = 1
                sig = list(tau); sig[k] = 1
                n_sig = [1 if t > 0 else 0 for t in sig]
                vw = tuple(-2 if i == k else 0 for i in range(4))
                terms.append((vw, tuple(sig), sign_word(n_sig, k)))
        out.append((tau, terms))
    return out


def variables(alpha, beta, dmax):
    """Variables: (kind, mode, weight, degree, charge2).  Returns list and per-mode index maps."""
    var = []
    xidx, tidx = {}, {}
    m = 1
    while True:
        any_added = False
        if alpha is not None or m == 1:
            c2 = 0 if alpha is None else 2 * alpha * (m - 1)
            d = m + 1 + c2 // 2
            if d <= dmax:
                xidx[m] = {}
                for w in V8:
                    xidx[m][w] = len(var)
                    var.append(("B", m, w, d, c2))
                any_added = True
        c2 = 1 + 2 * beta * (m - 1)
        d2 = 2 * m + 1 + c2
        if d2 // 2 <= dmax:
            tidx[m] = {}
            for w in S8:
                tidx[m][w] = len(var)
                var.append(("F", m, w, d2 // 2, c2))
            any_added = True
        if not any_added and m > 1:
            break
        m += 1
    return var, xidx, tidx


def enumerate_monomials(var, dmax):
    """All monomials of degree <= dmax as (bos tuple sorted with repetition, ferm tuple sorted).
    Grouped: key (d, c2, p, weight) -> list of monomials."""
    groups = defaultdict(list)
    nv = len(var)
    wt = [v[2] for v in var]

    def rec(i, d, c2, w, bos, ferm):
        if i == nv:
            groups[(d, c2, len(ferm), w)].append((tuple(bos), tuple(ferm)))
            return
        kind, _, wi, di, ci = var[i]
        if kind == "F":
            rec(i + 1, d, c2, w, bos, ferm)
            if d + di <= dmax:
                rec(i + 1, d + di, c2 + ci, tuple(a + b for a, b in zip(w, wi)), bos, ferm + [i])
        else:
            e = 0
            dd, cc, ww, bb = d, c2, w, list(bos)
            while dd <= dmax:
                rec(i + 1, dd, cc, ww, bb, ferm)
                dd += di; cc += ci; ww = tuple(a + b for a, b in zip(ww, wi)); bb = bb + [i]
                e += 1
    rec(0, 0, 0, (0, 0, 0, 0), [], [])
    return groups


def is_dom_D4(w):
    return w[0] >= w[1] >= w[2] >= abs(w[3])


def main():
    name, a_s, b_s, pairs_s, dmax, out = sys.argv[1:7]
    alpha = None if a_s == "none" else int(a_s)
    beta, dmax = int(b_s), int(dmax)
    t0 = time.time()
    var, xidx, tidx = variables(alpha, beta, dmax)
    if pairs_s == "all":
        pairs = [(i, j) for i in xidx for j in tidx]
    elif pairs_s == "none":          # calibration: plain Fock (must equal levi_fock.py)
        pairs = []
    elif pairs_s == "diag11":
        pairs = [(1, 1)] if 1 in xidx and 1 in tidx else []
    else:
        raise ValueError(pairs_s)
    # relation components: (deg, c2, weight, [(bos var, ferm var, coeff)])
    rels = []
    for (i, j) in pairs:
        di, ci = var[xidx[i][V8[0]]][3], var[xidx[i][V8[0]]][4]
        dj, cj = var[tidx[j][S8[0]]][3], var[tidx[j][S8[0]]][4]
        if di + dj > dmax:
            continue
        for tau, terms in slash_table():
            rels.append((di + dj, ci + cj, tau, [(xidx[i][vw], tidx[j][sg], c) for vw, sg, c in terms]))
    groups = enumerate_monomials(var, dmax)
    nmono = sum(len(v) for v in groups.values())
    print(f"[{name}] {len(var)} variables, {len(rels)} relation components, {nmono} monomials "
          f"to degree {dmax} [{time.time()-t0:.1f}s]", flush=True)
    from sage.all import GF, matrix  # noqa: E402
    Fq = GF(PRIME)
    index = {k: {m: r for r, m in enumerate(v)} for k, v in groups.items()}
    levi_dom = defaultdict(int)
    wcheck = {}   # (d, c2, weight) -> quotient dimension (dominant weights only)
    maxsz = 0
    for key, monos in groups.items():
        d, c2, p, w = key
        if not is_dom_D4(w) and not (CHECKW and d <= CHECKW):
            continue
        ncol = len(monos)
        rows = []
        if p >= 1:
            for (dr, cr, tau, terms) in rels:
                k2 = (d - dr, c2 - cr, p - 1, tuple(a - b for a, b in zip(w, tau)))
                for (bos, ferm) in groups.get(k2, ()):
                    row = {}
                    for (bv, fv, cf) in terms:
                        if fv in ferm:
                            continue
                        pos = sum(1 for f in ferm if f < fv)
                        s = -cf if pos % 2 else cf
                        nb = tuple(sorted(bos + (bv,)))
                        nf = tuple(sorted(ferm + (fv,)))
                        col = index[key][(nb, nf)]
                        row[col] = (row.get(col, 0) + s) % PRIME
                    row = {c: v for c, v in row.items() if v}
                    if row:
                        rows.append(row)
        rank = 0
        if rows:
            maxsz = max(maxsz, len(rows) * ncol)
            M = matrix(Fq, len(rows), ncol, {(r, c): v for r, row in enumerate(rows) for c, v in row.items()},
                       sparse=True)
            rank = M.rank()
        if ncol - rank:
            levi_dom[(d, c2, w)] += ncol - rank
            if not is_dom_D4(w):
                wcheck[(d, c2, w)] = ncol - rank
    print(f"[{name}] quotient weight spaces done (largest matrix {maxsz} entries) [{time.time()-t0:.1f}s]",
          flush=True)
    if CHECKW:
        from chars import orbit
        bad = 0
        for (d, c2, w), m in wcheck.items():
            dom = tuple(sorted((abs(a) for a in w), reverse=True))
            if sum(1 for a in w if a < 0) % 2 and dom[-1]:
                dom = dom[:-1] + (-dom[-1],)
            if levi_dom.get((d, c2, dom), 0) - sum(v for (dd, cc, ww), v in wcheck.items() if (dd, cc, ww) == (d, c2, dom)) != m:
                bad += 1
        print(f"[{name}] W(D4)-invariance check of quotient weight spaces, degree <= {CHECKW}: "
              f"{len(wcheck)} non-dominant spaces, {bad} mismatches", flush=True)
        for k in list(levi_dom):
            if not is_dom_D4(k[2]):
                del levi_dom[k]
    # decompose dominant-weight multiplicities into SO(8) irreps per (d, c2)
    T4 = DomTable("D", 4, max(64, 4 * dmax * dmax))
    bydc = defaultdict(lambda: T4.zeros())
    for (d, c2, w), m in levi_dom.items():
        bydc[(d, c2)][T4.index[w]] += m
    levi = []
    for (d, c2), arr in bydc.items():
        dec = T4.to_dict(T4.decompose(arr))
        for lam, m in dec.items():
            assert m > 0, f"negative SO(8) multiplicity in a genuine module: {(d, c2, lam, m)}"
            levi.append((d, c2, lam, m))
    so10 = borel_weil(levi, dmax)
    with open(out, "w") as f:
        json.dump({"builder": "constructive/levi_quot.py", "name": name, "alpha": alpha, "beta": beta,
                   "pairs": pairs_s, "dmax": dmax,
                   "levi": [[d, c2, list(lam), m] for (d, c2, lam, m) in sorted(levi)],
                   "so10": {str(d): [[list(w), m] for w, m in sorted(v.items()) if m]
                            for d, v in so10.items()}}, f, separators=(",", ":"))
    print(f"[{name}] {len(levi)} Levi irreps; wrote {out} [{time.time()-t0:.1f}s]", flush=True)


if __name__ == "__main__":
    main()
