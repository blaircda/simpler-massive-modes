"""
The rank-1 template (NOTE.md sec. 3), checked exactly.  Reads no data.
(1) Residue expansion of one x-boson:  [x^l] prod_{j>=2} 1/(1 - q^j x) = q^(2l)/(q;q)_l  equals
        sum_{m>=2} (-1)^m q^(ml) q^C(m-1,2) / ((q;q)_(m-2) (q;q)_inf),
    and the m-th term is q^(2l) * ch[ Lambda^(m-2)(xi_(l+1), xi_(l+2), ...) (x) Sym(c_1, c_2, ...) ]:
    the Koszul complex of the regular sequence c_(l+1), c_(l+2), ... (d xi_i = c_i), whose homology is
    Sym(c_1..c_l) in degree 0 only.  Checked: identity of series, and the Koszul homology ranks computed from
    an explicit differential (sparse rational linear algebra) at every grade <= Q for l = 0..3.
(2) Fixed-point check of the GL(2) picture (NOTE.md sec. 4): at the point {k, k'} of Gr(2, modes >= 1) the
    tangent weights q^(j-k), q^(j-k') (j != k, k') give
        prod (1 - w)^(-1) = (-1)^(k+k'-1) q^(-e) (1 - q^(s+1))^2 / ((q;q)_inf^2 (q;q)_(k-1) (q;q)_(k'-1)),
    s = k' - k - 1: sign (-1)^m (m = k + k' - 1) and the (1 - q^(s+1))^2 of Cor. 4.  Checked as series.
Usage: toy_check.py Q
"""
import sys, itertools
from fractions import Fraction
Q = int(sys.argv[1]) if len(sys.argv) > 1 else 24


def mul(a, b):
    out = [0] * (Q + 1)
    for i, x in enumerate(a):
        if x:
            for j in range(Q + 1 - i):
                out[i + j] += x * b[j]
    return out


def inv_poch(lo, hi):
    s = [1] + [0] * Q
    for j in range(lo, (hi if hi is not None else Q) + 1):
        if j > Q:
            break
        for d in range(j, Q + 1):
            s[d] += s[d - j]
    return s


def shift(a, e):
    return [0] * e + a[:Q + 1 - e] if e <= Q else [0] * (Q + 1)


ok1 = True
for l in range(0, 6):
    lhs = shift(inv_poch(1, l), 2 * l)
    rhs = [0] * (Q + 1)
    for m in range(2, Q + 3):
        t = shift(mul(inv_poch(1, m - 2), inv_poch(1, None)), m * l + (m - 1) * (m - 2) // 2)
        rhs = [x + (-1) ** m * y for x, y in zip(rhs, t)]
        # Koszul term: q^(2l) Lambda^(m-2)(modes >= l+1) Sym(modes >= 1)
        j = m - 2
        kos = shift(mul(inv_poch(1, j), inv_poch(1, None)), 2 * l + j * (l + 1) + j * (j - 1) // 2)
        ok1 &= (kos == t)
    ok1 &= (lhs == rhs)
print("(1) residue expansion = Koszul Euler characteristic, terms equal:", ok1)

# explicit Koszul homology: polynomial ring in c_1..c_Q (graded by mode), exterior in xi_(l+1).., d xi_i = c_i
def monomials(deg, maxmode):
    """partitions of deg into parts <= maxmode, as sorted tuples"""
    out = []
    def rec(rem, mx, cur):
        if rem == 0:
            out.append(tuple(cur)); return
        for p in range(min(rem, mx), 0, -1):
            cur.append(p); rec(rem - p, p, cur); cur.pop()
    rec(deg, maxmode, [])
    return out


def rank(rows):
    """rank of a list of sparse rows (dict col->Fraction) by Gaussian elimination."""
    piv = {}
    r = 0
    for row in rows:
        row = dict(row)
        while row:
            c = max(row)
            if c in piv:
                prow = piv[c]; f = row[c] / prow[c]
                for k, v in prow.items():
                    row[k] = row.get(k, 0) - f * v
                    if row[k] == 0:
                        del row[k]
            else:
                piv[c] = row; r += 1; break
    return r


ok2 = True
QK = min(Q, 14)
for l in range(0, 4):
    for g in range(0, QK + 1):
        # basis of degree j: (fermion set S subset {l+1..}, |S| = j, monomial in c) of total grade g
        def basis(j):
            B = []
            for S in itertools.combinations(range(l + 1, g + 1), j):
                rest = g - sum(S)
                if rest < 0:
                    continue
                for mono in monomials(rest, g):
                    B.append((S, mono))
            return B
        dims, ranks = [], []
        bases = [basis(j) for j in range(0, g + 1)]
        idx = [{b: i for i, b in enumerate(B)} for B in bases]
        for j in range(1, g + 1):
            rows = []
            for S, mono in bases[j]:
                row = {}
                for pos, i in enumerate(S):
                    S2 = S[:pos] + S[pos + 1:]
                    mono2 = tuple(sorted(mono + (i,), reverse=True))
                    key = idx[j - 1][(S2, mono2)]
                    row[key] = row.get(key, 0) + Fraction((-1) ** pos)
                rows.append(row)
            ranks.append(rank(rows))
        H = []
        for j in range(0, g + 1):
            rin = ranks[j] if j < len(ranks) else 0          # rank of d: C_(j+1) -> C_j
            rout = ranks[j - 1] if j >= 1 else 0             # rank of d: C_j -> C_(j-1)
            H.append(len(bases[j]) - rout - rin)
        expect0 = len(monomials(g, l)) if l > 0 else (1 if g == 0 else 0)
        if H[0] != expect0 or any(H[1:]):
            ok2 = False
            print("  Koszul homology mismatch", l, g, H)
print(f"(1') explicit Koszul homology concentrated in degree 0 = Sym(c_1..c_l), grades <= {QK}, l <= 3:", ok2)

# (2) Gr(2) tangent weights
ok3 = True
for k in range(1, 6):
    for kk in range(k + 1, 9):
        s = kk - k - 1
        # product over j != k,kk, j >= 1 (truncate j <= Q + kk + 2) of 1/(1 - q^(j-k)) 1/(1 - q^(j-kk)), as Laurent:
        num_sign, e, ser = 1, 0, [1] + [0] * Q
        for j in range(1, Q + kk + 3):
            if j in (k, kk):
                continue
            for a in (j - k, j - kk):
                if a > 0:
                    if a <= Q:
                        ser = mul(ser, inv_poch(a, a))
                else:   # 1/(1 - q^a), a < 0  =  -q^(-a)/(1 - q^(-a))
                    num_sign *= -1; e += -a
                    ser = mul(ser, inv_poch(-a, -a))
        target = mul(mul(mul(inv_poch(1, None), inv_poch(1, None)), inv_poch(1, k - 1)), inv_poch(1, kk - 1))
        two = [0] * (Q + 1); two[0] = 1
        if s + 1 <= Q: two[s + 1] -= 2
        if 2 * (s + 1) <= Q: two[2 * (s + 1)] += 1
        target = mul(target, two)
        m = k + kk - 1
        ok3 &= (ser == target) and (num_sign == (-1) ** m)
print("(2) Gr(2) fixed point {k,k'}: (1-q^(s+1))^2/((q;q)_inf^2 (q;q)_(k-1)(q;q)_(k'-1)), sign (-1)^m:", ok3)
