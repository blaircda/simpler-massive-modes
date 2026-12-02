"""
AABN side of the comparison (run with ../../bin/sage-run aabn_side_sage.py).

Input: aabn_tables.json (transcribed by transcribe_aabn.py from AABN 0806.0584 App. B.2).
1. Transcription checks: every parsed Dynkin label has the dimension AABN print as subscript; the
   dimensions of P_h(t)/(1-t)^16 reproduce AABN's N_{m,n} table (App. B.1) where legible.
2. Full string partition function per level (AABN eq. for Z_1 generalised):
     Z(q,t) = sum_h q^h P_h(t) * prod_{n>=1} Lambda_{-q^n t}(16) Lambda_{-q^n/t}(16bar) Sym_{q^n}(10).
3. The pre-registered objects O1..O5 (STATUS.md) as signed SO(10) classes, orthogonal doubled coords.
Output: results_aabn.json
"""
import json
import os
import sys

from sage.all import WeylCharacterRing, QQ, ZZ

HERE = os.path.dirname(os.path.abspath(sys.argv[0])) if sys.argv[0] else os.getcwd()
HMAX = 5
R = WeylCharacterRing("D5", style="coroots")
tab = json.load(open(os.path.join(HERE, "aabn_tables.json")))


def irr(a):
    return R(*a)


one = irr([0, 0, 0, 0, 0])
V10 = irr([1, 0, 0, 0, 0])
S16 = irr([0, 0, 0, 0, 1])       # chiral, (1/2)^5
S16b = irr([0, 0, 0, 1, 0])      # antichiral
assert [list(w.to_vector()) for w in S16.monomial_coefficients()] == [[QQ(1) / 2] * 5]   # 16 = (1/2)^5

# ---- 1. transcription checks
P = {}
bad = 0
for h, terms in tab["P"].items():
    h = int(h)
    P[h] = {}
    for tp, c, a, d in terms:
        if irr(a).degree() != d:
            print(f"DIM MISMATCH level {h}: {a} printed {d}, Weyl {irr(a).degree()}")
            bad += 1
        P[h][tp] = P[h].get(tp, R(0)) + c * irr(a)
print(f"transcription: {sum(len(t) for t in tab['P'].values())} terms, {bad} dimension mismatches")

# field-antifield symmetry check (AABN 3.x): P_h(t) = -t^8 tau(P_h(1/t))  [ tau = chirality flip ]


def tau(chi):
    out = R(0)
    for w, c in chi.monomial_coefficients().items():
        v = list(w.to_vector())
        v[4] = -v[4]
        out += c * R(R.space()(v))
    return out


for h in range(HMAX + 1):
    lhs = P[h]
    rhs = {8 - tp: -tau(ch) for tp, ch in P[h].items()}
    ok = all((lhs.get(k, R(0)) - rhs.get(k, R(0))) == 0 for k in set(lhs) | set(rhs))
    print(f"field-antifield symmetry P_{h}(t) = -t^8 tau P_{h}(1/t): {ok}")

# N_{m,n} check: dim of P_h(t)/(1-t)^16 at t^n
Ntab = {0: {-1: 0, 0: 1, 1: 16, 2: 126, 3: 672, 4: 2772},
        1: {-1: 0, 0: 46, 1: 592, 2: 4068, 3: 19824, 4: 76824},
        2: {-4: -1, -1: 16, 0: 1073, 1: 11408, 2: 70522, 3: 320304, 4: 1180602},
        3: {-5: -16, -4: -46, -3: -16, -1: 592, 0: 16974, 1: 153408, 2: 868012, 3: 3716208, 4: 13125484},
        4: {-6: -126, -5: -592, -4: -1073, -3: -592, -1: 11408, 0: 205373, 1: 1617344, 2: 8479364,
            3: 34489920, 4: 1173525227},
        5: {-7: -672, -6: -4068, -5: -11408, -4: -16974, -3: -11408, -1: 152736, 0: 2031130,
            1: 14228752, 2: 69771888, 3: 271222800, 4: 892615196}}
from math import comb  # noqa: E402
for h in range(HMAX + 1):
    dims = {tp: ch.degree() for tp, ch in P[h].items()}
    mism = []
    for n, want in Ntab[h].items():
        got = sum(dd * comb(n - tp + 15, 15) for tp, dd in dims.items() if n - tp >= 0)
        if got != want:
            mism.append((n, got, want))
    print(f"N_(h={h},n) vs AABN table: mismatches {mism}")

# ---- 2. full partition function, level by level, as {tpow: character}


def mul(A, B):
    out = {}
    for a, x in A.items():
        for b, y in B.items():
            out[a + b] = out.get(a + b, R(0)) + x * y
    return {k: v for k, v in out.items() if v != 0}


def add(A, B, s=1):
    out = dict(A)
    for k, v in B.items():
        out[k] = out.get(k, R(0)) + s * v
    return {k: v for k, v in out.items() if v != 0}


# free nonzero modes: F[q-degree] = {tpow: char}
F = {0: {0: one}}
for m in range(1, HMAX + 1):
    fac = {}  # q-degree -> {tpow: char} for one mode number m
    ext16 = {k: (S16.exterior_power(k) if k else one) for k in range(HMAX // m + 1)}
    ext16b = {k: (S16b.exterior_power(k) if k else one) for k in range(HMAX // m + 1)}
    sym10 = {k: (V10.symmetric_power(k) if k else one) for k in range(HMAX // m + 1)}
    for i in range(HMAX // m + 1):
        for j in range(HMAX // m + 1 - i):
            for l in range(HMAX // m + 1 - i - j):
                qd = m * (i + j + l)
                tp = i - j
                ch = (-1) ** (i + j) * ext16[i] * ext16b[j] * sym10[l]
                fac.setdefault(qd, {})
                fac[qd][tp] = fac[qd].get(tp, R(0)) + ch
    newF = {}
    for a, X in F.items():
        for b, Y in fac.items():
            if a + b <= HMAX:
                newF[a + b] = add(newF.get(a + b, {}), mul(X, Y))
    F = newF
    print(f"free modes m={m} done")

Z = {}
for h in range(HMAX + 1):
    acc = {}
    for hp in range(h + 1):
        acc = add(acc, mul(P[hp], F[h - hp]))
    Z[h] = acc
    print(f"Z_{h}: t-range {min(acc)}..{max(acc)}")

# ---- 3. objects
delta_c = S16 - S16b      # = prod_i (x_i^1/2 - x_i^-1/2) in AABN's chirality


def at(D, t):
    return sum((t ** k * v for k, v in D.items()), R(0))


def hw2(w):
    return tuple(int(2 * x) for x in w.to_vector())


def divide_delta(chi):
    """chi / (16 - 16bar) by peeling; returns (quotient, remainder)."""
    Y = R(0)
    rem = chi
    rho = [4, 3, 2, 1, 0]
    for _ in range(100000):
        terms = [(w, c) for w, c in rem.monomial_coefficients().items() if hw2(w)[4] > 0]
        if not terms:
            break
        w, c = max(terms, key=lambda wc: (sum(r * x for r, x in zip(rho, hw2(wc[0]))), hw2(wc[0])[4]))
        mv = [x - QQ(1) / 2 for x in w.to_vector()]
        Vmu = R(R.space()(mv))
        if mv[4] != 0:                       # keep the quotient tau-symmetric
            Vmu += R(R.space()(mv[:4] + [-mv[4]]))
        Y += c * Vmu
        rem = rem - c * delta_c * Vmu
    return Y, rem


def classes(chi):
    return {",".join(map(str, hw2(w))): int(c) for w, c in sorted(chi.monomial_coefficients().items(),
                                                                   key=lambda wc: hw2(wc[0]))}


out = {"O1": {}, "O2": {}, "O3": {}, "O4": {}, "O5": {}, "divisibility": {}}
P0p, P0m = at(P[0], 1), at(P[0], -1)
assert P0p == -delta_c and P0m == delta_c
for h in range(HMAX + 1):
    for name, chi, sgn in (("O1", at(Z[h], 1), -1), ("O2", at(Z[h], -1), 1),
                           ("O3", at(P[h], 1), -1), ("O4", at(P[h], -1), 1)):
        Y, rem = divide_delta(chi)
        out["divisibility"][f"{name}_h{h}"] = (rem == 0)
        out[name][h] = classes(sgn * Y) if rem == 0 else {"NOT_DIVISIBLE": classes(rem)}
    out["O5"][h] = classes(Z[h].get(2, R(0)))
    print(f"h={h}: O1 classes {len(out['O1'][h])}, O2 {len(out['O2'][h])}, O3 {len(out['O3'][h])}, "
          f"O4 {len(out['O4'][h])}, O5 {len(out['O5'][h])}; divisible "
          f"{[out['divisibility'][f'{n}_h{h}'] for n in ('O1', 'O2', 'O3', 'O4')]}")

# polynomial divisibility of Z_h(t) by P_0(t) (observation only): long division in t from the top
for h in range(HMAX + 1):
    rem = dict(Z[h])
    quo = {}
    top0 = 8
    while rem and max(rem) - top0 >= min(Z[h]) - 0:
        k = max(rem)
        # leading coefficient of P_0 at t^8 is -1
        c = -rem[k]
        quo[k - 8] = c
        rem = add(rem, mul({k - 8: c}, P[0]), -1)
        if len(quo) > 60:
            break
    out["divisibility"][f"Z_{h}(t) by P_0(t)"] = (len(rem) == 0)
    print(f"Z_{h}(t) divisible by P_0(t) as Laurent polynomial: {len(rem) == 0}")

json.dump(out, open(os.path.join(HERE, "results_aabn.json"), "w"), indent=1)
print("wrote results_aabn.json")
