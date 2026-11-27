"""
Executed check of Proposition 2 and Lemma 3 / Corollary 4 of PROOF_POS.md (residue expansion of the heads
and the sign of its terms), plus the obstruction records of PROOF_POS.md sec. 4 item 1.
Reads no data except, in the separate verification step (1), the scan's own S_k cache (built from the
formula, no r^9).

First, for every (m, k) with s = m - 2k >= 0 and t^(m l) shift within range, b(m, k) (residue.py, Lemma 7.0
closed form) is built once and reduced to its SO(6) multiplicities [chi_nu] pi b(m,k) for every dominant nu
with nu_1 <= cmax - 8 (doubled), both projections (memory-light table).
(1) For several classes (l, nu) and delta = N - l in {0,1,2}:  E_n(N; lam) from the S_k cache equals
    [t^(2n-2N)] sum_m t^(2 m l) [chi_nu] pi U_m^(delta)   (merged l5 = sum over nu_3 = +-).
(2) Lemma 3: every table entry (-1)^s [chi_nu] pi b(m,k) is >= 0 at every grade.
(3) Corollary 4 and obstructions (spinor class, delta = 0): (-1)^m U_m >= 0; the pairing (m, m+1) fails;
    the s-grouped terms P_s are not decreasing in s.
Usage: residue_check.py G [cmax]
"""
import itertools, sys, time
import numpy as np
import residue, so6ser as S
import explore_load as L, sk_region

G = int(sys.argv[1]) if len(sys.argv) > 1 else 24
cmax = int(sys.argv[2]) if len(sys.argv) > 2 else 14
t0 = time.time()
Rz = residue.Residues(G, cmax=cmax)
DOMS = [nu for nu in itertools.product(range(0, cmax - 7), range(0, cmax - 7), range(-(cmax - 8), cmax - 7))
        if nu[0] >= nu[1] >= abs(nu[2]) and nu[0] % 2 == nu[1] % 2 == nu[2] % 2]
TAB = {}
for m in range(2, G + 1):
    for k in range(1, m // 2 + 1):
        F = Rz.b(m, k, cache=False)
        if not F.any():
            continue
        for proj, P in (("spinor", S.spinor_part(Rz.ring, F)), ("tensor", S.tensor_part(Rz.ring, F))):
            for nu in DOMS:
                if (nu[0] % 2 == 1) != (proj == "spinor"):
                    continue
                TAB[(m, k, proj, nu)] = np.array([int(x) for x in S.irr_mult(Rz.ring, P, nu)], dtype=object)
print(f"table: {len({(a, b) for a, b, _, _ in TAB})} non-zero b(m,k), m <= {G}, {len(DOMS)} weights nu "
      f"[{time.time() - t0:.0f}s]", flush=True)
_, Sk = L.load(40)
M = sk_region.merged(Sk)
ZERO = np.zeros(G + 1, dtype=object)


def tshift(c, d):
    out = ZERO.copy()
    if d <= G:
        out[d:] = c[:G + 1 - d]
    return out


def Uirr(m, delta, proj, nus):
    tot = ZERO.copy()
    for k in range(1, m // 2 + 1):
        kk = m + 1 - k
        poly = {}
        for kq, sg in ((k, 1), (kk, -1)):
            for d, c in ((2 * (kq - 1) * (delta + 1), 1), (2 * (kq - 1) * delta, -1)):
                poly[d] = poly.get(d, 0) + sg * c
        for nu in nus:
            c = TAB.get((m, k, proj, nu))
            if c is None:
                continue
            for d, a in poly.items():
                if a:
                    tot = tot + a * tshift(c, d)
    return tot


def nus_of(key):
    a, b, c = key[1], key[2], key[3]
    return [(a, b, c)] if c == 0 else [(a, b, c), (a, b, -c)]


CLASSES = [(1, 1, 1, 1), (2, 0, 0, 0), (2, 2, 0, 0), (2, 2, 2, 2), (3, 1, 1, 1), (3, 3, 1, 1), (4, 0, 0, 0),
           (4, 2, 2, 0), (5, 1, 1, 1)]
print("(1) residue expansion vs pole sum (doubled keys (2l2,2l3,2l4,2|l5|))")
ok1 = True
for key in CLASSES:
    l2 = key[0]
    proj = "spinor" if l2 % 2 else "tensor"
    for delta in (0, 1, 2):
        twoN = l2 + 2 * delta
        tot = ZERO.copy()
        for m in range(2, G + 1):
            if m * l2 > G:
                break
            tot = tot + tshift(Uirr(m, delta, proj, nus_of(key)), m * l2)
        cmp = []
        for n in range(1, 41):
            D2 = 2 * n - twoN
            if D2 < 0 or D2 > G:
                continue
            e = sum((-1) ** k * M[k].get(2 * n - k * twoN, {}).get(key, 0) for k in M)
            cmp.append((n, e, int(tot[D2])))
        good = all(a == b for _, a, b in cmp)
        ok1 &= good
        print(f"  class {key} N={twoN}/2 delta={delta}: {len(cmp)} levels, {'equal' if good else 'MISMATCH'}; "
              f"E_n = {[a for _, a, _ in cmp]}", flush=True)

print(f"(2) Lemma 3: (-1)^s [chi_nu] pi b(m,k) >= 0, nu_1 <= {cmax - 8} (doubled), both projections")
negs = [(key, list(v)) for key, v in TAB.items() if any(x * (-1) ** (key[0] - 2 * key[1]) < 0 for x in v)]
print(f"  {len(TAB)} table entries: {len(negs)} with a negative coefficient {negs[:3]}", flush=True)

print("(3) Corollary 4 and obstructions, spinor class (1/2;1/2,1/2,1/2,+-1/2), delta = 0")
nus = nus_of((1, 1, 1, 1))
terms = {m: tshift(Uirr(m, 0, "spinor", nus), m) for m in range(2, G + 1)}
alt = all(all(x * (-1) ** m >= 0 for x in v) for m, v in terms.items())
print(f"  (-1)^m t^m U_m >= 0 for every m <= {G}: {alt}")
for m in (2, 3, 4, 5):
    print(f"  t^m U_{m}: {list(terms[m])}")
fails = []
for m in range(2, G, 2):
    d = terms[m] + terms[m + 1]
    bad = [i for i, x in enumerate(d) if x < 0]
    if bad:
        fails.append((m, bad[0], int(d[bad[0]])))
print(f"  pairing (m, m+1), m even: first negative (m, doubled grade, value): {fails[:6]}")
P = {}
for s in range(0, G + 1):
    acc = ZERO.copy()
    for k in range(1, G + 1):
        m = 2 * k + s
        sh = m + 2 * (k - 1)
        if sh > G:
            break
        for nu in nus:
            c = TAB.get((m, k, "spinor", nu))
            if c is not None:
                acc = acc + (-1) ** s * tshift(c, sh)
    if acc.any():
        P[s] = acc
mono = [(s, i, int(P[s + 1][i]), int(P[s][i])) for s in P if s + 1 in P
        for i in range(G + 1) if P[s + 1][i] > P[s][i]]
print(f"  P_(s+1) <= P_s fails at {len(mono)} (s, doubled grade) entries, first: {mono[:4]}")
recon = sum((-1) ** s * (P[s] - tshift(P[s], 2 * (s + 1))) for s in P)
print(f"  G_0 = sum_s (-1)^s (1 - q^(s+1)) P_s: {list(recon)}")
print(f"RESULT: (1) {'PASS' if ok1 else 'FAIL'}; (2) {'PASS' if not negs else 'FAIL'}; (3) alternation {alt} "
      f"[{time.time() - t0:.0f}s]")
