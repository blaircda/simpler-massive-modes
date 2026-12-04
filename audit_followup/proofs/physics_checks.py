"""
Item 6 of the audit follow-up (AUDIT_0312.md sec. 2): exact checks behind PHYSICS.md.
Run with:  bin/sage-run audit_followup/proofs/physics_checks.py

SO(10) -> SO(9) restriction is done by an independent Gelfand-Tsetlin routine (res_gt: lam_1 >= mu_1 >= lam_2 >= ...
>= mu_4 >= |lam_5|, multiplicity one), cross-checked against weight restriction (drop the 5th coordinate).
Coordinates are orthogonal (ambient); B4 Dynkin labels [a1,a2,a3,a4] -> (a1+a2+a3+a4/2, a2+a3+a4/2, a3+a4/2, a4/2).

(P1) 256 = 44+84+128 has no non-negative SO(10) lift (no SO(10) irrep restricts into its support); the virtual
     lift (54-10)+(120-45+10-1)+(144-16) restricts to it.
(P2) Lambda^.(16) of SO(10): number of irreps, multiplicity sum, sigma-invariance; it restricts to (44+84+128)^2.
(P3) Level matching at n = 2: b = (1 + 9 (x) 9) (x) 256^2 has no non-negative rational SO(10) uplift.  The candidate
     set (every D5 irrep all of whose GT components lie in supp b) is built here; the audit's certificate y is
     verified exactly: min(A^T y) >= 0 and b^T y < 0.  Also b' = (9 (x) 9) (x) 256^2 (exact LP, PPL backend if the
     audit's y does not certify it).  Positive control: the unmatched b'' = (1+9)^2 (x) 256^2 is the restriction of
     10 (x) 10 (x) Lambda^.(16), and y gives b''^T y >= 0.
(P4) O(10): every SO(9) spinor-class multiplicity in Res chi is even when chi is sigma-invariant and integral; R^9_3
     contains 16 once (from uplift_structure/data/r9_to40.json), so no integral O(10)-invariant uplift at n = 3.
     A (x) sigma(A) (x) Lambda^.(16) is sigma-invariant and A (x) A (x) Lambda^.(16) is not, for A = A_3 = 54 + 16
     (exact evaluation at a random torus point g and at sigma g).
(P5) III.C (Bars hep-th/9503228 sec. III.3, eqs. (47)-(48): multiplicity p(l') = number of partitions of l'):
     sum_{l'=0}^{n-1} p(l') r^9_{n-l'} = sum_{k=0}^{n-1} (p(k)-p(k-1)) R^9_{n-k} with p(-1) = 0, checked on the
     stored r^9 for n <= 40; p(k) - p(k-1) >= 0 for k <= 500.
"""
import os
import json
import itertools
import random
from fractions import Fraction as Fr
from sage.all import WeylCharacterRing, QQ, MixedIntegerLinearProgram, Partitions, number_of_partitions

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
h = QQ(1) / 2
D5 = WeylCharacterRing("D5")
B4 = WeylCharacterRing("B4")
OK = []


def report(name, ok):
    OK.append(bool(ok))
    print(f"  {name}: {bool(ok)}")


def b4dict(ch):
    return {tuple(QQ(a) for a in w.to_vector()): m for w, m in ch.monomial_coefficients().items()}


def d5dict(ch):
    return {tuple(QQ(a) for a in w.to_vector()): m for w, m in ch.monomial_coefficients().items()}


def res_gt(lam):
    """SO(10) -> SO(9) Gelfand-Tsetlin: list of mu."""
    l = [QQ(a) for a in lam]
    rngs = []
    for i in range(4):
        lo = abs(l[4]) if i == 3 else l[i + 1]
        hi = l[i]
        vals, x = [], lo
        while x <= hi:
            vals.append(x)
            x += 1
        rngs.append(vals)
    return [tuple(mu) for mu in itertools.product(*rngs)]


def res_char(d):
    out = {}
    for lam, c in d.items():
        for mu in res_gt(lam):
            out[mu] = out.get(mu, 0) + c
    return {k: v for k, v in out.items() if v}


def dyn_b4(a):
    a1, a2, a3, a4 = (QQ(x) for x in a)
    return (a1 + a2 + a3 + a4 / 2, a2 + a3 + a4 / 2, a3 + a4 / 2, a4 / 2)


def d5_dominant(lmax):
    """all D5 dominant weights with lam_1 <= lmax (integer and half-integer)."""
    out = []
    for half in (0, 1):
        vals = [QQ(2 * k + half) / 2 for k in range(0, int(2 * lmax) + 2) if QQ(2 * k + half) / 2 <= lmax]
        for l1 in vals:
            for l2 in vals:
                if l2 > l1:
                    continue
                for l3 in vals:
                    if l3 > l2:
                        continue
                    for l4 in vals:
                        if l4 > l3:
                            continue
                        for l5 in set([x for x in vals if x <= l4] + [-x for x in vals if x <= l4]):
                            out.append((l1, l2, l3, l4, l5))
    return out


def lam16_weights():
    return [tuple(QQ(s) / 2 for s in sg) for sg in itertools.product((1, -1), repeat=5) if sg.count(-1) % 2 == 0]


def exterior16():
    ws = lam16_weights()
    acc = {(QQ(0),) * 5: 1}
    for w in ws:
        new = dict(acc)
        for k, m in acc.items():
            kk = tuple(a + b for a, b in zip(k, w))
            new[kk] = new.get(kk, 0) + m
        acc = new
    return acc


B256 = B4(2, 0, 0, 0) + B4(1, 1, 1, 0) + B4(3 * h, h, h, h)


def P1():
    print("(P1) 256 = 44 + 84 + 128 (SO(9)) and SO(10)")
    supp = set(b4dict(B256))
    cands = [lam for lam in d5_dominant(3) if all(mu in supp for mu in res_gt(lam))]
    report(f"no D5 irrep (lam_1 <= 3; GT forces lam_1 <= 2) has all GT components in supp(256): candidates = {cands}",
           cands == [])
    virt = {(2, 0, 0, 0, 0): 1, (1, 0, 0, 0, 0): -1, (1, 1, 1, 0, 0): 1, (1, 1, 0, 0, 0): -1, (0,) * 5: -1,
            (3 * h, h, h, h, h): 1, (h, h, h, h, h): -1}
    virt[(1, 0, 0, 0, 0)] += 1                      # (54-10) + (120-45+10-1) + (144-16): the two 10s cancel
    virt = {tuple(QQ(a) for a in k): v for k, v in virt.items() if v}
    report("Res[54 + 120 + 144 - 45 - 16 - 1] = 44 + 84 + 128 (signed sum of multiplicities 0)",
           res_char(virt) == b4dict(B256) and sum(virt.values()) == 0)


def P2():
    print("(P2) Lambda^.(16)")
    wts = exterior16()
    sp = D5.space()
    L = D5.char_from_weights({sp(list(k)): m for k, m in wts.items()})
    Ld = d5dict(L)
    print(f"    dim {sum(wts.values())}, {len(Ld)} D5 irreps, multiplicity sum {sum(Ld.values())}")
    sig = {k[:4] + (-k[4],): v for k, v in Ld.items()}
    report("sigma-invariant (l5 -> -l5)", sig == Ld)
    resL = res_char(Ld)
    sq = b4dict(B256 * B256)
    report(f"Res Lambda^.(16) = (44+84+128)^2  ({len(sq)} B4 irreps, multiplicity sum {sum(sq.values())})",
           resL == sq)
    # cross-check GT against weight restriction
    bw = {}
    for k, m in wts.items():
        bw[k[:4]] = bw.get(k[:4], 0) + m
    report("GT restriction == weight restriction for Lambda^.(16)",
           b4dict(B4.char_from_weights({B4.space()(list(k)): m for k, m in bw.items()})) == resL)
    return Ld


def lp_feasible(b, cands):
    rows = sorted(b)
    p = MixedIntegerLinearProgram(solver="PPL", maximization=False)
    c = p.new_variable(nonnegative=True)
    for mu in rows:
        p.add_constraint(sum(c[i] for i, lam in enumerate(cands) if mu in res_gt(lam)) == b[mu])
    p.set_objective(None)
    try:
        p.solve()
        return True
    except Exception:
        return False


def P3(Ld):
    print("(P3) level matching at n = 2")
    nine = B4(1, 0, 0, 0)
    tgt = (B4(0, 0, 0, 0) + nine * nine) * B256 * B256
    b = b4dict(tgt)
    dim = sum(m * B4(*mu).degree() for mu, m in b.items())
    print(f"    b = (1 + 9x9) x 256^2: {len(b)} B4 irreps, dim {dim}")
    lmax = max(mu[0] for mu in b)
    supp = set(b)
    cands = [lam for lam in d5_dominant(lmax) if all(mu in supp for mu in res_gt(lam))]
    nmerged = len({lam[:4] + (abs(lam[4]),) for lam in cands})
    print(f"    candidates (all GT components in supp b): {len(cands)} D5 irreps, {nmerged} sigma-classes "
          f"(lam_1 <= {lmax} scanned)")
    y_dyn = {(4, 0, 0, 1): 1, (3, 1, 0, 1): -1, (3, 0, 1, 1): 1, (5, 0, 0, 0): 1, (4, 1, 0, 0): -1,
             (4, 0, 1, 0): 1, (5, 0, 0, 1): -1, (6, 0, 0, 0): -1}
    y = {dyn_b4(k): v for k, v in y_dyn.items()}
    report("certificate support lies in supp b", all(k in supp for k in y))
    ATy = [sum(y.get(mu, 0) for mu in res_gt(lam)) for lam in cands]
    bTy = sum(b[mu] * y.get(mu, 0) for mu in b)
    print(f"    min(A^T y) = {min(ATy)} (attained on {ATy.count(min(ATy))} candidates), b^T y = {bTy}")
    report("Farkas: A^T y >= 0 and b^T y < 0  =>  no rational c >= 0 with A c = b", min(ATy) >= 0 and bTy < 0)
    report("independent exact LP (PPL) on the same candidates: infeasible", not lp_feasible(b, cands))
    # b' = 9x9 x 256^2
    b1 = b4dict(nine * nine * B256 * B256)
    s1 = set(b1)
    c1 = [lam for lam in d5_dominant(max(mu[0] for mu in b1)) if all(mu in s1 for mu in res_gt(lam))]
    bTy1 = sum(b1[mu] * y.get(mu, 0) for mu in b1)
    ATy1 = [sum(y.get(mu, 0) for mu in res_gt(lam)) for lam in c1]
    print(f"    b' = 9x9 x 256^2: {len(b1)} B4 irreps, {len(c1)} candidates; same y: min(A^T y) = {min(ATy1)}, "
          f"b'^T y = {bTy1}")
    report("b' has no non-negative rational uplift (exact LP, PPL)", not lp_feasible(b1, c1))
    # positive control: unmatched (1+9)^2 x 256^2 = Res(10 x 10 x Lambda^.(16))
    b2 = b4dict((B4(0, 0, 0, 0) + nine) ** 2 * B256 * B256)
    L = D5.char_from_weights({D5.space()(list(k)): m for k, m in exterior16().items()})
    up = d5dict(D5(1, 0, 0, 0, 0) * D5(1, 0, 0, 0, 0) * L)
    report("control: Res(10 x 10 x Lambda^.(16)) = (1+9)^2 x 256^2, all multiplicities >= 0",
           res_char(up) == b2 and min(up.values()) > 0)
    bTy2 = sum(b2[mu] * y.get(mu, 0) for mu in b2)
    report(f"control: the certificate does not separate the unmatched target (b''^T y = {bTy2} >= 0)", bTy2 >= 0)


def load_r9(nmax):
    d = json.load(open(os.path.join(ROOT, "uplift_structure", "data", "r9_to40.json")))
    r = {}
    for n in range(1, nmax + 1):
        r[n] = {tuple(QQ(a) / 2 for a in e["ambient2"]): e["mult"] for e in d["levels"][str(n)]["r9_B4"]}
    return r


def P4(Ld):
    print("(P4) O(10)")
    r = load_r9(3)
    R3 = {}
    for n in (1, 2, 3):
        for k, v in r[n].items():
            R3[k] = R3.get(k, 0) + v
    names = {tuple(QQ(a) for a in k): v for k, v in R3.items()}
    exp = {(0, 0, 0, 0): 1, (1, 0, 0, 0): 1, (2, 0, 0, 0): 1, (h, h, h, h): 1}
    exp = {tuple(QQ(a) for a in k): v for k, v in exp.items()}
    report("R^9_3 = 1 + 9 + 44 + 16 (stored r^9)", names == exp)
    spin = [lam for lam in d5_dominant(3) if (2 * lam[4]) % 2 != 0]
    report(f"every spinor-class D5 irrep (lam_1 <= 3, {len(spin)} of them) has lam_5 != 0 and Res V_lam = Res V_sigma(lam)",
           all(lam[4] != 0 and sorted(res_gt(lam)) == sorted(res_gt(lam[:4] + (-lam[4],))) for lam in spin))
    report("hence spinor multiplicities in Res chi are even for integral sigma-invariant chi; 16 has odd "
           "multiplicity 1 in R^9_3: no integral O(10)-invariant uplift at n = 3", exp[(h, h, h, h)] % 2 == 1)
    # A x sigma A x Lambda, at an exact torus point (a_i = z_i^(1/2))
    a = [QQ(2) / 3, QQ(5) / 7, QQ(11) / 13, QQ(3) / 17, QQ(19) / 5]     # generic: no a_i = +-1, so sigma g != g

    def ev(d, pt):
        tot = QQ(0)
        for lam, c in d.items():
            for w, m in D5(*lam).weight_multiplicities().items():
                v = QQ(1)
                for ai, wi in zip(pt, w.to_vector()):
                    v *= ai ** int(2 * wi)
                tot += c * m * v
        return tot

    sg = a[:4] + [1 / a[4]]
    A3 = {(QQ(2), 0, 0, 0, 0): 1, (h, h, h, h, h): 1}
    report("Res A_3 = R^9_3 for A_3 = 54 + 16", res_char(A3) == exp)
    Lam = lambda pt: prod_lam(pt)
    Ag, Asg, Lg, Lsg = ev(A3, a), ev(A3, sg), prod_lam(a), prod_lam(sg)
    report("A_3 x sigma(A_3) x Lambda^.(16) takes the same value at g and sigma g", Ag * Asg * Lg == Asg * Ag * Lsg)
    report("A_3 x A_3 x Lambda^.(16) does not (IIB-like choice is not O(10)-invariant)", Ag * Ag * Lg != Asg * Asg * Lsg)


def prod_lam(pt):
    v = QQ(1)
    for w in lam16_weights():
        t = QQ(1)
        for ai, wi in zip(pt, w):
            t *= ai ** int(2 * wi)
        v *= (1 + t)
    return v


def P5():
    print("(P5) III.C (Bars eqs. (47)-(48), p = partition function)")
    p = lambda k: 0 if k < 0 else number_of_partitions(k)
    report("Bars eq. (48) multiplicities 1,1,2,3,5 = p(0..4)", [p(k) for k in range(5)] == [1, 1, 2, 3, 5])
    report("p(k) - p(k-1) >= 0 for 0 <= k <= 500 (it counts partitions of k with no part 1)",
           all(p(k) - p(k - 1) >= 0 for k in range(501)) and
           all(p(k) - p(k - 1) == sum(1 for P in Partitions(k) if 1 not in P) for k in range(1, 25)))
    r = load_r9(40)
    R = {0: {}}
    for n in range(1, 41):
        R[n] = dict(R[n - 1])
        for k, v in r[n].items():
            R[n][k] = R[n].get(k, 0) + v
    ok = True
    for n in range(1, 41):
        lhs, rhs = {}, {}
        for lp in range(0, n):
            for k, v in r[n - lp].items():
                lhs[k] = lhs.get(k, 0) + p(lp) * v
        for k in range(0, n):
            for w, v in R[n - k].items():
                rhs[w] = rhs.get(w, 0) + (p(k) - p(k - 1)) * v
        ok &= {k: v for k, v in lhs.items() if v} == {k: v for k, v in rhs.items() if v}
    report("sum_{l'} p(l') r^9_{n-l'} == sum_k (p(k)-p(k-1)) R^9_{n-k}, n <= 40", ok)


if __name__ == "__main__":
    P1()
    Ld = P2()
    P3(Ld)
    P4(Ld)
    P5()
    print("RESULT:", "PASS" if all(OK) else "FAIL", f"({sum(OK)}/{len(OK)})")
