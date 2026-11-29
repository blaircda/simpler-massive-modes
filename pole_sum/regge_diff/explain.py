"""
Diagnostics for conc_test.py (same inputs).
(1) Fermion parity is fixed by the D4 conjugacy class: for every (k, D2, f, class) entry of the tables, check
    f mod 2 == parity(class), parity(lambda) = a + b mod 2 where lambda = a*s + b*c in Z2 x Z2 (v = s + c).
    If so, the parity family (a) is equivalent to the ungraded test: only eps = +1 can survive and it survives
    iff the ungraded test passes.
(2) The t-graded Regge terms of every primary class at its lowest grades: sector k -> {F: mult}.
(3) Per class (integer gradings, both conventions): the surviving gradings at the cutoff p* and how each of
    them dies at the next grade (piece, degree, deficit).
Usage: explain.py [P=30] [R=30]
"""
import itertools
import os
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import conc_test as C  # noqa: E402


def d4_parity(c):
    """fermion parity forced by the conjugacy class of a doubled D4 weight c."""
    if c[0] % 2 == 0:                       # integral: class 0 or v
        return 0                            # 0 = 0*s+0*c, v = s+c: a+b even either way
    # spinor-type: s if even number of negative... use sum of halves: (sum c_i/2) mod 2 decides s vs c
    return 1                                # s = 1*s, c = 1*c: a+b odd


def survivors(conds, mod, cap=50):
    """all surviving gradings (up to cap) on conds."""
    sectors = sorted({k for cd in conds for k in cd["terms"]} | {1})
    by_k = defaultdict(list)
    for cd in conds:
        by_k[cd["kmax"]].append(cd)
    out = []
    b = {1: 0}
    if any(C.check(cd, b, mod) for cd in by_k[1]):
        return out, sectors

    def rec(i):
        if len(out) >= cap:
            return
        if i == len(sectors):
            out.append(dict(b))
            return
        k, prev = sectors[i], sectors[i - 1]
        for D in range(-C.R, C.R + 1):
            b[k] = b[prev] + D
            if all(C.check(cd, b, mod) is None for cd in by_k[k]):
                rec(i + 1)
        del b[k]
    rec(1)
    return out, sectors


def main():
    tabs = {conv: C.load(conv) for conv in ("plus", "hole")}
    # (1)
    n = bad = 0
    for conv, S in tabs.items():
        for k in S:
            for D2, g in S[k].items():
                for c, fv in g.items():
                    for f in fv:
                        n += 1
                        bad += (f % 2 != d4_parity(c))
    print(f"(1) f mod 2 == parity forced by the D4 conjugacy class: {n - bad}/{n} table entries")

    # (2)
    print("\n(2) t-graded Regge terms (plus convention), lowest grades: p2: {degree k-1: {F: mult}}")
    conds = C.conditions(tabs["plus"], C.PRIMARY)
    for lab, *_ in C.PRIMARY:
        rows = [cd for cd in conds if cd["lab"] == lab][:5]
        for cd in rows:
            print(f"  {lab} p2={cd['p2']}: " +
                  "  ".join(f"[{k - 1}] {dict(sorted(fv.items()))}" for k, fv in sorted(cd["terms"].items())))
    print("\n    same, hole convention, classes A+ and E+:")
    hconds = C.conditions(tabs["hole"], C.PRIMARY)
    for lab in ("A+", "E+"):
        for cd in [cd for cd in hconds if cd["lab"] == lab][:5]:
            print(f"  {lab} p2={cd['p2']}: " +
                  "  ".join(f"[{k - 1}] {dict(sorted(fv.items()))}" for k, fv in sorted(cd["terms"].items())))

    # (3)
    print("\n(3) per-class integer gradings: survivors at p* and their deaths at the next grade")
    for conv in ("plus", "hole"):
        cs = C.conditions(tabs[conv], C.PRIMARY)
        for lab, *_ in C.PRIMARY:
            sub = [cd for cd in cs if cd["lab"] == lab]
            if not sub:
                print(f"  [{conv}] {lab}: no nonzero term at p2 <= {C.P} (vacuous)")
                continue
            best, _ = C.pstar(sub, 0)
            if best == C.P:
                print(f"  [{conv}] {lab}: survives to P")
                continue
            surv, sectors = survivors([cd for cd in sub if cd["p2"] <= best], 0)
            nxt = min(cd["p2"] for cd in sub if cd["p2"] > best)
            print(f"  [{conv}] {lab}: p* = {best}, {len(surv)} survivor(s) on sectors {sectors}; next grade {nxt}:")
            nsub = [cd for cd in sub if cd["p2"] <= nxt]
            for b in surv[:6]:
                new = sorted({k for cd in nsub for k in cd["terms"]} - set(b))
                best_ext = None                  # extension over new sectors with the mildest failure
                for Ds in itertools.product(range(-C.R, C.R + 1), repeat=len(new)):
                    bb = dict(b)
                    for k, D in zip(new, Ds):
                        prev = max(x for x in bb if x < k)
                        bb[k] = bb[prev] + D
                    cd, w = C.first_death(nsub, bb, 0)
                    score = 1 if cd is None else w[1][2]
                    if best_ext is None or score > best_ext[0]:
                        best_ext = (score, bb, cd, w)
                _, bb, cd, w = best_ext
                print(f"      b={b} (best extension {dict((k, bb[k]) for k in new)}): {C.fmt_death(cd, w)}")


if __name__ == "__main__":
    main()
