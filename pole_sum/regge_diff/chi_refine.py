"""
Euler-characteristic-level version of the kill test (diagnostic; weaker than conc_test.py, no complex needed).
For a grading b, the Q-piece Euler characteristic of R(lambda, j) is
    chi_Q = sum_k (-1)^(k-1) [t^(Q - b_k)] q^((k-1) j) hatS_k(lambda; t).
(i)  t-refined Theorem Z: at singular weights (j = l2), chi_Q = 0 for every Q?          (exists b?)
(ii) t-refined sign rule: (-1)^d0 chi_Q >= 0 for every Q at the primary classes?        (exists b?)
Same tables, classes and search as conc_test.py, with conc() replaced by the chi-only criterion.
Usage: chi_refine.py [P=30] [R=30]
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import conc_test as C  # noqa: E402


def chi_only(x, d0):
    chi = sum((-1) ** M * v for M, v in x.items())
    if d0 is None:
        return None if chi == 0 else ("chi", 0, -abs(chi))
    s = (-1) ** d0 * chi
    return None if s >= 0 else ("chi", d0, s)


C.conc = chi_only
for conv in ("plus", "hole"):
    S = C.load(conv)
    print(f"== convention {conv} ==")
    for label, classes in (("(i) singular weights, chi_Q = 0", C.SINGULAR), ("(ii) primary, signed chi_Q >= 0", C.PRIMARY)):
        conds = C.conditions(S, classes)
        n, surv, _ = C.search(conds, 0)
        best, _ = C.pstar(conds, 0)
        per = []
        for lab, *_ in classes:
            sub = [cd for cd in conds if cd["lab"] == lab]
            if not sub:
                per.append(f"{lab}:vacuous")
                continue
            m, _, _ = C.search(sub, 0)
            per.append(f"{lab}:{'S' if m else C.pstar(sub, 0)[0]}")
        print(f"  {label}: universal survivors {n}, p*={best}; per class p* (S = survives): {' '.join(per)}")
