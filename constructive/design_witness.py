"""
Design stage (n <= 5 only): explicit witnesses for the additive-charge no-go.
Only x1 (8v, depth 2), th1 (8s, depth 3/2), th2 (8s, depth 5/2) matter for the argument;
x2, x3, th3 are switched off (charge high enough to be absent by degree 4).
Prints Res(candidate) - R^9 at degrees 3, 4 for (a, b, b') = charges of (x1, th1, th2).
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from chars import S8, V8, DomTable, borel_weil, decompose_dict, exp_log_graded, res_D5_B4
from design_low import load_R9_cap, diff, CAP
R9 = load_R9_cap(); T4 = DomTable("D", 4, 64)
for (a2, b2, bp2) in [(0, 1, 3), (2, 1, 3), (0, 1, 1), (0, 1, 5), (0, -1, 3)]:
    gens = []
    for dep2, c2, st, w in [(4, a2, "B", V8), (3, b2, "F", S8), (5, bp2, "F", S8)]:
        if (dep2 + c2) // 2 <= CAP:
            gens.append(((dep2 + c2) // 2, c2, st, w))
    F = exp_log_graded(T4, gens, CAP)
    levi = [(d, c2, lam, m) for d in range(CAP + 1) for c2, ar in F[d].items()
            for lam, m in decompose_dict(T4, ar).items()]
    so10 = borel_weil(levi, CAP)
    out = [f"d{d}:{sorted(diff(res_D5_B4(so10.get(d, {})), R9[d]).items())}" for d in (2, 3, 4)]
    print(f"charges x1={a2/2} th1={b2/2} th2={bp2/2}: " + "  ".join(out))
