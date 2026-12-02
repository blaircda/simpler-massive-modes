"""
Design stage (degree <= 4 only, as allowed before pre-registration): enumerate ADDITIVE charge
assignments for the oscillators that can contribute at q-degree <= 4 (x1,x2,x3: 8_v, depth 2,3,4;
th1,th2,th3: 8_s, depth 3/2,5/2,7/2) and list those whose Levi-Fock sections restrict to R^9_n,
n <= 5.  Charges from a small window; reads data only to n = 5.
Usage: design_charges.py
"""
import itertools, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from chars import S8, V8, DomTable, borel_weil, decompose_dict, exp_log_graded, res_D5_B4
from design_low import load_R9_cap, diff, CAP

R9 = load_R9_cap()
T4 = DomTable("D", 4, 64)
osc = [("x1", "B", V8, 4), ("x2", "B", V8, 6), ("x3", "B", V8, 8),      # doubled depth
       ("t1", "F", S8, 3), ("t2", "F", S8, 5), ("t3", "F", S8, 7)]
win_b = [-4, -2, 0, 2, 4]          # doubled charges for bosons (integers)
win_f = [-3, -1, 1, 3, 5]          # doubled charges for fermions (half-integers)
hits = []
for cs in itertools.product(win_b, win_b, win_b, win_f, win_f, win_f):
    gens = []
    ok = True
    for (name, st, w, dep2), c2 in zip(osc, cs):
        d2 = dep2 + c2
        if d2 <= 0:
            ok = False; break
        if d2 // 2 <= CAP:
            gens.append((d2 // 2, c2, st, w))
    if not ok:
        continue
    F = exp_log_graded(T4, gens, CAP)
    levi = [(d, c2, lam, m) for d in range(CAP + 1) for c2, a in F[d].items()
            for lam, m in decompose_dict(T4, a).items()]
    so10 = borel_weil(levi, CAP)
    if all(not diff(res_D5_B4(so10.get(d, {})), R9[d]) for d in range(CAP + 1)):
        hits.append(cs)
print(f"{len(hits)} admissible assignments (doubled charges x1,x2,x3,t1,t2,t3):")
for h in hits:
    print(" ", h)
