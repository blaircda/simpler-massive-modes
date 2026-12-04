"""
Post hoc diagnostics (NOT pre-registered; run after filt_conc.py main/controls).
(a) proxy (P): failure reasons per window, and the proxy restricted to conditions with no negative m-piece;
(b) (H) for Q* as a function of the offset slope c (b_k = c(k-1)), c in [-4, 16], and the c -> infinity limit
    (only intra-sector edges constrained);
(c) (H) with Q forgotten (honest E_1, all adjacent-T pairings allowed): the vacuous baseline;
(d) the single-state inequalities behind the slope threshold.
Usage: posthoc.py P TABLEDIR
"""
import os
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
TAB = sys.argv[2]
sys.argv = [sys.argv[0], sys.argv[1], TAB, "none"]
import filt_conc as fc  # noqa: E402

D = fc.load()
print("(a) proxy (P), Q*, b_k = 4(k-1)")
conds = fc.cl.conditions(D, fc.cl.PRIMARY, fc.QSTAR)
clean = [cd for cd in conds if min(fc.nodes_of(cd, fc.GKM).values()) >= 0]
for w, S in fc.WINDOWS.items():
    _, fails = fc.table(D, fc.QSTAR, fc.GKM, S)
    bad = [(cd["p2"], cd["lab"]) for cd in clean if not fc.feasible(fc.nodes_of(cd, fc.GKM), cd["d0"], S)[0]]
    print(f"   {w}: {len(fails)} fail {dict(Counter(r for *_, r in fails))}; "
          f"on the {len(clean)} conditions without a negative piece: {len(bad)} fail {bad[:6]}")

print("\n(b) (H) for Q*, b_k = c(k-1)")
for c in range(-4, 17):
    _, f = fc.table_H(D, fc.QSTAR, lambda k, c=c: c * (k - 1))
    print(f"   c={c:3d}: {len(f):3d}/109 fail" + (f"; first {f[0]}" if f else ""))
BIG = 1000
_, f = fc.table_H(D, fc.QSTAR, lambda k: BIG * (k - 1))
print(f"   c=1000 (c -> infinity limit, parity even): {len(f)}/109 fail")
_, f = fc.table_H(D, fc.QSTAR, lambda k: (BIG + 1) * (k - 1))
print(f"   c=1001 (c -> infinity, parity odd): {len(f)}/109 fail")

print("\n(c) honest E_1 with Q forgotten (all adjacent-T pairings allowed)")
conds = fc.cl.conditions(D, fc.cl.PRIMARY, fc.QSTAR, e1=True)
nf = sum(not fc.feasible(fc.e1_nodes(cd, fc.GKM), cd["d0"], None, edge_ok=lambda a, b: True)[0] for cd in conds)
print(f"   {nf}/{len(conds)} fail")
print("   charges of the family passing (H) in the c -> infinity limit (even / odd parity):")
for par in (0, 1):
    ok = [ch for ch in fc.cl.charge_vectors()
          if not fc.table_H(D, ch, lambda k: (BIG + par) * (k - 1), stop_first=True)[1]]
    print(f"     parity {par}: {len(ok)}/49 {ok}")

print("\n(d) single-state inequalities for Q* with free offsets (Q_source - Q_target in 2Z_{>=0}):")
print("   A+ p=7: (1+4.. ) deg1 Q*=-3+b_2 >= deg0 Q*=1  ->  b_2 >= 4;  C p=8: -4+b_2 >= 0 -> b_2 >= 4;")
print("   A- p=9: -1+b_2 >= 1 -> b_2 >= 2;  A+ p=11: -3+b_2 >= 1 -> b_2 >= 4.  GKM b_2 = 4 saturates A+ p=7, C p=8, A+ p=11.")
