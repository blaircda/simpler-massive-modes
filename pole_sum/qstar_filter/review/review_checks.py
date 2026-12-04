"""Reviewer checks (scratch). (1) (H) with the missing sector constraint k' <= k (l' <= l+1);
(2) E_1 nodes at the hand-check witnesses; (3) honest HOMOGENEOUS test per torus_z1 charge (h,beta,a2):
d' edges need Q'-Q = 2*a2*b, b >= max(0, l'-l), l' <= l+1 (a2 = 0: Q' = Q), offsets b_k = c(k-1)."""
import sys, os
QF = "/home/chris/Programming/Projects/simpler-massive-modes/pole_sum/qstar_filter"
sys.path.insert(0, QF)
TAB = sys.argv[1]
sys.argv = [sys.argv[0], "30", TAB, "none"]
import filt_conc as fc
from collections import defaultdict
D = fc.load()
cl = fc.cl

def edge_H_strict(a, b):
    return fc.edge_H(a, b) and b[1] <= a[1] + 1

def bogus_used(nodes, d0):
    ok, wit = fc.feasible(nodes, d0, None, want_witness=True, edge_ok=fc.edge_H)
    return ok, ([] if not ok else [e for e in wit if e[1][1] > e[0][1] + 1])

print("(1) (H) with k' <= k")
for name, offs in [("GKM c=4", fc.GKM), ("c=6", lambda k: 6*(k-1)), ("c=1000", lambda k: 1000*(k-1))]:
    _, f = fc.table_H(D, fc.QSTAR, offs, edge=edge_H_strict)
    _, f0 = fc.table_H(D, fc.QSTAR, offs)
    print(f"  {name}: strict {len(f)}/109 fail, as-run {len(f0)}/109 fail")
for name, sign in [("reversed", -1)]:
    _, f = fc.table_H(D, fc.QSTAR, fc.GKM, edge=edge_H_strict, sign=sign)
    print(f"  {name} strict: {len(f)}/109")
_, f = fc.table_H(D, fc.QSTAR, fc.GKM, classes=cl.SINGULAR, edge=edge_H_strict)
print(f"  singular strict: {len(f)}/59")
conds = cl.conditions(D, cl.PRIMARY, fc.QSTAR, e1=True)
nb = 0
for cd in conds:
    ok, b = bogus_used(fc.e1_nodes(cd, fc.GKM), cd["d0"])
    nb += bool(b)
print(f"  as-run witnesses using an l'>=l+2 (sector-raising) edge: {nb}/109")
by = defaultdict(list)
for c in range(-4, 17):
    _, f = fc.table_H(D, fc.QSTAR, lambda k, c=c: c*(k-1), edge=edge_H_strict)
    by[len(f)].append(c)
print("  strict, fails -> c values:", dict(by))

print("\n(2) E_1 nodes (T,l,Q) at witnesses, Q*, GKM")
for lab, p2 in [("A+", 7), ("A-", 9), ("C", 8), ("A+", 11), ("E+", 9), ("E-", 9), ("A-", 13)]:
    cd = next(cd for cd in conds if cd["lab"] == lab and cd["p2"] == p2)
    nd = fc.e1_nodes(cd, fc.GKM)
    ok, wit = fc.feasible(nd, cd["d0"], None, want_witness=True, edge_ok=edge_H_strict)
    print(f"  {lab} p={p2} d0={cd['d0']}: {fc.fmt_e1(nd)}  pass={ok} pairing={wit}")
    pc = cl.conditions(D, cl.PRIMARY, fc.QSTAR)
    cdm = next(c for c in pc if c["lab"] == lab and c["p2"] == p2)
    print(f"      K8 proxy nodes: {fc.fmt_nodes(fc.nodes_of(cdm, fc.GKM))}")

print("\n(3) honest homogeneous test, torus_z1 family, b_k = c(k-1), c in [-16,16]")
def mk_edge(a2):
    def e(a, b):
        if b[1] > a[1] + 1:
            return False
        dq = b[2] - a[2]
        lo = max(0, b[1] - a[1])
        if a2 == 0:
            return dq == 0
        if dq % (2*a2):
            return False
        return dq // (2*a2) >= lo
    return e
res = {}
for ch in cl.charge_vectors():
    e = mk_edge(ch[2])
    cs = []
    for c in range(-16, 17):
        _, f = fc.table_H(D, ch, lambda k, c=c: c*(k-1), edge=e, stop_first=True)
        if not f:
            cs.append(c)
    res[ch] = cs
surv = {ch: cs for ch, cs in res.items() if cs}
print(f"  charges with some linear offset passing all 109: {len(surv)}/49")
for ch, cs in surv.items():
    print(f"    {ch}: c in {cs}")
print("  a2=0 survivors:", [ch for ch in surv if ch[2] == 0])
