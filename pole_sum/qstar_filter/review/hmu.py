"""Reviewer check (scratch): the (H) condition at the OTHER Levi weights mu = w.lambda (w in W^P, l(w) >= 1).
Tot_mu = Hom_Levi(L_mu, C(n, hatS)) has d_CE-cohomology [lambda]hatS at l = l(w) only (Kostant), so
H(Tot_mu) = H(V_lambda, d_R) placed at T = d0 - l(w).  Same transfer argument as qstar_filter NOTE 2.3,
same edge rule (+ k' <= k).  Tables from ../torus_z1/levi_t.py code with Levi targets mu."""
import itertools, os, sys, time, pickle
import numpy as np
from collections import defaultdict
TZ = "/home/chris/Programming/Projects/simpler-massive-modes/pole_sum/torus_z1"
QF = "/home/chris/Programming/Projects/simpler-massive-modes/pole_sum/qstar_filter"
P = int(sys.argv[1]); OUT = sys.argv[2]
sys.path.insert(0, TZ); sys.path.insert(0, QF)
import levi_t
RHO8 = np.array([6, 4, 2, 0])
CLASSES = [("A+", (1, 1, 1, 1), 3, 0), ("A-", (1, 1, 1, -1), 3, 0), ("B", (0, 0, 0, 0), 4, 0),
           ("C", (2, 0, 0, 0), 4, 0), ("D+", (1, 1, 1, 1), 5, 0), ("D-", (1, 1, 1, -1), 5, 0),
           ("E+", (3, 1, 1, 1), 1, 1), ("E-", (3, 1, 1, -1), 1, 1)]

def levi_images(lam):
    v = np.array(lam) + RHO8
    out = {}
    for perm in itertools.permutations(range(4)):
        for sg in itertools.product((1, -1), repeat=4):
            if sg.count(-1) % 2:
                continue
            g = np.array([sg[i] * v[perm[i]] for i in range(4)])
            if not (g[1] > g[2] > abs(g[3])):
                continue
            ell = int((g[0] < g[1:]).sum() + (g[0] < -g[1:]).sum())
            out[tuple(int(x) for x in g - RHO8)] = ell
    return out

targets, meta = [], []
for lab, lam, j2, d0 in CLASSES:
    for mu, ell in sorted(levi_images(lam).items(), key=lambda t: t[1]):
        if ell == 0:
            assert mu == lam
        if ell in (0, 1, 2):
            if mu not in targets:
                targets.append(mu)
            meta.append((lab, lam, j2, d0, mu, ell))
print("targets:", [(m[0], m[4], m[5]) for m in meta], flush=True)
fn = os.path.join(OUT, f"levi_mu_P{P}.pkl")
if os.path.exists(fn):
    tab = pickle.load(open(fn, "rb"))
else:
    t0 = time.time(); tab = levi_t.build(P, targets, check=False, log=lambda s: None)
    pickle.dump(tab, open(fn, "wb")); print(f"built [{time.time()-t0:.0f}s]", flush=True)

sys.argv = [sys.argv[0], str(P), "none", "none"]
import filt_conc as fc
def edge(a, b):
    return fc.edge_H(a, b) and b[1] <= a[1] + 1
QSTAR = (1, 0, -1)
for c in (4, 6, 1000, 2, 0):
    tot = fails = 0; fl = []; byl = {}
    for lab, lam, j2, d0, mu, ell in meta:
        for p2 in range(P + 1):
            nodes = defaultdict(int)
            for k, r in tab.items():
                D2 = p2 - (k - 1) * j2
                if D2 < 0 or D2 > P or mu not in r:
                    continue
                CC = r[mu]
                for l, nh, nb, n2 in zip(*np.nonzero(CC[:, D2])):
                    Q = nh - n2 + c * (k - 1)
                    nodes[(k - 1 - int(l), int(l), int(Q))] += int(CC[l, D2, nh, nb, n2])
            nodes = {kk: v for kk, v in nodes.items() if v}
            if not nodes:
                continue
            tot += 1
            ok, why = fc.feasible(nodes, d0 - ell, None, edge_ok=edge)
            if not ok:
                fails += 1; byl[ell] = byl.get(ell, 0) + 1; fl.append((lab, ell, p2, fc.fmt_e1(nodes) if len(fl) < 3 else ""))
    print(f"c={c}: (H_mu) {fails}/{tot} conditions fail; by l(w): {byl}")
    for f in fl[:3]:
        print("   ", f)
    # ungraded sanity: Q forgotten
    if c == 4:
        bad = 0
        for lab, lam, j2, d0, mu, ell in meta:
            for p2 in range(P + 1):
                x = defaultdict(int)
                for k, r in tab.items():
                    D2 = p2 - (k - 1) * j2
                    if 0 <= D2 <= P and mu in r:
                        CC = r[mu]
                        for l in range(7):
                            x[(k - 1 - l, 0)] += int(CC[l, D2].sum())
                x = {kk: v for kk, v in x.items() if v}
                if x and not fc.feasible(x, d0 - ell, None, edge_ok=lambda a, b: True)[0]:
                    bad += 1
        print(f"   ungraded sanity (Q forgotten): {bad} fail")
