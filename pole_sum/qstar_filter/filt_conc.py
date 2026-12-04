"""
Q*_sh-filtered concentration test for the Regge complexes R(lambda, j)  (pre-registered in STATUS.md).

Setting (as ../torus_z1, NOTE.md sec. 4): at a class lambda = (c, 2j) and doubled grade p the complex has
term hatS_k in homological degree M = k-1, refined by (n_h, N_B, N2); m_k(lambda; n_h, N_B, N2) are the
K_8-projected multiplicities of ../torus_z1/levi_t.py (a negative entry is a failure, as in torus_z1).
Filtration label  Q = Q*_sh = n_h - N2 + b_k,  b_k = 4(k-1)  (the GKM offsets of torus_z1 sec. 3).
The differential d : degree M -> degree M-1 (sector k -> k-1, the Regge direction hatS_{k-1} <- hatS_k)
is allowed blocks (M,Q) -> (M-1,Q') only for Q - Q' in S:
        w = 0   : S = {0}               (homogeneous; must reproduce torus_z1's 85/109)
        w = 1   : S = {0, 2}            (primary)
        w = 2   : S = {0, 2, 4}         (secondary)
        w = inf : S = {0, 2, 4, ...}    (any filtered d, diagnostic)
Criterion (NOTE.md sec. 2, necessary AND sufficient for a d with that block support and all cohomology in
the Bott degree d0, or exact at a singular weight): there is a nonnegative integer pairing t between
(M,Q) and (M-1,Q') with Q - Q' in S such that every node (M,Q) with M != d0 is used exactly m(M,Q) times
and every node at d0 at most m(d0,Q) times.  Solved as a 0/1-free integer program (scipy milp; the
constraint matrix is a bipartite incidence matrix, so the LP relaxation is already integral).

Input: levi_P{P}.pkl written by build_tables.py (regenerated from ../torus_z1/levi_t.py code).
Usage: filt_conc.py P TABLEDIR [mode]     mode in {calib, main, controls, all}
"""
import itertools
import os
import pickle
import sys
import time
from collections import defaultdict

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "torus_z1"))
P = int(sys.argv[1]) if len(sys.argv) > 1 else 30
TABDIR = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "results")
MODE = sys.argv[3] if len(sys.argv) > 3 else "all"
sys.argv = [sys.argv[0], str(P), "30"]          # conc_levi reads P, R from argv at import
import conc_levi as cl  # noqa: E402  (code only: Data, conditions, check, class lists)

QSTAR = (1, 0, -1)
GKM = lambda k: 4 * (k - 1)                     # noqa: E731
WINDOWS = {"w=0": (0,), "w=1": (0, 2), "w=2": (0, 2, 4), "w=inf": None}


def load():
    with open(os.path.join(TABDIR, f"levi_P{P}.pkl"), "rb") as fh:
        raw = pickle.load(fh)
    assert raw["P"] == P
    return cl.Data(raw["C"])


def nodes_of(cond, offs):
    """{(M, Q): m} for a condition dict of cl.conditions (non-e1)."""
    out = defaultdict(int)
    for k, pc in cond["terms"].items():
        for Q, v in pc.items():
            out[(k - 1, Q + offs(k))] += v
    return {key: v for key, v in out.items() if v}


def allowed(s, S):
    if S is None:
        return s >= 0 and s % 2 == 0
    return s in S


def feasible(nodes, d0, S, want_witness=False, edge_ok=None):
    """Pairing criterion.  nodes {(deg, ...): n}; an edge joins a (deg M) to b (deg M-1) iff edge_ok(a, b)
    (default: proxy rule a[1] - b[1] in S).  Returns (ok, witness or reason)."""
    if edge_ok is None:
        edge_ok = lambda a, b: allowed(a[1] - b[1], S)  # noqa: E731
    neg = [kv for kv in nodes.items() if kv[1] < 0]
    if neg:
        return False, ("negative piece", neg)
    keys = sorted(nodes)
    idx = {v: i for i, v in enumerate(keys)}
    edges = [(a, b) for a in keys for b in keys if b[0] == a[0] - 1 and edge_ok(a, b)]
    n = len(keys)
    lo = np.array([0 if (d0 is not None and key[0] == d0) else nodes[key] for key in keys], float)
    hi = np.array([nodes[key] for key in keys], float)
    if not edges:
        ok = bool(np.all(lo == 0))
        return ok, ({} if ok else ("unpaired, no edges", [key for key in keys if lo[idx[key]] > 0]))
    A = np.zeros((n, len(edges)))
    for e, (a, b) in enumerate(edges):
        A[idx[a], e] = 1
        A[idx[b], e] = 1
    res = milp(c=np.zeros(len(edges)), constraints=LinearConstraint(A, lo, hi),
               integrality=np.ones(len(edges)), bounds=Bounds(0, hi.max()))
    if res.status == 0:
        if not want_witness:
            return True, None
        return True, {edges[e]: int(round(x)) for e, x in enumerate(res.x) if round(x)}
    if res.status == 2:
        return False, ("infeasible", None)
    raise RuntimeError(res)


def table(D, ch, offs, S, classes=cl.PRIMARY):
    conds = cl.conditions(D, classes, ch)
    fails = []
    for cd in conds:
        ok, why = feasible(nodes_of(cd, offs), cd["d0"], S)
        if not ok:
            fails.append((cd["p2"], cd["lab"], why[0]))
    return conds, sorted(fails)


def fmt_nodes(nodes):
    return "{" + ", ".join(f"(M={M},Q={Q}):{v}" for (M, Q), v in sorted(nodes.items())) + "}"


def calibrate(D):
    print("== (1) calibration ==")
    conds = cl.conditions(D, cl.PRIMARY, QSTAR)
    b = {k: GKM(k) for k in D.C}
    old = sorted((cd["p2"], cd["lab"]) for cd in conds if cl.check(cd, b, "rank"))
    print(f"torus_z1 homogeneous check (conc_levi.check, rank): {len(old)}/{len(conds)} primary conditions fail")
    _, f0 = table(D, QSTAR, GKM, WINDOWS["w=0"])
    new = sorted((p, lab) for p, lab, _ in f0)
    print(f"pairing criterion with w=0 (S={{0}}): {len(new)}/{len(conds)} fail; agrees condition-by-condition "
          f"with conc_levi: {new == old}")
    # ungraded: all Q merged (one label), any degree-adjacent pairing
    ung = [cd for cd in conds if not feasible(_merge(nodes_of(cd, GKM)), cd["d0"], (0,))[0]]
    print(f"ungraded (Q forgotten): {len(ung)}/{len(conds)} fail (Bott rule, expect 0)")
    print("\nwitness states, Q*_sh = n_h - N2 + 4(k-1); Delta along d (degree 1 -> degree 0):")
    wit = [("A+", 7), ("C", 8), ("A-", 9), ("A+", 11), ("E+", 9), ("E-", 9)]
    for lab, p2 in wit:
        c, j2, d0 = next((c, j2, d0) for l2, c, j2, d0 in cl.PRIMARY if l2 == lab)
        rows = []
        for k in sorted(D.C):
            D2 = p2 - (k - 1) * j2
            if D2 < 0 or D2 > P or c not in D.m[k]:
                continue
            mm = D.m[k][c]
            for nh, nb, n2 in zip(*np.nonzero(mm[D2])):
                rows.append((k - 1, (int(nh), int(nb), int(n2)), int(mm[D2, nh, nb, n2]), int(nh - n2 + GKM(k))))
        print(f"  {lab} p={p2} (d0={d0}): " + "; ".join(f"deg {M} (n_h,N_B,N2)={t} m={m} Qsh={q}"
                                                         for M, t, m, q in rows))
        degs = defaultdict(list)
        for M, t, m, q in rows:
            degs[M].append(q)
        deltas = sorted({qt - qs for M in degs if M - 1 in degs for qs in degs[M] for qt in degs[M - 1]})
        print(f"      Delta Q*_sh (target - source) over adjacent-degree pairs: {deltas}")
    print()


def _merge(nodes):
    out = defaultdict(int)
    for (M, Q), v in nodes.items():
        out[M] += v
    return {(M, 0): v for M, v in out.items()}


def main_test(D):
    print("== (3) pre-registered test: Q*_sh filtration, b_k = 4(k-1), classes", [c[0] for c in cl.PRIMARY],
          f"p <= {P} ==")
    res = {}
    for wname, S in WINDOWS.items():
        conds, fails = table(D, QSTAR, GKM, S)
        res[wname] = fails
        first = fails[0] if fails else None
        print(f"  {wname:6s} S={S}: {len(fails)}/{len(conds)} primary conditions fail"
              + (f"; first {first}" if first else "") + "; classes failing: "
              + str(sorted({lab for _, lab, _ in fails}) or "none"))
    for wname in ("w=1", "w=2", "w=inf"):
        for p2, lab, why in res[wname][:12]:
            cd = next(cd for cd in cl.conditions(D, cl.PRIMARY, QSTAR) if cd["p2"] == p2 and cd["lab"] == lab)
            print(f"    [{wname}] {lab} p={p2} d0={cd['d0']} {why}: nodes {fmt_nodes(nodes_of(cd, GKM))}")
    per_class = {}
    for wname in ("w=1", "w=2"):
        per_class[wname] = {lab: min([p for p, l2, _ in res[wname] if l2 == lab], default=None)
                            for lab, *_ in cl.PRIMARY}
        print(f"  first failing grade per class, {wname}: {per_class[wname]}")
    verdict = ("KILL (fails even at w=2)" if res["w=2"] else
               "primary KILL, secondary PASS (w=1 fails, w=2 passes)" if res["w=1"] else "PASS at w=1")
    print("  VERDICT:", verdict)
    # singular weights (not deciding): refined Theorem Z must be exact in the total filtered complex
    for wname, S in WINDOWS.items():
        conds, fails = table(D, QSTAR, GKM, S, cl.SINGULAR)
        print(f"  singular weights (exactness, not deciding) {wname}: {len(fails)}/{len(conds)} fail"
              + (f"; first {fails[:3]}" if fails else ""))
    print()
    return res


def controls(D):
    print("== (3') vacuity / informativeness controls (not deciding) ==")
    for name, offs in [("reverse direction (S -> -S), b_k=4(k-1)", None),
                       ("b_k = 0", lambda k: 0), ("b_k = -4(k-1)", lambda k: -4 * (k - 1)),
                       ("b_k = 2(k-1)", lambda k: 2 * (k - 1)), ("b_k = 6(k-1)", lambda k: 6 * (k - 1))]:
        line = []
        for wname, S in WINDOWS.items():
            if offs is None:
                Sr = None if S is None else S
                conds = cl.conditions(D, cl.PRIMARY, QSTAR)
                nf = 0
                for cd in conds:
                    nd = {(M, -Q): v for (M, Q), v in nodes_of(cd, GKM).items()}  # flip Q <=> reverse shifts
                    nf += not feasible(nd, cd["d0"], Sr)[0]
            else:
                conds, fails = table(D, QSTAR, offs, S)
                nf = len(fails)
            line.append(f"{wname}: {nf}/{len(conds)}")
        print(f"  Q*, {name}: fails " + "; ".join(line))
    # other charges of the torus_z1 family with linear offsets b_k = c(k-1), c in [-8, 8]
    print("  torus_z1 charge family (49 primitive (h,beta,a2) in [-2,2]^3) x linear offsets b_k = c(k-1), "
          "c in [-8,8]: number of (charge, c) passing")
    chs = cl.charge_vectors()
    tally = {w: [] for w in ("w=0", "w=1", "w=2", "w=inf")}
    for ch in chs:
        conds = cl.conditions(D, cl.PRIMARY, ch)
        for c in range(-8, 9):
            offs = lambda k, c=c: c * (k - 1)  # noqa: E731
            for wname in tally:
                S = WINDOWS[wname]
                ok = True
                for cd in sorted(conds, key=lambda cd: cd["p2"]):
                    if not feasible(nodes_of(cd, offs), cd["d0"], S)[0]:
                        ok = False
                        break
                if ok:
                    tally[wname].append((ch, c))
    for wname, lst in tally.items():
        print(f"    {wname}: {len(lst)}/{len(chs) * 17} pass" + (f": {lst[:20]}" if lst else ""))
    print()


# ---------------------------------------------------------------------------------------------------------
# Honest test (H) (NOTE.md sec. 2.3): E_1 nodes C^{k,l}(lambda; Q) >= 0 (Kostant length l, n acting on B_k
# only) in total degree T = k-1-l; an edge (T, l, Q) -> (T-1, l', Q') iff Q - Q' is even and
# Q - Q' >= 2 max(0, l' - l).  Necessary for every SO(8)'-equivariant d_R preserving the Q*_sh filtration
# (any window, including w = 0).
# ---------------------------------------------------------------------------------------------------------
def e1_nodes(cond, offs, sign=1):
    out = defaultdict(int)
    for k, pc in cond["terms"].items():
        for (Q, l), v in pc.items():
            out[(k - 1 - l, l, sign * (Q + offs(k)))] += v
    return {key: v for key, v in out.items() if v}


def edge_H(a, b):
    s = a[2] - b[2]
    return s % 2 == 0 and s >= 2 * max(0, b[1] - a[1])


def edge_H_noell(a, b):
    s = a[2] - b[2]
    return s % 2 == 0 and s >= 0


def table_H(D, ch, offs, classes=cl.PRIMARY, edge=edge_H, sign=1, stop_first=False):
    conds = cl.conditions(D, classes, ch, e1=True)
    fails = []
    for cd in sorted(conds, key=lambda cd: cd["p2"]):
        ok, why = feasible(e1_nodes(cd, offs, sign), cd["d0"], None, edge_ok=edge)
        if not ok:
            fails.append((cd["p2"], cd["lab"], why[0]))
            if stop_first:
                break
    return conds, sorted(fails)


def fmt_e1(nodes):
    return "{" + ", ".join(f"(T={T},l={l},Q={Q}):{v}" for (T, l, Q), v in sorted(nodes.items())) + "}"


def honest_test(D):
    print("== (3H) pre-registered DECIDING test (H): honest E_1, Q*_sh, b_k = 4(k-1) ==")
    conds, fails = table_H(D, QSTAR, GKM)
    print(f"  (H): {len(fails)}/{len(conds)} primary conditions fail; classes: "
          f"{sorted({lab for _, lab, _ in fails}) or 'none'}")
    for p2, lab, why in fails[:12]:
        cd = next(cd for cd in conds if cd["p2"] == p2 and cd["lab"] == lab)
        print(f"    {lab} p={p2} d0={cd['d0']} {why}: {fmt_e1(e1_nodes(cd, GKM))}")
    print("  first failing grade per class:",
          {lab: min([p for p, l2, _ in fails if l2 == lab], default=None) for lab, *_ in cl.PRIMARY})
    print("  VERDICT (H):", "KILL" if fails else "PASS")
    c2, f2 = table_H(D, QSTAR, GKM, edge=edge_H_noell)
    print(f"  (H-) without the l-refinement (weaker, diagnostic): {len(f2)}/{len(c2)} fail")
    c3, f3 = table_H(D, QSTAR, GKM, classes=cl.SINGULAR)
    print(f"  singular weights, exactness (not deciding): {len(f3)}/{len(c3)} fail" + (f"; {f3[:4]}" if f3 else ""))
    # ungraded honest control: Q forgotten -> the multiplicity complex m_k (Bott rule)
    c4 = cl.conditions(D, cl.PRIMARY, QSTAR)
    f4 = [cd for cd in c4 if not feasible(_merge(nodes_of(cd, GKM)), cd["d0"], (0,))[0]]
    print(f"  ungraded (Q forgotten, m_k): {len(f4)}/{len(c4)} fail")
    print()
    return fails


def honest_controls(D):
    print("== (3H') informativeness controls for (H) (not deciding) ==")
    for name, offs, sign in [("reversed filtration (Q -> -Q)", GKM, -1), ("b_k = 0", lambda k: 0, 1),
                             ("b_k = -4(k-1)", lambda k: -4 * (k - 1), 1), ("b_k = 2(k-1)", lambda k: 2 * (k - 1), 1),
                             ("b_k = 6(k-1)", lambda k: 6 * (k - 1), 1), ("b_k = 8(k-1)", lambda k: 8 * (k - 1), 1)]:
        conds, fails = table_H(D, QSTAR, offs, sign=sign)
        print(f"  Q*, {name}: {len(fails)}/{len(conds)} fail" + (f"; first {fails[0]}" if fails else ""))
    chs = cl.charge_vectors()
    passing = []
    for ch in chs:
        for c in range(-8, 9):
            _, f = table_H(D, ch, lambda k, c=c: c * (k - 1), stop_first=True)
            if not f:
                passing.append((ch, c))
    print(f"  torus_z1 family (49 charges) x b_k = c(k-1), c in [-8,8]: {len(passing)}/{len(chs) * 17} pass")
    byc = defaultdict(int)
    for ch, c in passing:
        byc[c] += 1
    print("    passes per c:", dict(sorted(byc.items())))
    print("    Q* passes for c in:", [c for ch, c in passing if ch == QSTAR])
    print("    passing pairs (first 40):", passing[:40])
    print()


if __name__ == "__main__":
    t0 = time.time()
    D = load()
    print(f"P={P}; tables from {TABDIR}; sectors {sorted(D.C)} [{time.time() - t0:.0f}s]\n")
    if MODE in ("calib", "all"):
        calibrate(D)
    if MODE in ("main", "all"):
        honest_test(D)
        main_test(D)
    if MODE in ("controls", "all"):
        honest_controls(D)
        controls(D)
    print(f"done [{time.time() - t0:.0f}s]")
