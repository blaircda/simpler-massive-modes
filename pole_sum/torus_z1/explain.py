"""
Diagnostics for NOTE.md sec. 4 (post hoc, not pre-registered): the low-grade conditions of R(lambda, j) for the
GKM-passing charge Q* = n_h - N2 and for N2, listed with the fine charges (n_h, N_B, N2) of every term.
Input: results/levi_P{P}.pkl (levi_t.py).  Usage: explain.py [P=30] [pmax=11]
"""
import sys
import numpy as np
import conc_levi as cl

pmax = int(sys.argv[2]) if len(sys.argv) > 2 else 11
D = cl.Data(cl.load())
for lab, c, j2, d0 in cl.PRIMARY:
    if lab not in ("A+", "A-", "C", "E+", "E-"):
        continue
    for p2 in range(pmax + 1):
        rows = []
        for k in sorted(D.C):
            D2 = p2 - (k - 1) * j2
            if D2 < 0 or D2 > cl.P or c not in D.m[k]:
                continue
            mm, CC = D.m[k][c], D.C[k][c]
            for nh, nb, n2 in zip(*np.nonzero(mm[D2])):
                Cl = {l: int(CC[l, D2, nh, nb, n2]) for l in range(7) if CC[l, D2, nh, nb, n2]}
                rows.append(f"deg {k - 1} (sector {k}): (n_h,N_B,N2)=({nh},{nb},{n2}) m={int(mm[D2, nh, nb, n2])} "
                            f"Q*={nh - n2} E1-terms C[l]={Cl}")
            for nh, nb, n2 in zip(*np.nonzero(CC[:, D2].sum(axis=0))):
                if mm[D2, nh, nb, n2] == 0:
                    Cl = {l: int(CC[l, D2, nh, nb, n2]) for l in range(7) if CC[l, D2, nh, nb, n2]}
                    rows.append(f"deg {k - 1} (sector {k}): (n_h,N_B,N2)=({nh},{nb},{n2}) m=0 (cancelling C[l]={Cl})")
        if rows:
            print(f"{lab} (2j={j2}, d0={d0}) p={p2}:")
            for r in rows:
                print("   ", r)
