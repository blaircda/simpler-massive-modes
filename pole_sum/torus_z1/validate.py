"""
Verification of levi_t.py (separate step; CLAUDE.md rule 1).

(1) Summing the Levi refinement over all charges (n_h, N_B, N2) and over the Kostant degree l (with sign)
    must reproduce the SO(8)' class tables of ../regge_diff/sk_t.py at t = 1, class by class (signed classes),
    for every sector k and every doubled grade D2 <= PV.  sk_t is an independent route: it builds hatS_k with the
    window and ground states as D4 characters directly, while levi_t uses B_k (x) W_k + Kostant + Klimyk.
    sk_t is recomputed here (its code is imported and run), no stored table is read.
    Classes compared: every SO(8)' dominant weight in the builder ball (so extra content on either side shows).
(2) Theorem Z from the levi_t totals alone (hatS_1 = Z_8 from its product formula):
        sum_k (-1)^k q^((k-1) l2) hatS_k(lam) = -delta_{lam,0} q/(1-q),   every class, D2 <= PV.
(3) The E_1 terms C[l] (tensor multiplicities grouped by Kostant length) are >= 0 (asserted inside build on
    the target classes; here on the target classes at PV).
Usage: validate.py [PV=24]
"""
import os
import sys
import time
from collections import defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "regge_diff"))
import levi_t  # noqa: E402
import sk_t  # noqa: E402

PV = int(sys.argv[1]) if len(sys.argv) > 1 else 24
t0 = time.time()
ref = sk_t.build(PV, PV, "plus", log=lambda s: None)
REF = defaultdict(lambda: defaultdict(lambda: np.zeros(PV + 1, dtype=np.int64)))   # REF[k][class][D2]
for k, g in ref.items():
    for (D2, f), cl in g.items():
        for c, v in cl.items():
            REF[k][c][D2] += v
print(f"sk_t reference built [{time.time() - t0:.0f}s]; sectors {sorted(REF)}")

T = levi_t.Builder(PV).T
lams = [tuple(int(a) for a in w) for w in T.W]
mine = levi_t.build(PV, lams, reduce=True, log=lambda s: None)
print(f"levi_t totals built for {len(lams)} classes [{time.time() - t0:.0f}s]; sectors {sorted(mine)}")

# (1)
nk = nbad = nent = 0
for k in sorted(set(REF) | set(mine)):
    cls = set(REF.get(k, {})) | set(mine.get(k, {}))
    for c in cls:
        a = REF[k][c] if c in REF.get(k, {}) else np.zeros(PV + 1, dtype=np.int64)
        b = mine[k].get(c, np.zeros(PV + 1, dtype=np.int64))
        nent += int((a != 0).sum())
        if not np.array_equal(a, b):
            nbad += 1
            if nbad <= 10:
                print("  MISMATCH", k, c, a.tolist(), b.tolist())
    nk += 1
print(f"(1) t=1 class tables vs sk_t: {nk} sectors, {nent} nonzero (k, class, D2) entries, "
      f"{nbad} mismatching (k, class) series -> {'PASS' if nbad == 0 else 'FAIL'}")

# (2)
allc = set()
for k in mine:
    allc |= set(mine[k])
nz = bad = 0
for c in sorted(allc):
    s = np.zeros(PV + 1, dtype=np.int64)
    for k, r in mine.items():
        if c not in r:
            continue
        sh = (k - 1) * c[0]
        if sh > PV:
            continue
        s[sh:] += (-1) ** k * r[c][:PV + 1 - sh]
    target = np.zeros(PV + 1, dtype=np.int64)
    if c == (0, 0, 0, 0):
        target[2::2] = -1
    nz += 1
    if not np.array_equal(s, target):
        bad += 1
        if bad <= 5:
            print("  THEOREM Z FAILS", c, s.tolist())
print(f"(2) Theorem Z on levi_t totals: {nz} classes, D2 <= {PV}: {bad} failures -> {'PASS' if bad == 0 else 'FAIL'}")

# (3)
TG = [(1, 1, 1, 1), (1, 1, 1, -1), (0, 0, 0, 0), (2, 0, 0, 0), (3, 1, 1, 1), (3, 1, 1, -1)]
full = levi_t.build(PV, TG, log=lambda s: None)
neg = sum(int((CC < 0).sum()) for r in full.values() for CC in r.values())
agree = all(np.array_equal(levi_t.m_of(CC).sum(axis=(1, 2, 3)), mine[k][lam])
            for k, r in full.items() for lam, CC in r.items())
print(f"(3) E_1 terms on target classes: negative entries {neg}; refined sums = reduced totals: {agree} "
      f"-> {'PASS' if neg == 0 and agree else 'FAIL'}")
print(f"done [{time.time() - t0:.0f}s]")
