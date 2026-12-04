"""
Audit hygiene check (2026-12-04), companion of check_bott_exception.py.

regge_complex.py scans doubled grades p2 <= 2*NMAX of H_j, although its hatS/hatS1 guards (return None when an
S_k entry beyond the exact table would be needed) already delimit the exact range.  For odd c0 the grade
p2 = 2*NMAX + 1 can be fully inside the table.  This script repeats regge_complex.py's per-(class, j)
classification and Bott-rule comparison, using its functions (imported unmodified), with the grade loop
running until the guards stop it instead of stopping at 2*NMAX.  It reports the agreement count both ways.
Output: results/bott_extended_range.txt
"""
import os
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.argv = [sys.argv[0]]
sys.path.insert(0, os.path.join(ROOT, "pole_sum", "complex"))
import regge_complex as rc   # noqa: E402


def classify(c, j2, pmax):
    degs_all, allchi0, ngr, fail, used = set(), True, 0, False, 0
    for p2 in range(c[0] % 2, pmax + 1, 2):
        z = rc.hatS1(c, p2)
        if z is None:
            break
        cc = {0: z} if z else {}
        okx = True
        for k in rc.KS:
            P2 = p2 - (k - 1) * j2
            if P2 < 0:
                break
            v = rc.hatS(k, c, P2)
            if v is None:
                okx = False
                break
            if v:
                cc[k - 1] = v
        if not okx:
            break
        used = p2
        if not cc:
            continue
        if any(v < 0 for v in cc.values()):
            fail = True
            continue
        a = rc.conc_degrees(cc)
        ngr += 1
        if sum((-1) ** d * v for d, v in cc.items()) != 0:
            allchi0 = False
        if a == "zero":
            continue
        if not a:
            fail = True
        else:
            degs_all.add(tuple(a))
    if ngr == 0:
        return None, used
    common = None
    if not fail and degs_all:
        for a in degs_all:
            common = set(a) if common is None else common & set(a)
    out = "fail" if fail else ("exact" if (not degs_all or allchi0) else (min(common) if common else "varies"))
    return out, used


cs = set()
for k in rc.KS:
    for d, cl in rc.S[k].items():
        cs.update(cl.keys())
cs = sorted(c for c in cs if c[0] > 0 and c[0] >= c[1] >= c[2] >= abs(c[3]))
res = {}
for label, pmax in (("p2 <= 2*NMAX (as regge_complex.py)", 2 * rc.NMAX), ("all grades inside the table", 10 ** 6)):
    agree, bad, changed = Counter(), [], 0
    for c in cs:
        for j2 in range(c[0] % 2 or 2, c[0] + 7, 2):
            if j2 <= 0:
                continue
            out, used = classify(c, j2, pmax)
            if out is None:
                continue
            pred = rc.bott_rule(c, j2)
            ok = (out == pred) or (out == 0 and pred == 0)
            agree[ok] += 1
            if not ok:
                bad.append((c, j2, out, pred, used))
            if pmax > 2 * rc.NMAX and used > 2 * rc.NMAX:
                changed += 1
    res[label] = (agree, bad, changed)
lines = []
for label, (agree, bad, changed) in res.items():
    lines.append(f"{label}: Bott rule agrees {agree[True]}/{agree[True] + agree[False]}"
                 + (f"; pairs using a grade > 2*NMAX: {changed}" if "inside" in label else ""))
    for b in bad[:20]:
        lines.append(f"    mismatch (class doubled, 2j, observed, predicted, last grade used): {b}")
out = "\n".join(lines) + "\n"
print(out, end="")
open(os.path.join(HERE, "results", "bott_extended_range.txt"), "w").write(out)
