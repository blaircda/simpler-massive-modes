"""
POST-HOC exploration (not pre-registered; NOTE.md sec. 4): other fermion-charge assignments
(window 8_c, high 8_s, ground 8_s) = (a, b, g), same test and same primary classes as conc_test.py.
For each convention: universal integer gradings (survivors, p*) and per-class p*.
Input: results/shat_t_{a_b_g}_P{P}.json.gz (sk_t.py).  Usage: explore.py P "a,b,g;a,b,g;..." [R=30]
"""
import gzip
import json
import os
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
P = int(sys.argv[1])
CONVS = sys.argv[2].split(";")
R = int(sys.argv[3]) if len(sys.argv) > 3 else 30
sys.argv = [sys.argv[0], str(P), str(R)]
sys.path.insert(0, HERE)
import conc_test as C  # noqa: E402


def load(conv):
    raw = json.load(gzip.open(os.path.join(HERE, "results", f"shat_t_{conv.replace(',', '_')}_P{P}.json.gz"), "rt"))
    S = defaultdict(lambda: defaultdict(lambda: defaultdict(dict)))
    for k, rows in raw["S"].items():
        for D2, f, c, v in rows:
            S[int(k)][D2][tuple(c)][f] = v
    return S


print(f"P={P}, R={R}; post-hoc charge conventions (window, high, ground); classes with content only")
for conv in CONVS:
    S = load(conv)
    conds = C.conditions(S, C.PRIMARY)
    labs = [lab for lab, *_ in C.PRIMARY if any(cd["lab"] == lab for cd in conds)]
    n, surv, _ = C.search(conds, 0)
    best, _ = C.pstar(conds, 0)
    per = []
    for lab in labs:
        sub = [cd for cd in conds if cd["lab"] == lab]
        m, _, _ = C.search(sub, 0)
        per.append(f"{lab}:{'S' if m else C.pstar(sub, 0)[0]}")
    print(f"  ({conv}): universal survivors {n}, p*={best}" + (f" e.g. {surv}" if surv else "") +
          " | per-class p* (S = survives): " + " ".join(per), flush=True)

# deaths of the universal survivors at p* (one line per survivor, mildest extension), for each convention
if __name__ == "__main__":
    import itertools
    import explain as X
    print("\nuniversal survivors at p* and their deaths at the next grade (mildest extension over new sectors):")
    for conv in CONVS:
        S = load(conv)
        conds = C.conditions(S, C.PRIMARY)
        best, _ = C.pstar(conds, 0)
        surv, sectors = X.survivors([cd for cd in conds if cd["p2"] <= best], 0, cap=4)
        nxt = min(cd["p2"] for cd in conds if cd["p2"] > best)
        nsub = [cd for cd in conds if cd["p2"] <= nxt]
        for b in surv:
            new = sorted({k for cd in nsub for k in cd["terms"]} - set(b))
            bestx = None
            for Ds in itertools.product(range(-R, R + 1), repeat=len(new)):
                bb = dict(b)
                for k, D in zip(new, Ds):
                    bb[k] = bb[max(x for x in bb if x < k)] + D
                cd, w = C.first_death(nsub, bb, 0)
                sc = 1 if cd is None else w[1][2]
                if bestx is None or sc > bestx[0]:
                    bestx = (sc, cd, w)
            print(f"  ({conv}) p*={best} b={b}: {C.fmt_death(bestx[1], bestx[2])}")
