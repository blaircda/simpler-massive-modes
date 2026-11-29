"""
Fermion content of the lowest Regge terms of the primary classes: for each sector term, the distributions of
n_c (window 8_c), n_h (high 8_s) and n_g (8_s ground state), read from the single-charge tables (1,0,0),
(0,1,0), (0,0,1) of sk_t.py.  Diagnostic for NOTE.md sec. 3.  Usage: charge_content.py [P=26] [PMAX=13]
"""
import gzip
import json
import os
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
P = int(sys.argv[1]) if len(sys.argv) > 1 else 26
PMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 13
sys.argv = [sys.argv[0], str(P)]
sys.path.insert(0, HERE)
import conc_test as C  # noqa: E402


def load(conv):
    raw = json.load(gzip.open(os.path.join(HERE, "results", f"shat_t_{conv.replace(',', '_')}_P{P}.json.gz"), "rt"))
    S = defaultdict(lambda: defaultdict(lambda: defaultdict(dict)))
    for k, rows in raw["S"].items():
        for D2, f, c, v in rows:
            S[int(k)][D2][tuple(c)][f] = v
    return S


tabs = {name: load(conv) for name, conv in (("n_c", "1,0,0"), ("n_h", "0,1,0"), ("n_g", "0,0,1"))}
conds = {name: C.conditions(S, C.PRIMARY) for name, S in tabs.items()}
for lab, *_ in C.PRIMARY:
    for i, cd in enumerate(c for c in conds["n_c"] if c["lab"] == lab):
        if cd["p2"] > PMAX:
            break
        parts = []
        for k in sorted(cd["terms"]):
            desc = []
            for name in ("n_c", "n_h", "n_g"):
                cd2 = [c for c in conds[name] if c["lab"] == lab and c["p2"] == cd["p2"]][0]
                desc.append(f"{name}{dict(sorted(cd2['terms'][k].items()))}")
            parts.append(f"[deg {k - 1}] " + " ".join(desc))
        print(f"{lab} p2={cd['p2']}: " + " | ".join(parts))
