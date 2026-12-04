"""
Separate verification of uplift_structure/data/r9_to44.json (make_r9_to44.py output), 2026-12-04:
 (a) levels 1..40: r9_B4 entries (mult, ambient2, dynkin, dim, and order) and the level dim are identical to
     uplift_structure/data/r9_to40.json (derive_r9.py, an independent light-cone route);
 (b) every level n <= 44: 16 * sum mult*dim == [q^n] prod_m ((1+q^m)/(1-q^m))^8 (partition function);
 (c) ambient2 is dominant for B4 and dynkin == dynkin_B4(ambient2) (so10_uplift/weights.py).
Output: results/verify_r9_to44.txt
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "so10_uplift"))
sys.path.insert(0, os.path.join(ROOT, "pole_sum", "data_run", "gmsz"))
from weights import dynkin_B4, is_dom_B   # noqa: E402
from check_big import pf_dims             # noqa: E402

new = json.load(open(os.path.join(ROOT, "uplift_structure", "data", "r9_to44.json")))["levels"]
old = json.load(open(os.path.join(ROOT, "uplift_structure", "data", "r9_to40.json")))["levels"]
lines, ok = [], True
diffs = [n for n in range(1, 41) if new[str(n)]["r9_B4"] != old[str(n)]["r9_B4"] or new[str(n)]["dim"] != old[str(n)]["dim"]]
lines.append(f"(a) n <= 40 vs r9_to40.json (entries, order, level dim): {40 - len(diffs)}/40 identical"
             + (f"; differ at {diffs}" if diffs else ""))
ok &= not diffs
f = pf_dims(45)
dbad = [n for n in range(1, 45) if 16 * sum(e["mult"] * e["dim"] for e in new[str(n)]["r9_B4"]) != f[n]
        or new[str(n)]["dim"] * 16 != f[n]]
lines.append(f"(b) dimension vs partition function, n = 1..44: {44 - len(dbad)}/44 equal" + (f"; differ {dbad}" if dbad else ""))
ok &= not dbad
cbad = [(n, e["ambient2"]) for n in range(1, 45) for e in new[str(n)]["r9_B4"]
        if not is_dom_B(tuple(e["ambient2"])) or list(dynkin_B4(e["ambient2"])) != e["dynkin"] or e["mult"] <= 0]
lines.append(f"(c) dominance / Dynkin labels / positive multiplicities: {len(cbad)} bad" + (f" {cbad[:3]}" if cbad else ""))
ok &= not cbad
lines.append(f"irreps at 41 <= n <= 44: {sum(len(new[str(n)]['r9_B4']) for n in range(41, 45))}")
lines.append("PASS" if ok else "FAIL")
out = "\n".join(lines) + "\n"
print(out, end="")
open(os.path.join(HERE, "results", "verify_r9_to44.txt"), "w").write(out)
