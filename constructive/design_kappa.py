"""Design stage (n <= 5 only): kappa-constrained Levi-Fock candidates at q-degree <= 4.
Usage: design_kappa.py FILE.json ...   (files written by levi_quot.py with DMAX = 4)"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from chars import res_D5_B4
from design_low import load_R9_cap, diff, CAP
R9 = load_R9_cap()
for fn in sys.argv[1:]:
    c = json.load(open(fn)); assert c["dmax"] <= CAP
    so10 = {int(k): {tuple(w): m for w, m in v} for k, v in c["so10"].items()}
    out = [f"d{d}:" + (lambda df: "ok" if not df else str(sorted(df.items())))(diff(res_D5_B4(so10.get(d, {})), R9[d])) for d in range(CAP + 1)]
    print(f"{c['name']} (alpha={c['alpha']}, beta={c['beta']}, pairs={c['pairs']}): " + "  ".join(out))
