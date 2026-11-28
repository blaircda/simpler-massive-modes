"""
Separate verification: closed-form r9 table (r9_closed.py output) against uplift_structure/data/r9_to40.json
for every n <= 40 present in both, irrep by irrep (both directions).  Also checks dimensions against
[q^n] prod ((1+q^m)/(1-q^m))^8 / 16 for every n in the closed-form table.
Usage: verify_r9.py CLOSED.json.gz [R9JSON]
"""
import gzip
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(HERE, "gmsz"))
from gmsz_big import dim_b4  # noqa: E402
from check_big import pf_dims  # noqa: E402

cf = json.load(gzip.open(sys.argv[1], "rt"))
refp = sys.argv[2] if len(sys.argv) > 2 else os.path.join(ROOT, "uplift_structure", "data", "r9_to40.json")
ref = {int(n): {",".join(map(str, e["dynkin"])): e["mult"] for e in lv["r9_B4"]}
       for n, lv in json.load(open(refp))["levels"].items()}
C = {int(n): v for n, v in cf["r9_dynkin"].items()}
common = sorted(set(C) & set(ref))
bad = [(n, w, C[n].get(w), ref[n].get(w)) for n in common for w in set(C[n]) | set(ref[n]) if C[n].get(w) != ref[n].get(w)]
print(f"closed form vs r9_to40: {len(common)} common levels, {sum(len(ref[n]) for n in common)} irreps, "
      f"{len(bad)} differences" + (f"; first {bad[:3]}" if bad else ""))
f = pf_dims(max(C) + 1)
dbad = []
for n, r in C.items():
    tot = sum(v * dim_b4(*map(int, w.split(","))) for w, v in r.items())
    if 16 * tot != f[n]:
        dbad.append((n, tot, f[n] // 16))
print(f"dimension check, n = 1..{max(C)}: {len(C) - len(dbad)} equal, {len(dbad)} differ {dbad[:3]}; "
      f"negative multiplicities: {len(cf['negatives'])}")
print("PASS" if not bad and not dbad and not cf["negatives"] else "FAIL")
