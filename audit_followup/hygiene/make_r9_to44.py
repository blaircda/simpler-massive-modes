"""
Regenerate uplift_structure/data/r9_to44.json (2026-12-04, audit hygiene).

The uplift_structure/ S13-S15 outputs results/*_44.txt were made from an r9_to44.json written by
so10_uplift/derive_r9.py --max-level 44 and never stored.  This script rebuilds the file from the closed form
data/large/r9/r9_closed_n70.json.gz (pole_sum/data_run/r9_closed.py, Corollary A1; verified against
r9_to40.json for n <= 40, against GMSZ for 41 <= n <= 70, and against the partition function at every n),
taking its first 44 levels.  Reads only the closed-form file; comparison with r9_to40.json and with the
partition function is a separate step (verify_r9_to44.py).

Schema: as r9_to40.json, levels[n] = {"dim", "r9_B4": [{mult, ambient2, dynkin, dim}]}, sorted as there, but
without r8_D4 (the closed form gives r^9 only; the S13-S15 scripts read r9_B4 alone).  Written compactly.
Usage: make_r9_to44.py [OUT]
"""
import gzip
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
SRC = os.path.join(ROOT, "data", "large", "r9", "r9_closed_n70.json.gz")
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "uplift_structure", "data", "r9_to44.json")
NMAX = 44
RHO2 = (7, 5, 3, 1)


def ambient2(a, b, c, d):
    return [2 * a + 2 * b + 2 * c + d, 2 * b + 2 * c + d, 2 * c + d, d]


def dim_b4(lam):
    from fractions import Fraction
    l = [lam[i] + RHO2[i] for i in range(4)]
    num = Fraction(1)
    for i in range(4):
        for j in range(i + 1, 4):
            num *= Fraction((l[i] - l[j]) * (l[i] + l[j]), (RHO2[i] - RHO2[j]) * (RHO2[i] + RHO2[j]))
        num *= Fraction(l[i], RHO2[i])
    assert num.denominator == 1
    return int(num)


cf = json.load(gzip.open(SRC, "rt"))
assert cf["nmax"] >= NMAX and not cf["negatives"]
levels = {}
for n in range(1, NMAX + 1):
    ents = []
    for w, m in cf["r9_dynkin"][str(n)].items():
        dyn = [int(x) for x in w.split(",")]
        lam = ambient2(*dyn)
        assert m > 0
        ents.append({"mult": m, "ambient2": lam, "dynkin": dyn, "dim": dim_b4(lam)})
    ents.sort(key=lambda e: (sum(e["ambient2"]), e["ambient2"]))
    levels[str(n)] = {"dim": sum(e["mult"] * e["dim"] for e in ents), "r9_B4": ents}
meta = {"description": "SO(9) content r^9_n of one-sided massive IIA level n, n <= 44 (no r8_D4).",
        "generator": "audit_followup/hygiene/make_r9_to44.py from data/large/r9/r9_closed_n70.json.gz "
                     "(pole_sum/data_run/r9_closed.py, Corollary A1), first 44 levels",
        "max_level": NMAX,
        "conventions": "ambient2 = doubled orthogonal highest weight; dynkin = Sage WeylCharacterRing(style='coroots') "
                       "labels; entries sorted by (sum(ambient2), ambient2) as in r9_to40.json."}
with open(OUT, "w") as f:
    json.dump({"meta": meta, "levels": levels}, f, separators=(",", ":"))
print(f"wrote {OUT}: {NMAX} levels, {sum(len(v['r9_B4']) for v in levels.values())} irreps, "
      f"{os.path.getsize(OUT)} bytes")
