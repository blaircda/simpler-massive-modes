"""
Audit hygiene check (2026-12-04): is the tight "spinor" series of data/tight_series_n160.json the
chirality-merged N = 1/2 class (1/2; 1/2^3, +-1/2), i.e. the sum of the two signed classes
(1/2; 1/2^4) and (1/2; 1/2^3, -1/2)?

Reads data/sk_tables/S80_d0.json.gz (the P80 build) and evaluates the truncated pole sum with the
unmodified scan.level of pole_sum/positivity_scan/scan.py on the signed and on the merged tables,
then compares with the residue-form series.  Output: results/spinor_merged.txt
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "pole_sum", "data_run"))
sys.path.insert(0, os.path.join(ROOT, "pole_sum", "positivity_scan"))
import s_rule      # noqa: E402
import sk_region   # noqa: E402
import scan        # noqa: E402

S = s_rule.load_or_build(80, 0, 0, os.path.join(ROOT, "data", "sk_tables", "S80_d0.json.gz"), lambda s: None)
M = sk_region.merged(S)
T = json.load(open(os.path.join(ROOT, "data", "tight_series_n160.json")))["spinor"]["series"]
lines, ok = [], True
for n in range(1, 81):
    Fs, _ = scan.level(S, n)
    Fm, _ = scan.level(M, n)
    plus = Fs.get((1, 1, 1, 1, 1), (0, None))[0]
    minus = Fs.get((1, 1, 1, 1, -1), (0, None))[0]
    merged = Fm.get((1, 1, 1, 1, 1), (0, None))[0]
    tight = int(T[str(n)])
    good = plus + minus == merged == tight and plus >= 0 and minus >= 0
    ok &= good
    lines.append(f"n={n}: (1/2;1/2^4) {plus}  (1/2;1/2^3,-1/2) {minus}  merged {merged}  tight {tight}"
                 f"{'' if good else '  MISMATCH'}")
lines.append("PASS: tight spinor series = merged class = sum of both chiralities, both >= 0, n <= 80"
             if ok else "FAIL")
out = "\n".join(lines) + "\n"
print(out, end="")
open(os.path.join(HERE, "results", "spinor_merged.txt"), "w").write(out)
