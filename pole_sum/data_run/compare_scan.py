"""
Separate verification: (P) records of this folder's runs against ../positivity_scan/results/scan_n70.jsonl,
field by field, for every common level.  Reads only the two jsonl files.
Usage: compare_scan.py OURS_P.jsonl [REFERENCE.jsonl]
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ours = sys.argv[1]
ref = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(HERE), "positivity_scan", "results",
                                                          "scan_n70.jsonl")
A = {r["n"]: r for r in map(json.loads, open(ours))}
B = {r["n"]: r for r in map(json.loads, open(ref))}
common = sorted(set(A) & set(B))
diff = []
for n in common:
    for f in B[n]:
        if A[n].get(f) != B[n][f]:
            diff.append((n, f, A[n].get(f), B[n][f]))
print(f"{ours} vs {ref}: {len(common)} common levels (n = {common[0]}..{common[-1]}), "
      f"fields {sorted(B[common[0]])}; {len(diff)} differences" + (f"; first {diff[:3]}" if diff else ""))
print("PASS" if not diff else "FAIL")
