"""
Separate verification step: compare scan.py's output at n <= 40 with the earlier, independent runs
  ../results/validate_heads_n40.txt   (head totals per level, largest pole; sk_fast.py, twoNmin = 1)
  ../results/singlet_line_fast_n40.txt (singlet-line prediction per level; sk_fast.py, twoNmin = 0)
Usage: compare_n40.py results/scan_n40.jsonl
"""
import ast
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
POLE = os.path.dirname(HERE)
scan = {r["n"]: r for r in map(json.loads, open(sys.argv[1]))}

val = {}
for line in open(os.path.join(POLE, "results", "validate_heads_n40.txt")):
    m = re.match(r"n=(\d+): pass; (\d+) heads from the pole sum \(poles up to k=(\d+)\)", line)
    if m:
        val[int(m[1])] = (int(m[2]), int(m[3]))
sing = None
for line in open(os.path.join(POLE, "results", "singlet_line_fast_n40.txt")):
    if line.startswith("predicted singlet heads"):
        sing = ast.literal_eval(line[line.index("["):line.index("]") + 1])

bad = []
kdiff = []
for n in sorted(val):
    if n not in scan:
        continue
    h, k = val[n]
    if scan[n]["heads"] != h:
        bad.append((n, "heads", scan[n]["heads"], h))
    if scan[n]["kmax"] != k:
        kdiff.append((n, scan[n]["kmax"], k))
    if scan[n]["singlet"] != sing[n - 1]:
        bad.append((n, "singlet", scan[n]["singlet"], sing[n - 1]))
m = max(n for n in val if n in scan)
print(f"levels compared: 1..{m}")
print("head totals and singlet line: " + ("all agree" if not bad else f"DIFFER: {bad}"))
print("largest pole (informational; validate_heads counts a pole if any class sits at that grade, scan.py "
      "only if one survives l2 <= N): " + ("all agree" if not kdiff else f"differ at {kdiff}"))
