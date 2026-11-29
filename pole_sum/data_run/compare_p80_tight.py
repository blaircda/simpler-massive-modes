"""Separate step: singlet line of the (P80) scan (S_k route) vs the residue-form tight series
(data/tight_series_n160.json) at every common level.  (The scan's "heads" field is the sum of all heads, so the
spinor head is not compared here; it is compared to n <= 70 by tight_analyze.py.)  Usage: compare_p80_tight.py P.jsonl TIGHT.json"""
import json, sys
T = json.load(open(sys.argv[2]))
bad, cnt = [], 0
for l in open(sys.argv[1]):
    r = json.loads(l); n = str(r["n"])
    cnt += 1
    if int(T["singlet"]["series"][n]) != int(r["singlet"]):
        bad.append(("singlet", n, r["singlet"], T["singlet"]["series"][n]))
print(f"singlet line: {cnt} levels compared")
print(f"{len(bad)} differences {bad[:5]}"); print("PASS" if not bad else "FAIL")
