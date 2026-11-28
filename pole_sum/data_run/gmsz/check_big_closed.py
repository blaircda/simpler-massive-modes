"""
Separate verification: every entry of a converted GMSZ super table with n = L + 1 in [nlo, nhi] equals the
closed-form r9 (r9_closed.py output) at the same Dynkin label, and every closed-form irrep at those levels occurs.
Reads only the two files.  Usage: check_big_closed.py TABLE.tsv.gz CLOSED.json.gz NLO NHI
"""
import gzip
import json
import sys

table, closed, nlo, nhi = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
C = json.load(gzip.open(closed, "rt"))["r9_dynkin"]
ref = {int(n): {tuple(int(x) for x in k.split(",")): m for k, m in lv.items()} for n, lv in C.items()
       if nlo <= int(n) <= nhi}
assert sorted(ref) == list(range(nlo, nhi + 1)), "closed form does not cover the range"
seen = {n: set() for n in ref}
bad, cnt = [], 0
with gzip.open(table, "rt") as f:
    for line in f:
        L, a, b, c, d, m = (int(x) for x in line.split())
        n = L + 1
        if n < nlo:
            continue
        if n > nhi:
            break
        cnt += 1
        w = (a, b, c, d)
        seen[n].add(w)
        if ref[n].get(w, 0) != m:
            bad.append((n, w, m, ref[n].get(w, 0)))
missing = [(n, w) for n in ref for w, m in ref[n].items() if m and w not in seen[n]]
print(f"{table} vs closed form, {nlo} <= n <= {nhi}: {cnt} entries, {len(bad)} mismatches, {len(missing)} "
      f"closed-form irreps missing" + (f"; first {bad[:3]} {missing[:3]}" if bad or missing else ""))
print("PASS" if not bad and not missing else "FAIL")
