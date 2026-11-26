"""
The N = 0 line with the dominant-weight builder: predicted number of SO(10) singlet heads

    1 + sum_{k>=2} (-1)^k mult_singlet [q^n] S_k,     n = 1..nmax,

compared with the singlet heads that validate_heads.py takes from the data remainder.
Reads no data.  Usage: singlet_line_fast.py [nmax] [results/validate_heads_n40.txt]
"""
import ast
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sk_fast  # noqa: E402

nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 40
ref_file = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "results", "validate_heads_n40.txt")
t0 = time.time()
S = sk_fast.build_all(nmax, twoNmin=0)
pred = []
for n in range(1, nmax + 1):
    tot = 1
    for k, ser in S.items():
        tot += (1 if k % 2 == 0 else -1) * ser.get(2 * n, {}).get((0, 0, 0, 0), 0)
    pred.append(tot)
print(f"predicted singlet heads n=1..{nmax}: {pred}  [{time.time() - t0:.0f}s]")
ref = None
if os.path.exists(ref_file):
    for line in open(ref_file):
        if line.startswith("singlet heads n=1.."):
            ref = ast.literal_eval(line.split(":", 1)[1].strip())
if ref:
    m = min(len(ref), nmax)
    diff = [n + 1 for n in range(m) if ref[n] != pred[n]]
    print(f"compared with {os.path.relpath(ref_file, HERE)} for n <= {m}: "
          + ("all agree" if not diff else f"DIFFER at n = {diff}"))
