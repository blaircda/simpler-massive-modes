"""
Cancellation margin of the truncated pole sums (reads only scan.py's own S_k cache; no data).

For each class (2N; l2, l3, l4, |l5|) with 2N >= 1 at level n, with pole terms t_k = (-1)^k mult [q^(n-kN)] S_k:
    ratio = E / max_k |t_k|      (1 = no cancellation against the leading pole; -> 0 = near failure)
Per level: number of classes with >= 2 poles, the smallest ratio and its class/terms, and the smallest
ratio among classes with >= 3 poles.  Singlet line likewise.
Usage: margin.py cache/S50.json
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import scan  # noqa: E402
import sk_region  # noqa: E402

raw = json.load(open(sys.argv[1]))
nmax = raw["nmax"]
S = sk_region.merged(scan.load_or_build(nmax, sys.argv[1], lambda s: None))
print(f"n | classes | >=2 poles | min E/max|t| (class, E, terms) | min ratio with >=3 poles | singlet E/max|t|")
for n in range(1, nmax + 1):
    F, _ = scan.level(S, n)
    best, best3, multi = None, None, 0
    for c, (t, per) in F.items():
        terms = [v for v in per.values() if v]
        if len(terms) < 2:
            continue
        multi += 1
        r = t / max(abs(v) for v in terms)
        if best is None or r < best[0]:
            best = (r, c, t, dict(sorted(per.items())))
        if len(terms) >= 3 and (best3 is None or r < best3[0]):
            best3 = (r, c, t, len(terms))
    s, sper = scan.singlet(S, n)
    srat = s / max([abs(v) for v in sper.values()] + [1])
    b = f"{best[0]:.3e} {list(best[1])} E={best[2]} {best[3]}" if best else "-"
    b3 = f"{best3[0]:.3e} {list(best3[1])} E={best3[2]} ({best3[3]} poles)" if best3 else "-"
    print(f"{n} | {len(F)} | {multi} | {b} | {b3} | {srat:.3e}", flush=True)
