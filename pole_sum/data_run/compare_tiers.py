"""
Separate verification for (S) (secondary record 3 of the pre-registration):
 (a) Tier F (full) and Tier W (window delta) agree on every common case: every Tier-W case with n <= nF is in
     Tier F with the same G, and every Tier-F case with n <= nF inside the window is in Tier W;
 (b) the statistics of ../positivity_proof/probe_l3.py (results/probe_l3_n30.txt: region of the n_max = 70
     scan cache, n <= 30) are reproduced from Tier F restricted to that region (same exactness rule as the
     probe: for every k = 2..139 with D2 = 2n - k 2N >= 0, c0 <= (140 - D2) // k).
Reads only the two *_cases.tsv.gz files written by s_rule.py.
Usage: compare_tiers.py F_cases.tsv.gz nF W_cases.tsv.gz delta
"""
import gzip
import sys


def read(p, nmax=None):
    out = {}
    with gzip.open(p, "rt") as f:
        for line in f:
            n, t, c0, c1, c2, c3, G, w = line.split()
            n = int(n)
            if nmax is not None and n > nmax:
                continue
            out[(n, int(t), int(c0), int(c1), int(c2), int(c3))] = int(G)
    return out


Fp, nF, Wp, delta = sys.argv[1], int(sys.argv[2]), sys.argv[3], int(sys.argv[4])
F = read(Fp)
W = read(Wp, nF)
bad = [(k, W[k], F.get(k)) for k in W if F.get(k) != W[k]]
inwin = {k: v for k, v in F.items() if k[2] - k[1] <= delta}
miss = [k for k in inwin if k not in W]
print(f"(a) Tier W (n <= {nF}) vs Tier F: {len(W)} W cases, {len(bad)} differ or absent in F {bad[:3]}; "
      f"{len(inwin)} F cases in the window, {len(miss)} absent from W {miss[:3]}")
stat = {}
for (n, t, c0, c1, c2, c3), G in F.items():
    if n > 30:
        continue
    ok = all(c0 <= (140 - (2 * n - k * t)) // k for k in range(2, 140) if 2 * n - k * t >= 0)
    if not ok:
        continue
    key = ("N=0" if t == 0 else "2N>=1", "l3>N" if c1 > t else "l3<=N")
    s = stat.setdefault(key, [0, 0, 0])
    s[0] += 1
    s[1] += G > 0
    s[2] += G < 0
for key in sorted(stat):
    print("(b)", key, "(count, positive, negative) =", stat[key])
print("expected from probe_l3_n30.txt: ('2N>=1','l3<=N') [9179, 8789, 318]; ('2N>=1','l3>N') [2915, 0, 1819]")
ok = not bad and not miss and stat.get(("2N>=1", "l3<=N")) == [9179, 8789, 318] and stat.get(("2N>=1", "l3>N")) == [2915, 0, 1819]
print("PASS" if ok else "FAIL")
