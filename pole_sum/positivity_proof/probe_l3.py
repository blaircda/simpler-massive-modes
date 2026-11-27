"""Untruncated pole sum G_N(lam) = sum_k (-1)^k [q^(n-kN)] S_k(lam) on classes OUTSIDE the truncation
(l_2 > N), split by l_3 > N or l_3 <= N.  Only (n, N, lam) for which every needed S_k coefficient lies in
the region kept by the scan cache (2 l2 <= (2 nmax - d) / k at doubled grade d) are counted.  2N >= 1
and the singlet line N = 0 reported separately.  Scan's own S_k cache (signed l5), no data."""
import sys
import explore_load as L
CN = int(sys.argv[1]) if len(sys.argv) > 1 else 70
NMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 30
nmax, S = L.load(CN)
stat = {}
ex = {}
for n in range(1, NMAX + 1):
    for twoN in range(0, n + 1):
        vals = {}
        cand = set()
        for k, ser in S.items():
            d = 2 * n - k * twoN
            if d < 0:
                continue
            for c, v in ser.get(d, {}).items():
                if c[0] > twoN and (c[0] - twoN) % 2 == 0:
                    vals[c] = vals.get(c, 0) + (-1) ** k * v
                    cand.add(c)
        for c in cand:
            exact = all(c[0] <= (2 * nmax - (2 * n - k * twoN)) // k for k in S if 2 * n - k * twoN >= 0)
            if not exact:
                continue
            key = ("N=0" if twoN == 0 else "2N>=1", "l3>N" if c[1] > twoN else "l3<=N")
            st = stat.setdefault(key, [0, 0, 0])
            v = vals[c]
            st[0] += 1
            if v > 0: st[1] += 1
            if v < 0: st[2] += 1
            if v != 0 and len(ex.setdefault(key, [])) < 6:
                ex[key].append((n, twoN, c, v))
for key in sorted(stat):
    print(key, "(count, positive, negative) =", stat[key], "examples:", ex.get(key, []))
