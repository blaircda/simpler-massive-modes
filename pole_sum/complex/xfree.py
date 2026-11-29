"""
Freeness of the edge family over the x-boson modes m >= 2 (the poles of Cor. 4).
Psi_l = sum_m (-1)^m q^(ml) V_m^full is the x^l coefficient of the partial fraction
  V(x) = sum_m (-1)^m V_m^full / (1 - q^m x).
Test: P(x) = V(x) * prod_{m>=2} (1 - q^m x) >= 0 coefficientwise (per SO(6) irrep nu), for each parity chain
l = l0, l0+1, ... (l0 = 1/2 or 1).  If P >= 0, Psi_l = sum_c P_c * [x^(l-c)] prod 1/(1-q^m x) is manifestly
>= 0 (truncated Koszul complex per sector).  For l = 0 the residue sum is summed over k <= m first (formally convergent: V_m has valuation >= m/2 - O(1));
at nu = 0 this is the singlet line (tight.py's l = 0 member), cross-checked below against the singlet series of
../positivity_proof/results/tight_series_n70.json (a result file of a no-data script).
Reads no data.  Usage: xfree.py G cmax
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "positivity_proof"))
import numpy as np
import vtable

G = int(sys.argv[1]); cmax = int(sys.argv[2])
cdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "positivity_proof", "cache")
tab, D = vtable.build(G, cmax, cache_dir=cdir)
sh = lambda c, d: vtable.tshift(c, d, G)


def psi(l2, nu):
    tot = np.zeros(G + 1, dtype=object)
    for m in range(2, G + 1):
        if m * l2 > G:
            break
        tot = tot + (-1) ** m * sh(vtable.V(tab, m, nu, G), m * l2)
    return tot


def qpoch_inv(j):
    """1/(q;q)_j as doubled-grade series."""
    s = np.zeros(G + 1, dtype=object); s[0] = 1
    for i in range(1, j + 1):
        for d in range(2 * i, G + 1):
            s[d] += s[d - 2 * i]
    return s


def mul(a, b):
    out = np.zeros(G + 1, dtype=object)
    for i in range(G + 1):
        if a[i]:
            out[i:] += a[i] * b[:G + 1 - i]
    return out


for l0 in (1, 2, 0):       # doubled: 1 -> l = 1/2, 3/2, ...; 2 -> l = 1, 2, ...; 0 -> l = 0, 1, 2, ... (l=0: k-first sum)
    for nu in D:
        if nu[0] % 2 != l0 % 2:
            continue
        L = [l0 + 2 * i for i in range(0, G // 2 + 1) if 2 * (l0 + 2 * i) <= 2 * G]
        Ps = {l2: psi(l2, nu) for l2 in L}
        negs = []
        for i, l2 in enumerate(L):
            P = np.zeros(G + 1, dtype=object)
            for j in range(0, i + 1):
                e = sh(qpoch_inv(j), 2 * (j * (j - 1) // 2 + 2 * j)) * (-1) ** j
                P = P + mul(Ps[L[i - j]], e)
            for d in range(G + 1):
                if P[d] < 0:
                    negs.append((l2 / 2, d, int(P[d])))
        print(f"chain l0={l0/2} nu={tuple(x/2 for x in nu)}: negatives {len(negs)} first {negs[:4]}", flush=True)

import json
ref = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "positivity_proof", "results", "tight_series_n70.json")))["singlet"]
p0 = psi(0, (0, 0, 0))
print("singlet check (doubled grades even):", [int(p0[2 * n]) for n in range(G // 2 + 1)] == ref[:G // 2 + 1], [int(x) for x in p0[::2]])
