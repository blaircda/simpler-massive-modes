"""Analyse P(y) of xfree_tight.py (results/xfree_<which>_n<nmax>.json): max |P| vs CRT modulus, and the
quotients Q_r(y) = P(y) / prod_{i>=r}(1 + y q^i) (r = 2, 3), checking positivity and y-dependence.
Usage: xfree_quot.py which nmax"""
import sys, json
import numpy as np
which, nmax = sys.argv[1], int(sys.argv[2])
R = json.load(open(f"results/xfree_{which}_n{nmax}.json"))
chain = sorted(int(k) for k in R)
G = len(R[str(chain[0])]["P"]) - 1
P = {j: np.array(R[str(l2)]["P"], dtype=object) for j, l2 in enumerate(chain)}
mx = max(abs(int(v)) for j in P for v in P[j])
print(f"max |P| = {mx:.3e}  (3-prime CRT half-modulus ~ {(2**31)**3/2:.2e})")
J = len(chain)


def mul(a, b):
    out = np.zeros(G + 1, dtype=object)
    for i in range(G + 1):
        if a[i]:
            out[i:] += a[i] * b[:G + 1 - i]
    return out


def hcoef(j, r):
    """[y^j] 1/prod_{i>=r}(1 + y q^i) = (-1)^j q^(r j)/(q;q)_j  (doubled grades)."""
    s = np.zeros(G + 1, dtype=object); s[0] = 1
    for a in range(1, j + 1):
        for d in range(2 * a, G + 1):
            s[d] += s[d - 2 * a]
    out = np.zeros(G + 1, dtype=object)
    sh = 2 * r * j
    if sh <= G:
        out[sh:] = s[:G + 1 - sh]
    return out * (-1) ** j


for r in (2, 3):
    print(f"Q_{r}(y) = P(y)/prod_(i>={r})(1+y q^i):")
    for j in range(min(J, 8)):
        Q = np.zeros(G + 1, dtype=object)
        for a in range(j + 1):
            Q = Q + mul(P[j - a], hcoef(a, r))
        nz = [d for d in range(G + 1) if Q[d]]
        neg = [(d, int(Q[d])) for d in range(G + 1) if Q[d] < 0]
        print(f"  j={j}: first nonzero {nz[0] if nz else None}, negatives {len(neg)} first {neg[:3]}, head {[int(x) for x in Q[:40]]}")
