"""
Review check (2026-11-29): is the growth of the two tight series consistent with the FULL Hardy-Ramanujan rate
of the spectrum, with only a polynomial prefactor?  If so, the head is a polynomial (not e^{-c sqrt n}) fraction of
the level's total dimension, and "residue margin faster than any power" is a property of the residue expansion,
not of the head relative to its natural scale.

dim r^9_n = [q^n] prod_m ((1+q^m)/(1-q^m))^8 / 16 (independent of the pole sum). Its rate is pi*sqrt(2c n/3)
with c = 8 + 8/2 = 12, i.e. 2*pi*sqrt(2) sqrt(n).
Fit ln(E_n / dim R^9_n) = -beta ln n + c0 + c1/sqrt(n) on windows of n, and report the local exponent
d ln(E/dimR9) / d ln n. A stable beta means polynomial fraction.
Input: ../../data/tight_series_n160.json (residue-form exact series; no S_k, no baseline data).
"""
import json, math, os
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(HERE, "..", "..", "data", "tight_series_n160.json")))
NM = 200
# prod ((1+q^m)/(1-q^m))^8 as integer series
ser = [0] * (NM + 1)
ser[0] = 1
for m in range(1, NM + 1):
    for _ in range(8):
        for i in range(NM, m - 1, -1):      # multiply by (1+q^m)
            ser[i] += ser[i - m]
        for i in range(m, NM + 1):          # divide by (1-q^m)
            ser[i] += ser[i - m]
dim9 = [s // 16 for s in ser]
assert all(s % 16 == 0 for s in ser[1:])
cum = [0] * (NM + 1)
for n in range(1, NM + 1):
    cum[n] = cum[n - 1] + dim9[n]


def series(name):
    s = d[name]["series"]
    if isinstance(s, dict):
        return {int(k): int(v) for k, v in s.items()}
    return {i: int(v) for i, v in enumerate(s)}


for name in ("spinor", "singlet"):
    E = series(name)
    ns = sorted(n for n in E if E[n] > 0 and n >= 10)
    print(f"--- {name}: n = {ns[0]}..{ns[-1]}")
    print("   n   ln E/sqrt n   slope dlnE/dsqrt(n)   local exp of E/dimR9   local exp of E/dim r9")
    prev = None
    for n in ns:
        if n % 10 == 0 and n - 10 in E and E[n - 10] > 0:
            a, b = n - 10, n
            sl = (math.log(E[b]) - math.log(E[a])) / (math.sqrt(b) - math.sqrt(a))
            le = (math.log(E[b] / cum[b]) - math.log(E[a] / cum[a])) / (math.log(b) - math.log(a))
            le9 = (math.log(E[b] / dim9[b]) - math.log(E[a] / dim9[a])) / (math.log(b) - math.log(a))
            print(f"{n:5d}   {math.log(E[n])/math.sqrt(n):8.3f}      {sl:8.3f}               {le:8.3f}              {le9:8.3f}")
    # 3-parameter fit ln(E/dimR9) = c0 - beta ln n + c1/sqrt n on the last 40 points
    import itertools
    pts = [n for n in ns if n >= ns[-1] - 40]
    X = [(1.0, -math.log(n), 1 / math.sqrt(n)) for n in pts]
    Y = [math.log(E[n] / cum[n]) for n in pts]
    # normal equations
    A = [[sum(x[i] * x[j] for x in X) for j in range(3)] for i in range(3)]
    B = [sum(x[i] * y for x, y in zip(X, Y)) for i in range(3)]
    # solve 3x3
    import copy
    M = [A[i] + [B[i]] for i in range(3)]
    for i in range(3):
        p = max(range(i, 3), key=lambda r: abs(M[r][i]))
        M[i], M[p] = M[p], M[i]
        for r in range(3):
            if r != i:
                fct = M[r][i] / M[i][i]
                M[r] = [M[r][c] - fct * M[i][c] for c in range(4)]
    sol = [M[i][3] / M[i][i] for i in range(3)]
    res = max(abs(sum(s * x for s, x in zip(sol, xx)) - y) for xx, y in zip(X, Y))
    print(f"   fit on n={pts[0]}..{pts[-1]}: ln(E/dimR9) = {sol[0]:.3f} - {sol[1]:.3f} ln n + {sol[2]:.3f}/sqrt n"
          f"   (max residual {res:.2e})")
print("reference: 2*pi*sqrt(2) =", round(2 * math.pi * math.sqrt(2), 3))


# ---- second fit: beta fixed at dim SO(10)/2 = 22.5 (Laplace-type decay of boson characters near g = 1:
# Re Li_2(e^{i phi}) has a |phi| term, so fixed-weight multiplicities are ~ n^{-dim G/2} of the total).
print("\nfixed-beta fits: ln(E/dimR9) + beta ln n = c0 + c1/sqrt n + c2/n on the last 40 points")
for name in ("spinor", "singlet"):
    E = series(name)
    ns = sorted(n for n in E if E[n] > 0 and n >= 10)
    pts = [n for n in ns if n >= ns[-1] - 40]
    for beta in (11.25, 20.0, 22.5, 25.0):
        X = [(1.0, 1 / math.sqrt(n), 1 / n) for n in pts]
        Y = [math.log(E[n] / cum[n]) + beta * math.log(n) for n in pts]
        A = [[sum(x[i] * x[j] for x in X) for j in range(3)] for i in range(3)]
        B = [sum(x[i] * y for x, y in zip(X, Y)) for i in range(3)]
        M = [A[i] + [B[i]] for i in range(3)]
        for i in range(3):
            p = max(range(i, 3), key=lambda r: abs(M[r][i]))
            M[i], M[p] = M[p], M[i]
            for r in range(3):
                if r != i:
                    fct = M[r][i] / M[i][i]
                    M[r] = [M[r][c] - fct * M[i][c] for c in range(4)]
        sol = [M[i][3] / M[i][i] for i in range(3)]
        res = max(abs(sum(s * x for s, x in zip(sol, xx)) - y) for xx, y in zip(X, Y))
        print(f"  {name:8s} beta={beta:5.2f}: c0={sol[0]:9.2f} c1={sol[1]:9.2f} c2={sol[2]:9.2f}  max resid {res:.1e}")
