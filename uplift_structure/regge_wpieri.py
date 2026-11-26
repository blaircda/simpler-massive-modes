"""
S19: per-level Regge monotonicity reduced to positivity of W (see STATUS S19).

Notation (weights in doubled orthogonal coordinates, as everywhere here):
  r9_n = sum_{d=0}^{n-1} Sym^{n-1-d}(9) (x) W_d   (S5: Z_m = PE[q 9] W, exact by
  definition of W), so the start s_n(lam) = r9_n(lam+e1) - r9_{n-1}(lam) is

    s_n(lam) = sum_{d<=n-2} sum_X W_d(X) Delta^lam_{n-2-d}(X) + W_{n-1}(lam+e1),
    Delta^lam_k(X) = [lam+e1 : Sym^{k+1} (x) X] - [lam : Sym^k (x) X]  (>= 0, crystal lemma).

Checks, all on data/r9_to40.json (no baseline files imported):
  1. W_d for d <= 39: full content for d <= 8, negative entries for all d,
     and positivity of the cumulative core Ghat_d = sum_{j<=d} W_j.
  2. Pieri rules 9 (x) H_m and 16 (x) H_m (Klimyk), m <= 45.
  3. Stable Pieri [lam : X (x) Sym^R] = [lam+e1 : X (x) Sym^{R+1}] for lam_1 >= mu_1(X),
     X in {1, 9, 16} (the only irreps that ever occur negatively in W), R <= 44,
     all dominant lam; list every exception (lam_1 < mu_1).
  4. The negative-part contribution C^-_n(lam) = sum over negative entries of W_d of
     W_d(X) Delta^lam_k(X), all lam, 2 <= n <= 40: where is it non-zero?
  5. Singlet start: s_n(0) recomputed from the decomposition (Klimyk tensors, no
     closed forms) against the data r9_n(9) - r9_{n-1}(1), n <= 40, and the split
     into contributions by d.
  6. Per-level monotonicity on the data, all lam, n <= 40 (the conclusion itself).

Usage: regge_wpieri.py [--data PATH]      Output: results/regge_wpieri.txt
"""

import argparse
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from common import RESULTS
from regge_stress import load_R9
from regge_step2 import LAMBDA9, VEC9, tensor_B4

from weights import dynkin_B4

SPIN16 = [(a, b, c, d) for a in (1, -1) for b in (1, -1) for c in (1, -1) for d in (1, -1)]
ONE = [(0, 0, 0, 0)]
E1 = (2, 0, 0, 0)
ZERO = (0, 0, 0, 0)
IRREP_WEIGHTS = {ZERO: ONE, E1: VEC9, (1, 1, 1, 1): SPIN16}


def clean(c):
    return {k: v for k, v in c.items() if v}


def add_into(acc, c, s=1):
    for k, v in c.items():
        acc[k] = acc.get(k, 0) + s * v


def H(m):
    return (2 * m, 0, 0, 0)


def sym(k):
    """Sym^k(9) = sum_j H_{k-2j} (classical; checked below against dimensions)."""
    return {H(m): 1 for m in range(k % 2, k + 1, 2)} if k >= 0 else {}


def dominant(lam):
    return lam[3] >= 0 and all(lam[i] >= lam[i + 1] for i in range(3))


def shift(lam):
    return (lam[0] + 2,) + lam[1:]


def dim_B4(lam):
    """Weyl dimension formula for B4, lam in doubled orthogonal coordinates."""
    from fractions import Fraction
    rho = (7, 5, 3, 1)
    l = [lam[i] + rho[i] for i in range(4)]
    num = den = Fraction(1)
    for i in range(4):
        num *= l[i]
        den *= rho[i]
        for j in range(i + 1, 4):
            num *= (l[i] - l[j]) * (l[i] + l[j])
            den *= (rho[i] - rho[j]) * (rho[i] + rho[j])
    return int(num / den)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default=os.path.join(HERE, "data", "r9_to40.json"))
    args = ap.parse_args()
    out = []

    def log(s=""):
        print(s, flush=True)
        out.append(s)

    t0 = time.time()
    N, r9, R9 = load_R9(args.data)
    log(f"data: {os.path.basename(args.data)}, levels 1..{N}")

    # ---------------------------------------------------------------- 1. W
    log("\n1. W_d = sum_k (-1)^k Lambda^k(9) (x) r9_{d+1-k}, d <= %d" % (N - 1))
    W = {}
    for d in range(N):
        acc = {}
        for k in range(0, min(9, d) + 1):
            add_into(acc, tensor_B4(r9[d - k + 1], LAMBDA9[k], (-1) ** k))
        W[d] = clean(acc)
    negs = {d: {k: v for k, v in W[d].items() if v < 0} for d in W}
    for d in range(9):
        items = sorted(W[d].items(), key=lambda kv: (dynkin_B4(kv[0])))
        log(f"  W_{d} = " + (" ".join(f"{v:+d}{list(dynkin_B4(k))}" for k, v in items) or "0"))
    for d in range(N):
        if negs[d]:
            log(f"  negative entries in W_{d}: "
                + ", ".join(f"{v}x{list(dynkin_B4(k))}" for k, v in negs[d].items()))
    bad = [d for d in range(8, N) if negs[d]]
    log(f"  W_d >= 0 for all 8 <= d <= {N - 1}: {not bad}" + (f"  (fails at {bad})" if bad else ""))
    neg_irreps = {k for d in W for k in negs[d]}
    log(f"  irreps occurring negatively: {[list(dynkin_B4(k)) for k in sorted(neg_irreps)]}")
    assert neg_irreps <= set(IRREP_WEIGHTS), "unexpected negative irrep; extend IRREP_WEIGHTS"
    G, gbad = {}, []
    for d in range(N):
        add_into(G, W[d])
        if any(v < 0 for v in G.values()):
            gbad.append(d)
    log(f"  cumulative core Ghat_d = sum_{{j<=d}} W_j >= 0 for all d <= {N - 1}: {not gbad}"
        + (f"  (fails at {gbad})" if gbad else ""))
    log(f"  [{time.time() - t0:.0f}s]")

    # ---------------------------------------------------------- 2. Pieri rules
    M = N + 5
    log(f"\n2. Pieri rules (Klimyk), m <= {M}")
    ok9 = ok16 = oksym = True
    for m in range(M + 1):
        t = clean(tensor_B4({H(m): 1}, VEC9, 1))
        exp = {H(m + 1): 1}
        if m >= 1:
            exp[(2 * m, 2, 0, 0)] = 1
            exp[H(m - 1)] = 1
        ok9 &= t == exp
        t = clean(tensor_B4({H(m): 1}, SPIN16, 1))
        exp = {(2 * m + 1, 1, 1, 1): 1}
        if m >= 1:
            exp[(2 * m - 1, 1, 1, 1)] = 1
        ok16 &= t == exp
    # Sym^k(9) = sum_j H_{k-2j}: dimension check
    from math import comb
    for k in range(M + 1):
        oksym &= sum(dim_B4(l) for l in sym(k)) == comb(k + 8, 8)
    log(f"  9 (x) H_m = H_(m+1) + [m-1,1,0,0] + H_(m-1):        {ok9}")
    log(f"  16 (x) H_m = [m,0,0,1] + [m-1,0,0,1]:                {ok16}")
    log(f"  dim sum_j H_(k-2j) = C(k+8,8) (Sym^k 9), k <= {M}:   {oksym}")

    # -------------------------------------------------------- 3. stable Pieri
    log(f"\n3. Stable Pieri for X in {{1, 9, 16}}, R <= {M - 1}")
    XS = {}  # XS[X][R] = Sym^R (x) X
    for X, wts in IRREP_WEIGHTS.items():
        XS[X] = {R: clean(tensor_B4(sym(R), wts, 1)) for R in range(M + 1)}
    for X in IRREP_WEIGHTS:
        mu1 = X[0]
        viol, exc = 0, {}
        for R in range(M):
            a, b = XS[X][R], XS[X][R + 1]
            lams = set(a) | {(l[0] - 2,) + l[1:] for l in b}
            for lam in lams:
                if not dominant(lam):
                    continue
                diff = b.get(shift(lam), 0) - a.get(lam, 0)
                if diff:
                    if lam[0] >= mu1:
                        viol += 1
                    else:
                        exc.setdefault(lam, []).append((R, diff))
        log(f"  X={list(dynkin_B4(X))}: violations with lam_1 >= mu_1: {viol}; "
            + "exceptions (lam_1 < mu_1): "
            + (", ".join(f"lam={list(dynkin_B4(l))}: diff {sorted(set(d for _, d in v))} at "
                         f"R {'odd' if all(R % 2 for R, _ in v) else 'even' if not any(R % 2 for R, _ in v) else 'mixed'}"
                         for l, v in exc.items()) or "none"))

    # ------------------------------------------- 4. negative-part contribution
    log(f"\n4. Negative-part contribution C^-_n(lam), 2 <= n <= {N}, all dominant lam")
    nz = {}
    for n in range(2, N + 1):
        C = {}
        for d in range(0, n - 1):
            k = n - 2 - d
            for X, v in negs[d].items():
                hi, lo = XS[X][k + 1], XS[X][k]
                for lam in set(lo) | {(l[0] - 2,) + l[1:] for l in hi}:
                    if not dominant(lam):
                        continue
                    dl = hi.get(shift(lam), 0) - lo.get(lam, 0)
                    assert dl >= 0, "crystal lemma violated"
                    if dl:
                        C[lam] = C.get(lam, 0) + v * dl
        C = clean(C)
        if C:
            nz[n] = C
    log("  non-zero entries: " + ("; ".join(
        f"n={n}: " + ", ".join(f"{list(dynkin_B4(l))}:{v}" for l, v in C.items())
        for n, C in nz.items()) or "none"))

    # ------------------------------------------------------- 5. singlet start
    log(f"\n5. Singlet start s_n(0) = r9_n(9) - r9_(n-1)(1) from the decomposition, n <= {N}")
    # [e1 : Sym^{k+1} (x) X] - [0 : Sym^k (x) X] = [X : 9 (x) Sym^{k+1}] - [X : Sym^k] (self-dual)
    V9S = XS[E1]
    agree = True
    rows = []
    for n in range(2, N + 1):
        by_d = {}
        for d in range(0, n - 1):
            k = n - 2 - d
            c = sum(v * (V9S[k + 1].get(X, 0) - sym(k).get(X, 0)) for X, v in W[d].items())
            if c:
                by_d[d] = c
        top = W[n - 1].get(E1, 0)
        pred = sum(by_d.values()) + top
        actual = r9[n].get(E1, 0) - r9[n - 1].get(ZERO, 0)
        agree &= pred == actual
        rows.append((n, actual, pred, by_d, top))
    log(f"  decomposition reproduces the data at every n <= {N}: {agree}")
    for n, actual, pred, by_d, top in rows:
        if n <= 16 or n % 2:
            low = {d: c for d, c in by_d.items() if d <= 8}
            log(f"  n={n:2d}: s_n(0)={actual:>10d}  contributions d<=8: {low}  top W_(n-1)(9)={top}")

    # ------------------------------------------------- 6. monotonicity itself
    bad = 0
    for n in range(2, N + 1):
        for nu, v in r9[n - 1].items():
            if r9[n].get(shift(nu), 0) < v:
                bad += 1
    log(f"\n6. Per-level Regge monotonicity on the data, all lam, n <= {N}: violations {bad}")
    log(f"[{time.time() - t0:.0f}s]")
    with open(os.path.join(RESULTS, "regge_wpieri.txt"), "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
