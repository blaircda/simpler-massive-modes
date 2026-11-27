"""
Separate verification step (optional part of the pre-registration in STATUS.md): the restriction
identity Res A_n = R9_n beyond the data, with no data read at all.

  - A_n = T(A_(n-1)) + E_n, with E_n the pole-sum heads at 2N >= 1 (scan.py's S_k cache, chirality-merged)
    plus the singlet line 1 + sum_k (-1)^k mult_singlet [q^n] S_k at N = 0.  Nothing from the remainder.
  - r9_n(N, mu) from Corollary A1 of ../PROOF_A_B.md (proved):
        r9_n(N, mu) = sum_{k>=1} (-1)^(k-1) mult_mu [q^(n-kN)] q^(k(k-1)/2) / ((1-q)...(1-q^(k-1))) R_k,
    with c_k R_k built by ckrk_crt.build (= ../prop_a_check.build, made overflow-safe by CRT; reads no data).  The function `r9_mult` below
    is the function `mult` inside ../prop_a_check.main, copied (it is local there).
  - R9_n = sum_{i<=n} r9_i;  assert Res A_n = R9_n at every SO(9) weight, every n <= nmax.

Usage: restriction_check.py --nmax 50 --cache S50.json
"""
import argparse
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
POLE = os.path.dirname(HERE)
ROOT = os.path.dirname(POLE)
sys.path.insert(0, HERE)
sys.path.insert(0, POLE)
sys.path.insert(0, os.path.join(ROOT, "so10_uplift"))
import ckrk_crt  # noqa: E402
import scan  # noqa: E402
import sk_region  # noqa: E402
from prop_a_check import e_k  # noqa: E402
from uplift import restrict  # noqa: E402


def r9_mult(C, n, N2, mu):
    tot = C[1].get(2 * n - N2, {}).get(mu, 0)
    for k, ser in C.items():
        if k == 1:
            continue
        g2 = 2 * n - k * N2
        j = 1                                       # q^(k-1)/(1-q^(k-1)) = sum_{j>=1} q^(j(k-1))
        while g2 - 2 * j * (k - 1) >= 2 * e_k(k):
            gg = g2 - 2 * j * (k - 1)
            assert gg <= ser["top"]
            tot += (1 if k % 2 else -1) * ser.get(gg, {}).get(mu, 0)
            j += 1
    return tot


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nmax", type=int, default=40)
    ap.add_argument("--nmin", type=int, default=1, help="first level at which the identity is reported")
    ap.add_argument("--cache", required=True)
    args = ap.parse_args()
    t0 = time.time()

    def log(s):
        print(s, flush=True)

    S = sk_region.merged(scan.load_or_build(args.nmax, args.cache, log))
    C = ckrk_crt.build(args.nmax, log)
    shapes = sorted({mu for ser in C.values() for d, cl in ser.items() if d != "top" for mu in cl})
    log(f"[{time.time() - t0:.0f}s]")
    A, R9 = {}, {}
    for n in range(1, args.nmax + 1):
        F, _ = scan.level(S, n)
        s, _ = scan.singlet(S, n)
        A = {(l[0] + 2,) + l[1:]: c for l, c in A.items()}          # T
        for c, (t, _) in F.items():
            if t:
                A[c] = A.get(c, 0) + t
        if s:
            A[(0, 0, 0, 0, 0)] = A.get((0, 0, 0, 0, 0), 0) + s
        A = {c: v for c, v in A.items() if v}
        r9 = {}
        for N2 in range(0, 2 * n + 1):
            for mu in shapes:
                if mu[0] <= N2 and (mu[0] - N2) % 2 == 0:
                    v = r9_mult(C, n, N2, mu)
                    if v:
                        r9[(N2,) + mu] = v
        for mu, v in r9.items():
            R9[mu] = R9.get(mu, 0) + v
        R9 = {mu: v for mu, v in R9.items() if v}
        neg9 = [mu for mu, v in r9.items() if v < 0]
        res = restrict(A)
        ok = res == R9
        if n >= args.nmin or not ok:
            diff = {mu: (res.get(mu, 0), R9.get(mu, 0)) for mu in set(res) | set(R9) if res.get(mu, 0) != R9.get(mu, 0)}
            log(f"n={n}: Res A_n {'=' if ok else '!='} R9_n ({len(R9)} SO(9) weights, {len(A)} classes in A_n, "
                f"min class {min(A.values())}, r9_n negative at {len(neg9)} weights)"
                + ("" if ok else f"  DIFF at {len(diff)} weights, e.g. {sorted(diff.items())[:5]}")
                + f" [{time.time() - t0:.0f}s]")
        if not ok:
            log("STOP: restriction identity fails")
            return
    log(f"PASS: Res A_n = R9_n (closed form) for every n <= {args.nmax}")


if __name__ == "__main__":
    main()
