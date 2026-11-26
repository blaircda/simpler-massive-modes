"""
Pre-registered test (pole_sum/STATUS.md, 2026-11-26): all poles, every spin N >= 1/2, n <= nmax.

Heads at N >= 1/2 are taken from the truncated pole sum
    E_n(N; lambda_8) = sum_{k>=2} (-1)^k mult_{lambda_8} [q^(n-kN)] S_k,    l_2 <= N,
with S_k from sk_fast.py (chiralities scs, not re-fitted).  No ILP.  At each level:
  (1) every class of the truncated pole sum is >= 0;
  (2) rho_n - Res(those heads) >= 0 at every SO(9) weight;
  (3) that remainder vanishes except at the SO(9) singlet; its singlet multiplicity becomes the
      number of SO(10) singlet heads;
  (4) Res A_n = R9_n is asserted.
Stops at the first failure of (1)-(3) and reports it.

Reads r9 data only for rho_n and the assertion.  Imports no baseline files and no stored uplifts.
Usage: validate_heads.py [--nmax 40] [--data path] [--cache file.json]
"""
import argparse
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "uplift_structure"))
sys.path.insert(0, os.path.join(ROOT, "so10_uplift"))
import sk_fast  # noqa: E402
from regge_stress import T, load_R9, residual  # noqa: E402
from uplift import restrict  # noqa: E402

SINGLET = (0, 0, 0, 0)


def load_or_build(nmax, cache, log):
    if cache and os.path.exists(cache):
        raw = json.load(open(cache))
        if raw["nmax"] >= nmax:
            log(f"S_k from cache {cache} (nmax {raw['nmax']})")
            return {int(k): {int(d): {tuple(json.loads(c)): v for c, v in cl.items()} for d, cl in g.items()}
                    for k, g in raw["S"].items()}
    t0 = time.time()
    S = sk_fast.build_all(nmax, log=log)
    log(f"built S_k for k = 2..{max(S)} [{time.time() - t0:.0f}s]")
    if cache:
        json.dump({"nmax": nmax, "S": {k: {d: {json.dumps(list(c)): v for c, v in cl.items()} for d, cl in g.items()}
                                       for k, g in S.items()}}, open(cache, "w"))
    return S


def heads(S, n):
    """Truncated pole sum at level n for every 2N >= 1: {SO(10) class: mult}, plus bookkeeping."""
    F, kmax = {}, 0
    for twoN in range(n, 0, -1):
        e = {}
        for k, ser in S.items():
            D2 = 2 * n - k * twoN
            cl = ser.get(D2)
            if not cl:
                continue
            kmax = max(kmax, k)
            sgn = 1 if k % 2 == 0 else -1
            for c, v in cl.items():
                if c[0] <= twoN and (c[0] - twoN) % 2 == 0:
                    e[c] = e.get(c, 0) + sgn * v
        for c, v in e.items():
            if v:
                F[(twoN,) + c] = v
    return F, kmax


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nmax", type=int, default=40)
    ap.add_argument("--data", default=os.path.join(ROOT, "uplift_structure", "data", "r9_to40.json"))
    ap.add_argument("--cache", default=None)
    args = ap.parse_args()
    t0 = time.time()

    def log(s):
        print(s, flush=True)

    S = load_or_build(args.nmax, args.cache, log)
    N, r9, R9 = load_R9(args.data)
    N = min(N, args.nmax)
    A = {}
    singlets = []
    for n in range(1, N + 1):
        rho = residual(r9[n], A)
        F, kmax = heads(S, n)
        neg = {c: v for c, v in F.items() if v < 0}
        if neg:
            worst = sorted(neg.items(), key=lambda x: x[1])[:6]
            log(f"FAIL (1) at n={n}: {len(neg)} negative classes of {len(F)}, worst {worst}")
            return
        rest = dict(rho)
        for mu, v in restrict(F).items():
            rest[mu] = rest.get(mu, 0) - v
        over = {mu: v for mu, v in rest.items() if v < 0}
        if over:
            log(f"FAIL (2) at n={n}: remainder negative at {len(over)} weights, e.g. {sorted(over.items(), key=lambda x: x[1])[:6]}")
            return
        left = {mu: v for mu, v in rest.items() if v and mu != SINGLET}
        if left:
            log(f"FAIL (3) at n={n}: remainder non-zero at {len(left)} non-singlet weights, "
                f"total {sum(left.values())}, e.g. {sorted(left.items())[:6]}")
            return
        s = rest.get(SINGLET, 0)
        singlets.append(s)
        E = dict(F)
        if s:
            E[(0, 0, 0, 0, 0)] = s
        A = T(A)
        for c, v in E.items():
            A[c] = A.get(c, 0) + v
        assert restrict(A) == R9[n], f"Res A_{n} != R9_{n}"
        log(f"n={n}: pass; {sum(F.values())} heads from the pole sum (poles up to k={kmax}), "
            f"{s} singlet heads; {len(A)} classes in A_n [{time.time() - t0:.0f}s]")
    log(f"PASS: (1)-(3) hold for every n <= {N}; Res A_n = R9_n asserted at every level")
    log(f"singlet heads n=1..{N}: {singlets}")


if __name__ == "__main__":
    main()
