"""
Assessment test 3 (2026-11-10): pole-sum conjecture for the SO(10) heads, all bands.

Classes (N; lambda_8), lambda_8 an SO(8)' irrep.  Conjecture:

    E_n(N) = [ sum_{k>=2} (-1)^k  [q^(n - kN)] S_k ]   truncated to l_2 <= N,     N >= 1/2,

    S_k = q^(e_k) (1-q^(k-1))(1-q^k)/(1-q) * prod_{j>=1, j != k} 1/det_8v(1 - q^j g) * Ferm_k,
    e_k = floor(k/2) + 1,
    Ferm_k = prod_{1<=m<k/2} det_8c(1 + q^(k/2-m) g) * [8_v + 8_s]_(k even) * prod_{j = k/2+1, k/2+2, ..} det_8s(1 + q^j g)
    (chiralities = --chir, default scs = (ground, low, high); the only choice of the 8 that survives n = 8).

S_k is the SO(8)' lift of (residue of the S16 function at the alpha^+_(-k) pole) x (1-q^k)/(1-q);
S_2 = Ehat, S_3 = q/(1-q) Phat of heads_band1.py and heads_band2.py.  With --kmax K only poles k <= K are
used and heads are forced only where pole K+1 cannot contribute: 2n - (K+1) 2N < 2 e_(K+1).

Reads r9 data only to run the induction.  No baseline files, no stored uplifts.
"""
import os, sys, time, argparse

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "uplift_structure"))
sys.path.insert(0, os.path.join(ROOT, "so10_uplift"))
from heads_band1 import V8, S8, C8, decompose_D4, mul_geom, mul_bin, mul_char
from heads_band2 import classes

Z = (0, 0, 0, 0)


def e_k(k): return k // 2 + 1


def S_k(k, G2, chir):
    """S_k by doubled grade 0..G2 (weights); chir(k, kind) -> list of spinor weights."""
    L = G2 - 2 * e_k(k)
    if L < 0:
        return [dict() for _ in range(G2 + 1)]
    P = [dict() for _ in range(L + 1)]
    P[0][Z] = 1
    for j in range(1, L // 2 + 1):
        if j != k:
            for w in V8:
                mul_geom(P, 2 * j, w, L)
    mul_bin(P, 2 * k, Z, L, sign=-1)                       # (1 - q^k)
    if k > 2:                                              # (1 - q^(k-1))/(1 - q) = 1 + q + .. + q^(k-2)
        mul_geom(P, 2, Z, L)
        mul_bin(P, 2 * (k - 1), Z, L, sign=-1)
    m = 1
    while 2 * m < k:                                       # low fermions, grades k/2 - m
        for w in chir(k, "low"):
            mul_bin(P, k - 2 * m, w, L)
        m += 1
    j2 = k + 2
    while j2 <= L:                                         # high fermions, grades k/2 + 1, ...
        for w in chir(k, "high"):
            mul_bin(P, j2, w, L)
        j2 += 2
    if k % 2 == 0:
        P = mul_char(P, {0: V8 + chir(k, "ground")}, L)
    return [dict() for _ in range(2 * e_k(k))] + P


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nmax", type=int, default=20)
    ap.add_argument("--kmax", type=int, default=0, help="0 = all poles (every N >= nmin/2)")
    ap.add_argument("--twoNmin", type=int, default=1)
    ap.add_argument("--chir", default="scs", help="chirality of (ground, low, high) spinors: s or c each")
    ap.add_argument("--data", default=os.path.join(ROOT, "uplift_structure", "data", "r9_to40.json"))
    args = ap.parse_args()
    t0 = time.time()
    table = dict(zip(("ground", "low", "high"), (S8 if ch == "s" else C8 for ch in args.chir)))
    chir = lambda k, kind: table[kind]
    nmax = args.nmax
    K = args.kmax or 2 * nmax
    Sc = {}
    def region(n):
        out = []
        for twoN in range(n, args.twoNmin - 1, -1):
            if args.kmax and 2 * n - (args.kmax + 1) * twoN >= 2 * e_k(args.kmax + 1):
                break
            out.append(twoN)
        return out
    for k in range(2, K + 1):
        G2 = max((2 * n - k * t for n in range(1, nmax + 1) for t in region(n)), default=-1)
        if G2 < 2 * e_k(k):
            break
        Sc[k] = [classes(decompose_D4(p)) for p in S_k(k, G2, chir)]
        assert all(c > 0 for d in Sc[k] for c in d.values()), k
    print(f"chir={args.chir} kmax={args.kmax or 'all'}: S_k for k = 2..{max(Sc)}  [{time.time()-t0:.0f}s]", flush=True)

    from regge_stress import T, load_R9, residual
    from uplift import restrict, solve_ilp, height
    N, r9, R9 = load_R9(args.data)
    N = min(N, nmax)
    A = {}
    for n in range(1, N + 1):
        rho = residual(r9[n], A)
        assert all(v > 0 for v in rho.values()), f"half (a) fails at n={n}"
        F, kused = {}, 0
        forced_spins = []
        for twoN in range(n, args.twoNmin - 1, -1):
            if args.kmax and 2 * n - (args.kmax + 1) * twoN >= 2 * e_k(args.kmax + 1):
                break
            forced_spins.append(twoN)
            e = {}
            for k, ser in Sc.items():
                d2 = 2 * n - k * twoN
                if d2 < 2 * e_k(k):
                    continue
                kused = max(kused, k)
                for key, c in ser[d2].items():
                    e[key] = e.get(key, 0) + (c if k % 2 == 0 else -c)
            e = {key: c for key, c in e.items() if c and key[0] <= twoN and (key[0] - twoN) % 2 == 0}
            bad = {key: c for key, c in e.items() if c < 0}
            if bad:
                print(f"n={n}, 2N={twoN}: pole sum has NEGATIVE classes after truncation ({len(bad)} of {len(e)}), e.g. {sorted(bad.items())[:5]}")
                return
            for key, c in e.items():
                F[(twoN,) + key] = c
        lo = min(forced_spins) if forced_spins else n + 1
        rest = dict(rho)
        for mu, v in restrict(F).items():
            rest[mu] = rest.get(mu, 0) - v
        neg = {mu: v for mu, v in rest.items() if v < 0}
        if neg:
            print(f"n={n}: forced heads OVERSHOOT rho_n at {len(neg)} weights, e.g. {sorted(neg.items())[:6]}")
            return
        rest = {key: v for key, v in rest.items() if v}
        inreg = {mu: v for mu, v in rest.items() if mu[0] >= lo}
        Pn = solve_ilp(rest, lambda l: height(l[:4]), maximize=True) if rest else {}
        if Pn is None:
            print(f"n={n}: remainder NOT liftable (forced {sum(F.values())} heads; remainder {rest if len(rest) < 8 else len(rest)})")
            return
        pin = sum(c for l, c in Pn.items() if l[0] >= lo)
        A = T(A)
        for d in (F, Pn):
            for l, c in d.items():
                A[l] = A.get(l, 0) + c
        assert restrict(A) == R9[n]
        print(f"n={n}: forced heads {sum(F.values())} at 2N >= {lo} (poles up to k={kused}), other heads {sum(Pn.values())}"
              f"{' ' + str(sorted(Pn.items())) if 0 < len(Pn) < 4 else ''}; "
              f"remainder weights in forced region: {len(inreg)}; ILP heads there: {pin}  [{time.time()-t0:.0f}s]", flush=True)
    print(f"forced induction ran to n={N}; Res A_n = R9_n verified at every level")


if __name__ == "__main__":
    main()
