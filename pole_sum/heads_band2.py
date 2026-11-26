"""
Assessment test 2 (2026-11-10): closed-form SO(10) heads in the first TWO bands.

Conjecture under test (classes (N; lambda_8), D = n - N, g = D - N = n - 2N, h = D - 2N = n - 3N):

    E_n(N) = [ Ehat_g  -  sum_{j>=1} Phat_(h-j) ]   truncated to l_2 <= N,
                                                    for 4N >= n - 2 - c   (c = 0 is the two-pole range of S17)

    Ehat = q^2 (8_v + 8_x) (1-q^2)/det_8v(1-qg) prod_{j>=3} 1/det_8v(1-q^j g) prod_{j>=2} det_8s(1+q^j g)
    Phat = q (1-q^2)(1-q^3) det_8y(1+q^(1/2) g) / (det_8v(1-qg) det_8v(1-q^2 g))
             * prod_{j>=4} 1/det_8v(1-q^j g) * prod_{m=5/2,7/2,..} det_8s(1+q^m g)

Both are SO(8)' lifts of S17's SO(7) residues:  Res Ehat = (1+q) Qhat,  Res Phat = (1+q+q^2) Ohat.
In the first band (3N >= n-1) the Phat sum is empty and E = Ehat.
x, y in {s, c} are the two chirality conventions that the SO(7) residues do not fix.

Reads r9 data only to run the induction.  No baseline files, no stored uplifts.
"""
import os, sys, time, argparse

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "uplift_structure"))
sys.path.insert(0, os.path.join(ROOT, "so10_uplift"))
from heads_band1 import V8, S8, C8, add, decompose_D4, mul_geom, mul_bin, mul_char, ehat


def phat(G2, low):
    """Phat by doubled grade (unit q^(1/2)), weight multiplicities."""
    P = [dict() for _ in range(G2 + 1)]
    P[0][(0, 0, 0, 0)] = 1
    for j2 in [2, 4] + list(range(8, G2 + 1, 2)):
        for w in V8:
            mul_geom(P, j2, w, G2)
    mul_bin(P, 4, (0, 0, 0, 0), G2, sign=-1)
    mul_bin(P, 6, (0, 0, 0, 0), G2, sign=-1)
    for w in low:
        mul_bin(P, 1, w, G2)
    for m2 in range(5, G2 + 1, 2):
        for w in S8:
            mul_bin(P, m2, w, G2)
    return [dict()] * 2 + P[:G2 - 1]                  # overall q


def classes(d):
    out = {}
    for l8, c in d.items():
        k = l8[:3] + (abs(l8[3]),)
        out[k] = out.get(k, 0) + c
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nmax", type=int, default=24)
    ap.add_argument("--c", type=int, default=0, help="band: 4N >= n - 2 - c")
    ap.add_argument("--ground", default="s", choices=["c", "s"])
    ap.add_argument("--low", default="c", choices=["c", "s"])
    ap.add_argument("--data", default=os.path.join(ROOT, "uplift_structure", "data", "r9_to40.json"))
    args = ap.parse_args()
    t0 = time.time()
    G = (args.nmax + 2 + args.c) // 2 + 2             # g = n - 2N <= (n + 2 + c)/2
    Ec = [classes(decompose_D4(p)) for p in ehat(G, C8 if args.ground == "c" else S8)]
    G2 = 2 * ((args.nmax + 6 + 3 * args.c) // 4 + 2)  # h = n - 3N <= (n + 6 + 3c)/4
    Ph = phat(G2, C8 if args.low == "c" else S8)
    Pc = [classes(decompose_D4(p)) for p in Ph]
    assert all(c > 0 for d in Ec + Pc for c in d.values())
    print(f"ground={args.ground} low={args.low} c={args.c}: Ehat to g={G}, Phat to h={G2/2}  [{time.time()-t0:.0f}s]", flush=True)
    print("    Phat_h, h=1..3: " + " | ".join(f"h={h2/2}: " + ", ".join(f"{c}x{l}" for l, c in sorted(Pc[h2].items(), reverse=True)) for h2 in range(2, 7)))

    from regge_stress import T, load_R9, residual
    from uplift import restrict, solve_ilp, height
    N, r9, R9 = load_R9(args.data)
    N = min(N, args.nmax)
    A = {}
    tot_forced = tot_trunc_neg = 0
    for n in range(1, N + 1):
        rho = residual(r9[n], A)
        assert all(v > 0 for v in rho.values()), f"half (a) fails at n={n}"
        F, npts, nband2 = {}, 0, 0
        for twoN in range(n, 0, -1):            # N = 0 (vacuum line) is exempt
            if 2 * twoN < n - 2 - args.c:
                break
            g, h2 = n - twoN, 2 * n - 3 * twoN
            if g > G or h2 > G2:
                raise RuntimeError("series too short")
            e = dict(Ec[g]) if g >= 0 else {}
            for j2 in range(h2 - 2, -1, -2):          # X_h = sum_{j>=1} Phat_(h-j)
                for k, c in Pc[j2].items():
                    e[k] = e.get(k, 0) - c
            e = {k: c for k, c in e.items() if c and k[0] <= twoN and (k[0] - twoN) % 2 == 0}
            bad = {k: c for k, c in e.items() if c < 0}
            if bad:
                print(f"n={n}, 2N={twoN} (g={g}, h={h2/2}): Ehat - X has NEGATIVE classes after truncation: {sorted(bad.items())[:6]}")
                return
            npts += 1
            nband2 += (3 * twoN < 2 * (n - 1)) and bool(e)
            for k, c in e.items():
                F[(twoN,) + k] = F.get((twoN,) + k, 0) + c
        rest = dict(rho)
        for mu, v in restrict(F).items():
            rest[mu] = rest.get(mu, 0) - v
        neg = {mu: v for mu, v in rest.items() if v < 0}
        if neg:
            print(f"n={n}: forced heads OVERSHOOT rho_n at {len(neg)} weights, e.g. {sorted(neg.items())[:6]}")
            return
        rest = {k: v for k, v in rest.items() if v}
        inband = {mu: v for mu, v in rest.items() if 2 * mu[0] >= n - 2 - args.c}
        Pn = solve_ilp(rest, lambda l: height(l[:4]), maximize=True) if rest else {}
        if Pn is None:
            print(f"n={n}: remainder NOT liftable (forced {sum(F.values())} heads)")
            return
        pin = sum(c for l, c in Pn.items() if 2 * l[0] >= n - 2 - args.c)
        A = T(A)
        for d in (F, Pn):
            for l, c in d.items():
                A[l] = A.get(l, 0) + c
        assert restrict(A) == R9[n]
        nf = sum(F.values())
        nf2 = sum(c for l, c in F.items() if 3 * l[0] < 2 * (n - 1))
        print(f"n={n}: forced heads {nf} ({nf2} below the first band), other heads {sum(Pn.values())}; "
              f"remainder weights with 4*spin >= n-2-c: {len(inband)}; ILP heads there: {pin}  [{time.time()-t0:.0f}s]", flush=True)
    print(f"forced two-band induction ran to n={N}; Res A_n = R9_n verified at every level")


if __name__ == "__main__":
    main()
