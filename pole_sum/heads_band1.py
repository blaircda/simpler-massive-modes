"""
Assessment test 1 (2026-11-10): closed-form SO(10) heads in the upper band.

Claim under test.  With heads E_n of the Regge induction A_n = T(A_{n-1}) + E_n,
written as SO(10) classes (N; lambda_8), lambda_8 an SO(8)' irrep,

    E_n(N; lambda_8) = mult_{lambda_8} [q^(n-2N)] Ehat     for 3N >= n-1-band_extra,

    Ehat = q^2 (8_v + 8_x) * (1-q^2)/det_8v(1-q g)
               * prod_{j>=3} 1/det_8v(1-q^j g) * prod_{j>=2} det_8s(1+q^j g).

Ehat is derived from S18's Qhat only:  Res_{SO(8)->SO(7)} Ehat = (1+q) Qhat.  The chirality x of the
ground-state spinor (--ground) is not fixed by the SO(7) residue; this test passes for both, and
heads_band2.py selects x = s (the chirality of the oscillators).
This script reads r9 data only to run the induction; Ehat is built from the
formula above.  No baseline files, no stored uplifts.

Tests:
  (1) Res Ehat_g = [q^g](1+q)Qhat  (SO(7) characters, weight by weight).
  (2) forced induction: at each level n, put the in-band heads equal to Ehat,
      subtract their restriction from rho_n, require the remainder >= 0, report
      whether the remainder has any support at in-band spins, lift the remainder
      by ILP (max-height), verify Res A_n = R9_n.
"""
import os, sys, time, argparse

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "uplift_structure"))
sys.path.insert(0, os.path.join(ROOT, "so10_uplift"))

V8 = [tuple(s * 2 if i == k else 0 for i in range(4)) for k in range(4) for s in (1, -1)]
SP = [(a, b, c, d) for a in (1, -1) for b in (1, -1) for c in (1, -1) for d in (1, -1)]
S8 = [w for w in SP if sum(1 for t in w if t < 0) % 2 == 0]
C8 = [w for w in SP if sum(1 for t in w if t < 0) % 2 == 1]
ROOTS = [tuple((2 if k == i else 0) + (s * 2 if k == j else 0) for k in range(4))
         for i in range(4) for j in range(i + 1, 4) for s in (1, -1)]


def add(w, v): return tuple(a + b for a, b in zip(w, v))
def sub(w, v): return tuple(a - b for a, b in zip(w, v))


def mul_geom(P, j, w, G):          # times 1/(1 - q^j x^w)
    for g in range(j, G + 1):
        src, dst = P[g - j], P[g]
        for v, c in list(src.items()):
            u = add(v, w)
            dst[u] = dst.get(u, 0) + c


def mul_bin(P, j, w, G, sign=1):   # times (1 + sign q^j x^w)
    for g in range(G, j - 1, -1):
        src, dst = P[g - j], P[g]
        for v, c in list(src.items()):
            u = add(v, w)
            dst[u] = dst.get(u, 0) + sign * c


def mul_char(P, chars, G):         # times sum_j q^j chars[j] (chars: {j: [weights]})
    out = [dict() for _ in range(G + 1)]
    for j, ws in chars.items():
        for g in range(j, G + 1):
            for v, c in P[g - j].items():
                for w in ws:
                    u = add(v, w)
                    out[g][u] = out[g].get(u, 0) + c
    return out


def ehat(G, ground_spinor):
    """Weight multiplicities of Ehat by grade, doubled SO(8) weights."""
    P = [dict() for _ in range(G + 1)]
    P[0][(0, 0, 0, 0)] = 1
    for w in V8:
        mul_geom(P, 1, w, G)
    mul_bin(P, 2, (0, 0, 0, 0), G, sign=-1)          # (1 - q^2): null cone at level 1
    for j in range(3, G + 1):
        for w in V8:
            mul_geom(P, j, w, G)
    for j in range(2, G + 1):
        for w in S8:
            mul_bin(P, j, w, G)
    P = mul_char(P, {2: V8 + ground_spinor}, G)      # q^2 (8_v + 8_x)
    return P


def is_dom_D4(x): return x[0] >= x[1] >= x[2] >= abs(x[3])


def decompose_D4(ch):
    """Irrep multiplicities of a W(D4)-invariant character {weight: mult}."""
    P = dict(ch)
    for a in ROOTS:                                    # times prod (1 - x^-alpha)
        Q = dict(P)
        for v, c in P.items():
            u = sub(v, a)
            Q[u] = Q.get(u, 0) - c
        P = Q
    return {v: c for v, c in P.items() if c and is_dom_D4(v)}


def res_to_so7(ch):
    """SO(8) -> SO(7) restriction on the level of torus characters: drop coordinate 4."""
    out = {}
    for v, c in ch.items():
        out[v[:3]] = out.get(v[:3], 0) + c
    return out


def qhat_so7(G):
    """(1+q) Qhat as SO(7) torus characters by grade; Qhat from S18's Fock form."""
    V7 = [tuple(s * 2 if i == k else 0 for i in range(3)) for k in range(3) for s in (1, -1)] + [(0, 0, 0)]
    S7 = [(a, b, c) for a in (1, -1) for b in (1, -1) for c in (1, -1)]
    P = [dict() for _ in range(G + 1)]
    P[0][(0, 0, 0)] = 1

    def geom(j, w):
        for g in range(j, G + 1):
            for v, c in list(P[g - j].items()):
                u = add(v, w); P[g][u] = P[g].get(u, 0) + c

    def binm(j, w):
        for g in range(G, j - 1, -1):
            for v, c in list(P[g - j].items()):
                u = add(v, w); P[g][u] = P[g].get(u, 0) + c
    for w in V7: geom(1, w)
    for j in range(3, G + 1):
        geom(j, (0, 0, 0))
        for w in V7: geom(j, w)
    for j in range(2, G + 1):
        for w in S7: binm(j, w)
    binm(1, (0, 0, 0))                                  # (1 + q)
    out = [dict() for _ in range(G + 1)]
    for g in range(2, G + 1):                           # q^2 (1 + 7 + 8)
        for v, c in P[g - 2].items():
            for w in V7 + [(0, 0, 0)] + S7:
                u = add(v, w); out[g][u] = out[g].get(u, 0) + c
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nmax", type=int, default=40)
    ap.add_argument("--extra", type=int, default=0, help="extend the band: n >= 3g-2-extra")
    ap.add_argument("--ground", default="s", choices=["c", "s"])
    ap.add_argument("--data", default=os.path.join(ROOT, "uplift_structure", "data", "r9_to40.json"))
    args = ap.parse_args()
    t0 = time.time()
    G = (args.nmax + 2 + args.extra) // 3 + 1
    P = ehat(G, C8 if args.ground == "c" else S8)
    Q7 = qhat_so7(G)
    ok = all({k: v for k, v in res_to_so7(P[g]).items() if v} == {k: v for k, v in Q7[g].items() if v}
             for g in range(G + 1))
    print(f"(1) Res_(8->7) Ehat_g == [q^g](1+q)Qhat for g <= {G}: {ok}", flush=True)
    E8 = [decompose_D4(P[g]) for g in range(G + 1)]
    assert all(c > 0 for d in E8 for c in d.values())
    for g in range(2, min(G, 6) + 1):
        print(f"    Ehat_{g}: " + ", ".join(f"{c}x{l}" for l, c in sorted(E8[g].items(), reverse=True)))
    print(f"    |Ehat_g| (irreps): {[sum(d.values()) for d in E8]}  [{time.time()-t0:.0f}s]", flush=True)

    from regge_stress import T, load_R9, residual
    from uplift import restrict, solve_ilp, height
    N, r9, R9 = load_R9(args.data)
    N = min(N, args.nmax)
    A = {}
    for n in range(1, N + 1):
        rho = residual(r9[n], A)
        assert all(v > 0 for v in rho.values()), f"half (a) fails at n={n}"
        F = {}
        for g in range(2, G + 1):
            if n < 3 * g - 2 - args.extra or n - g < 0:
                continue
            twoN = n - g
            for l8, c in E8[g].items():
                if (l8[0] - twoN) % 2:           # tensor classes need integer N, spinors half-integer
                    continue
                assert l8[0] <= twoN, (n, g, l8)
                lam = (twoN,) + l8[:3] + (abs(l8[3]),)
                F[lam] = F.get(lam, 0) + c
        rest = dict(rho)
        for mu, v in restrict(F).items():
            rest[mu] = rest.get(mu, 0) - v
        neg = {mu: v for mu, v in rest.items() if v < 0}
        if neg:
            print(f"n={n}: forced in-band heads OVERSHOOT rho_n at {len(neg)} weights, e.g. {sorted(neg.items())[:5]}")
            return
        rest = {k: v for k, v in rest.items() if v}
        band2 = min((n - g for g in range(2, G + 1) if n >= 3 * g - 2 - args.extra and n - g >= 0), default=None)
        inband = {mu: v for mu, v in rest.items() if 3 * mu[0] >= 2 * (n - 1)}
        Pn = solve_ilp(rest, lambda l: height(l[:4]), maximize=True) if rest else {}
        if Pn is None:
            print(f"n={n}: remainder NOT liftable (forced {sum(F.values())} heads)")
            return
        pin = sum(c for l, c in Pn.items() if 3 * l[0] >= 2 * (n - 1))
        A = T(A)
        for d in (F, Pn):
            for l, c in d.items():
                A[l] = A.get(l, 0) + c
        assert restrict(A) == R9[n]
        print(f"n={n}: forced in-band heads {sum(F.values())}, other heads {sum(Pn.values())}; "
              f"remainder weights at spin >= (n-1)/3: {len(inband)}; ILP heads at l1 >= (n-1)/3: {pin}  "
              f"[{time.time()-t0:.0f}s]", flush=True)
    print(f"forced induction ran to n={N}; Res A_n = R9_n verified at every level")


if __name__ == "__main__":
    main()
