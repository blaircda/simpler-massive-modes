"""
The boundary identity that remains of the restriction identity once Proposition A and Lemma B are
used (pole_sum/PROOF_A_B.md, section 4).

For the Regge induction A_n = T(A_(n-1)) + E_n, the SO(9) start at spin M > mu_1 is
    s_n(M, mu) = Res_mu [ H_n(M)|_(l2<=M) - H_(n-1)(M)|_(l2<=M-1) ],   H_n(M) = sum_(N>=M) E_n(N; .).
With the heads of Conjecture C (only SO(10)-dominant classes enter here, since l2 <= M <= N), and
L_k = S_k / (1 - q^k), Proposition A and Lemma B give the start exactly, up to the term
    X(n, M, mu) = sum_k (-1)^k { [q^(n-kM)] Res_mu L_k|_(l2>M) - [q^(n-1-kM)] Res_mu L_k|_(l2>=M) },
so the restriction identity at every start with M >= 1/2 is equivalent to X(n, M, mu) = 0 for all
SO(7) weights mu with mu_1 < M.  Test (a): X = 0 for every n <= nmax; test (b): each pole separately,
Y_k(g, M, mu) = [q^g] Res_mu L_k|_(l2>M) - [q^(g-1)] Res_mu L_k|_(l2>=M) = 0 at every grade g.
Reads no data.  Usage: boundary_check.py [nmax]
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from bgg_check import untruncated  # noqa: E402


def branch(l):
    """D4 irrep (doubled, l4 signed) -> B3 irreps (doubled), by interlacing (as in lemma_b_check.py)."""
    l1, l2, l3, l4 = l
    return [(m1, m2, m3) for m1 in range(l2, l1 + 1, 2) for m2 in range(l3, l2 + 1, 2)
            for m3 in range(abs(l4), l3 + 1, 2)]


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 14
    t0 = time.time()
    S = untruncated(nmax, lambda s: None)
    G = 2 * nmax
    # by_l2[k][d][l2] = Res_{SO(7)} of L_k at doubled grade d, restricted to doubled l2
    by_l2 = {}
    for k, ser in S.items():
        tab = {}
        for d in range(G + 1):
            acc = {}
            for j in range(0, d // (2 * k) + 1):                    # L_k = S_k / (1 - q^k)
                for c, v in ser.get(d - 2 * k * j, {}).items():
                    acc[c] = acc.get(c, 0) + v
            sl = {}
            for c, v in acc.items():
                r = sl.setdefault(c[0], {})
                for mu in branch(c):
                    r[mu] = r.get(mu, 0) + v
            tab[d] = sl
        by_l2[k] = tab
    print(f"built L_k restrictions, k = 2..{max(S)} [{time.time() - t0:.0f}s]", flush=True)

    def res_from(k, d, M2, strict):
        out = {}
        if d < 0:
            return out
        for l2, r in by_l2[k].get(d, {}).items():
            if l2 > M2 or (not strict and l2 == M2):
                for mu, v in r.items():
                    out[mu] = out.get(mu, 0) + v
        return out

    # (b) per pole
    perpole_bad = {}
    for k in S:
        for d in range(G + 1):
            for M2 in range(1, G + 1):
                a = res_from(k, d, M2, True)
                b = res_from(k, d - 2, M2, False)
                for mu in set(a) | set(b):
                    if mu[0] < M2 and (mu[0] - M2) % 2 == 0 and a.get(mu, 0) != b.get(mu, 0):
                        perpole_bad.setdefault(k, []).append((d, M2, mu, a.get(mu, 0), b.get(mu, 0)))
    print("(b) per pole: " + ("Y_k = 0 for every k, grade and M" if not perpole_bad else
          "; ".join(f"k={k}: {len(v)} failures, first {v[0]}" for k, v in sorted(perpole_bad.items())[:6])), flush=True)

    # (a) total, every level
    bad = []
    for n in range(1, nmax + 1):
        for M2 in range(1, 2 * n + 1):
            X = {}
            for k in S:
                sg = 1 if k % 2 == 0 else -1
                for mu, v in res_from(k, 2 * n - k * M2, M2, True).items():
                    X[mu] = X.get(mu, 0) + sg * v
                for mu, v in res_from(k, 2 * n - 2 - k * M2, M2, False).items():
                    X[mu] = X.get(mu, 0) - sg * v
            for mu, v in X.items():
                if v and mu[0] < M2 and (mu[0] - M2) % 2 == 0:
                    bad.append((n, M2, mu, v))
    print("(a) total: " + ("X = 0 at every n <= %d" % nmax if not bad else f"{len(bad)} failures, e.g. {bad[:6]}")
          + f"  [{time.time() - t0:.0f}s]")


if __name__ == "__main__":
    main()
