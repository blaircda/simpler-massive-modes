"""
Review check (2026-11-29): is every untruncated pole sum G^{(n)}_N(lam') (l2' > N) a signed value, or a signed
first difference, of the Conjecture-C uplift A at DOMINANT SO(10) weights?

Claim under test (derived in REVIEW.md sec. 2.2 from Prop. 1, the GL(2) swap and Prop. 5):
  put f_n(N; lam) = [q^(n-N)] H_{N+1}(lam) (= A_n(N; lam) at dominant (N; lam)), extended to all weights by
  W(D5) antisymmetry in rho_10-shifted coordinates.  Then, since G_N = H_{N+1} - H_N,
      G^{(n)}_N(lam') = f_n(N; lam') - f_{n-1}(N-1; lam')
                      = det(w1) A_n(mu1) - det(w0) A_{n-1}(mu0),
  where mu_i + rho_10 is the dominant rearrangement of v_i = (N + 4 - [i=0], lam' + rho_8) (a singular v_i gives 0).
  Consequences:
   * on the BGG image (j-classes) v0 is singular, so  (-1)^j G = A_n(mu1):  (S') is A >= 0 at dominant weights
     with mu_2 = mu_3 (j=1), mu_3 = mu_4 (j=2), mu_4 = |mu_5| (j=3);
   * outside the image both terms are present and mu1 = mu0 + e_i, i = 1 + p (0-indexed position of N), so
     G = (-1)^i [A_n(mu0 + e_i) - A_{n-1}(mu0)]: a unit-level-step difference of A along a coordinate direction.

A_n at dominant weights is computed ONLY from the truncated heads (classes with l2 <= N'), as in Conjecture C:
  E_m(N'; lam) = delta_{N',0} delta_{lam,0} + sum_k (-1)^k mult_lam [q^(m - k N')] S_k,
  A_n(N; lam)  = sum_{N'=l2}^{N} E_{n-N+N'}(N'; lam).
G is read from ../positivity_proof/results/F46_cases.tsv.gz (computed by ../data_run/s_rule.py from the same
tables).  So the check compares the pole sum OUTSIDE the truncation with heads INSIDE it.
Input: ../../data/large/sk_tables/S46_full.json.gz (formula-built S_k tables; not a baseline file).
Usage: d5_dictionary_check.py [nmax_check] [max_cases_outside]
"""
import sys, os, gzip, json, random

HERE = os.path.dirname(os.path.abspath(__file__))
NCHK = int(sys.argv[1]) if len(sys.argv) > 1 else 46
MAXOUT = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
raw = json.load(gzip.open(os.path.join(HERE, "..", "..", "data", "large", "sk_tables", "S46_full.json.gz"), "rt"))
assert raw["delta"] is None
NMAX = raw["nmax"]
S = {int(k): {int(d): {tuple(r[:4]): int(r[4]) for r in rows} for d, rows in g.items()} for k, g in raw["S"].items()}
del raw
KS = sorted(S)

_E = {}


def head(m, twoN, c):
    """E_m(N; c), doubled spin twoN, doubled class c with c0 <= twoN."""
    key = (m, twoN, c)
    if key in _E:
        return _E[key]
    if m < 1:
        return 0
    v = 1 if (twoN == 0 and c == (0, 0, 0, 0)) else 0
    for k in KS:
        D2 = 2 * m - k * twoN
        if D2 < 0:
            break
        assert D2 <= 2 * NMAX
        v += (1 if k % 2 == 0 else -1) * S[k].get(D2, {}).get(c, 0)
    _E[key] = v
    return v


def A(n, twoN, c):
    """A_n(N; c) at a dominant class (c0 <= twoN, same parity)."""
    assert c[0] <= twoN and (twoN - c[0]) % 2 == 0
    return sum(head(n - (twoN - t) // 2, t, c) for t in range(c[0], twoN + 1, 2))


RHO = (8, 6, 4, 2, 0)            # doubled rho_10


def dominant(v):
    """Doubled D5 vector v -> (det w, doubled dominant weight) or None if singular."""
    a = [abs(x) for x in v]
    if len(set(a)) < 5 or (a.count(0) > 0 and False):
        return None
    order = sorted(range(5), key=lambda i: -a[i])
    s = sorted(a, reverse=True)
    neg = sum(1 for x in v if x < 0)
    if neg % 2 == 1:
        if s[4] == 0:
            pass
        s[4] = -s[4]
    # parity of the permutation 'order'
    perm, sgn, seen = order, 1, [False] * 5
    for i in range(5):
        if not seen[i]:
            j, L = i, 0
            while not seen[j]:
                seen[j] = True
                j = perm[j]
                L += 1
            if L % 2 == 0:
                sgn = -sgn
    mu = tuple(s[i] - RHO[i] for i in range(5))
    return sgn, mu


def f(n, twoN, c):
    """f_n at an arbitrary (N; c): det(w) A_n(dominant) or 0 if singular / negative spin."""
    if n < 1:
        return 0
    v = (twoN + 8,) + (c[0] + 6, c[1] + 4, c[2] + 2, c[3])
    d = dominant(v)
    if d is None:
        return 0
    sgn, mu = d
    return sgn * A(n, mu[0], mu[1:])


def jclass(twoN, c):
    x = twoN + 6
    y = (c[0] + 6, c[1] + 4, c[2] + 2, c[3])
    for j in (1, 2, 3):
        if abs(y[j]) == x:
            return j
    return 0


def pch(twoN, c):
    x = twoN + 6
    y = (c[1] + 4, c[2] + 2, c[3])
    return sum(1 for t in y if abs(t) > x)


img = {"n": 0, "bad": 0}
out = {}
outside = []
by_j = {}
for line in gzip.open(os.path.join(HERE, "..", "positivity_proof", "results", "F46_cases.tsv.gz"), "rt"):
    n, twoN, c0, c1, c2, c3, G, _ = map(int, line.split())
    if n > NCHK:
        continue
    c = (c0, c1, c2, c3)
    j = jclass(twoN, c)
    if j:
        pred = f(n, twoN, c) - f(n - 1, twoN - 2, c) if twoN >= 2 else f(n, twoN, c)
        # on the image v0 is singular, so pred = f_n(v1) alone; check that too
        alone = f(n, twoN, c)
        img["n"] += 1
        ok = (pred == G and alone == G)
        if not ok:
            img["bad"] += 1
            if img["bad"] <= 8:
                print("IMAGE MISMATCH", n, twoN, c, "j", j, "G", G, "pred", pred, "alone", alone)
        by_j.setdefault((twoN > 0, j), [0, 0])
        by_j[(twoN > 0, j)][0] += 1
        by_j[(twoN > 0, j)][1] += (not ok)
    else:
        outside.append((n, twoN, c, G))

print(f"d5_dictionary_check: S_k tables nmax={NMAX}; cases with n <= {NCHK}")
print(f"(a) BGG image: G == det(w1) A_n(mu1) on {img['n'] - img['bad']}/{img['n']} cases")
for key in sorted(by_j):
    print(f"    {'2N>=1' if key[0] else 'N=0  '} j={key[1]}: {by_j[key][0] - by_j[key][1]}/{by_j[key][0]}")

random.seed(1)
samp = outside if len(outside) <= MAXOUT else random.sample(outside, MAXOUT)
bad = 0
stats = {}
for n, twoN, c, G in samp:
    if twoN == 0:
        pred = f(n, 0, c) - f(n - 1, -2, c)   # N-1 = -1: v0 = (6, ...)
    else:
        pred = f(n, twoN, c) - f(n - 1, twoN - 2, c)
    p = pch(twoN, c)
    st = stats.setdefault((twoN > 0, p), [0, 0])
    st[0] += 1
    if pred != G:
        bad += 1
        st[1] += 1
        if bad <= 8:
            print("OUTSIDE MISMATCH", n, twoN, c, "G", G, "pred", pred)
print(f"(b) outside the image (sample of {len(samp)} of {len(outside)}): "
      f"G == f_n(N;lam') - f_(n-1)(N-1;lam') on {len(samp) - bad}/{len(samp)}")
for key in sorted(stats):
    print(f"    {'2N>=1' if key[0] else 'N=0  '} p={key[1]}: {stats[key][0] - stats[key][1]}/{stats[key][0]}")
print(f"head cache size {len(_E)}")
