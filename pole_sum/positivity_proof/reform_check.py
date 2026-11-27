"""
Executed check of Proposition 1 of PROOF_POS.md (the H-reformulation).  Reads no data.

    H_j(lam) := Z_8(lam) - sum_{k>=2} (-1)^k q^((k-1) j) S_k(lam) / (1 - q^(k-1))      (j in l_2 + Z)

Claims checked, for every class lam = (l2,l3,l4,l5) (signed and merged), every n <= NMAX:
  (Z)  H_{l2}(lam) = delta_{lam,0} q/(1-q)        [consistency: independent Z_8 vs the scan's S_k cache]
  (A)  A_n(N; lam) = [q^(n-N)] H_{N+1}(lam)        for every N >= l2, singlet included, where A_n is the
       Regge induction A_n = T(A_{n-1}) + E_n with the heads of the pole sum (scan.level) + singlet line.
  (E)  hence E_n(N; lam) = [q^(n-N)] (H_{N+1} - H_N)(lam), with H_{l2} replaced by 0.
Also reports the minimum of A over each level (existence needs only A >= 0) and how much slack A has over E.

Z_8 = q prod_{j>=2} 1/det_8v(1 - q^j g) prod_{i>=1} det_8s(1 + q^(i+1/2) g) is built independently with the
dominant-weight recurrences of ../sk_fast.py (imported unmodified, only its Builder primitives).
Usage: reform_check.py NMAX  (NMAX <= 40 uses cache S40; up to 70 with S70 but Z_8 build is slower)
"""
import os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "positivity_scan"))
sys.path.insert(0, os.path.dirname(HERE))
import sk_fast  # noqa
import scan  # noqa
import explore_load as L  # noqa

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 30
t0 = time.time()
cache_n = 40 if NMAX <= 40 else 70
_, S = L.load(cache_n)            # signed classes
G = 2 * NMAX                      # doubled grade needed for Z_8
B = sk_fast.Builder(G, log=lambda s: None)
T = B.T
F = [T.zeros() for _ in range(G + 1)]
F[0][T.index[(0, 0, 0, 0)]] = 1
for j in range(2, G // 2 + 1):
    B.boson_inv(F, 2 * j, G)
a = 3
while a <= G:
    B.fermion(F, a, "s", G)
    a += 2
Z8 = {}
for d in range(G + 1):
    if d + 2 > G:
        break
    irr = T.decompose(F[d])
    for i in np.nonzero(irr[:T.size])[0]:
        w = tuple(int(x) for x in T.W[i])
        v = int(irr[i])
        assert v > 0
        Z8.setdefault(w, {})[d + 2] = v          # offset q^1 = doubled 2
print(f"Z_8 built to doubled grade {G}: {len(Z8)} classes [{time.time()-t0:.0f}s]", flush=True)


def Shat(k, lam, G):
    """S_k(lam)/(1-q^(k-1)) as dict doubled grade -> value, up to G."""
    ser = [S[k].get(d, {}).get(lam, 0) for d in range(G + 1)] if k in S else [0] * (G + 1)
    for d in range(2 * (k - 1), G + 1):
        ser[d] += ser[d - 2 * (k - 1)]
    return ser


def H(twoj, lam, G):
    """H_j(lam) up to doubled grade G (twoj = 2j)."""
    out = [Z8.get(lam, {}).get(d, 0) for d in range(G + 1)]
    for k in S:
        sh = (k - 1) * twoj
        if sh > G:
            continue
        sh_ser = Shat(k, lam, G - sh)
        sg = 1 if k % 2 == 0 else -1
        for d in range(G + 1 - sh):
            out[d + sh] -= sg * sh_ser[d]
    return out


# (Z) consistency on every class present at low grade
bad = 0
nZ = 0
for lam in set(Z8) | {c for k in S for g in S[k].values() for c in g}:
    if lam[0] > NMAX:              # region of the cache: classes with large l2 are truncated there
        continue
    Gc = G - 2 * lam[0]            # S_k cache keeps doubled l2 <= (2 nmax - d)/k; be conservative
    if Gc < 0:
        continue
    h = H(lam[0], lam, min(Gc, G))
    ref = [0] * len(h)
    if lam == (0, 0, 0, 0):
        ref = [1 if (d % 2 == 0 and d >= 2) else 0 for d in range(len(h))]
    nZ += 1
    if h != ref:
        bad += 1
        if bad <= 5:
            print("  (Z) mismatch", lam, [x - y for x, y in zip(h, ref) if x != y][:6])
print(f"(Z) on {nZ} classes: {'OK' if bad == 0 else str(bad) + ' MISMATCHES'} [{time.time()-t0:.0f}s]", flush=True)

# (A) the Regge induction against H_{N+1}
A = {}
worstA = {}
nA = 0
badA = 0
Hcache = {}
for n in range(1, NMAX + 1):
    Fl, _ = scan.level(S, n)
    E = {c: t for c, (t, _) in Fl.items() if t}
    s, _ = scan.singlet(S, n)
    if s:
        E[(0, 0, 0, 0, 0)] = s
    An = {}
    for c, m in A.items():
        c2 = (c[0] + 2,) + c[1:]
        An[c2] = An.get(c2, 0) + m
    for c, m in E.items():
        An[c] = An.get(c, 0) + m
    A = {c: m for c, m in An.items() if m}
    # every class (N; lam) with N >= l2 and a non-zero H coefficient must match
    for c in set(A):
        twoN, lam = c[0], c[1:]
        D2 = 2 * n - twoN
        key = (twoN + 2, lam)
        if key not in Hcache:
            Hcache[key] = H(twoN + 2, lam, G)
        h = Hcache[key][D2] if D2 <= G else None
        nA += 1
        if h != A[c]:
            badA += 1
            if badA <= 5:
                print("  (A) mismatch", n, c, A[c], h)
    # converse: every non-zero [q^(n-N)] H_(N+1)(lam) must be a class of A_n
    for lam in Z8:
        for twoN in range(lam[0], 2 * n + 1, 2):
            if (twoN,) + lam in A:
                continue
            key = (twoN + 2, lam)
            if key not in Hcache:
                Hcache[key] = H(twoN + 2, lam, G)
            D2 = 2 * n - twoN
            if D2 <= G and Hcache[key][D2] != 0:
                badA += 1
                if badA <= 5:
                    print("  (A) converse mismatch", n, (twoN,) + lam, Hcache[key][D2])
    mn = min(A.values()) if A else None
    worstA[n] = mn
print(f"(A) A_n(N;lam) = [q^(n-N)] H_(N+1)(lam): {nA} (n, class) entries, "
      f"{'all equal' if badA == 0 else str(badA) + ' MISMATCHES'} [{time.time()-t0:.0f}s]")
print("min A_n per level:", worstA)
print("RESULT:", "PASS" if bad == 0 and badA == 0 else "FAIL")
