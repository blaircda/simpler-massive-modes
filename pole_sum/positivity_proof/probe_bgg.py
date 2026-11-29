"""Psi_l(nu) = sum_m (-1)^m q^(ml) V_m(nu) at non-dominant nu (nu_1 > l), against the parabolic-BGG
prediction Psi_l(nu) = det(w) G_l(lam'), lam' = dom((l,nu)+rho) - rho, det(w) = parity of the sorting
permutation = (-1)^j (docstring corrected 2026-11-29; it used to say -G_l, the code always used det(w)), G_N(lam) the untruncated pole sum from
the scan's S_k cache (exact region only).  Small grade, larger nu.  No data."""
import itertools, sys
import numpy as np
import vtable, explore_load as L
G = int(sys.argv[1]) if len(sys.argv) > 1 else 18
cmax = int(sys.argv[2]) if len(sys.argv) > 2 else 18
tab, D = vtable.build(G, cmax, cache_dir="cache")
nmax, S = L.load(70)
RHO8 = (6, 4, 2, 0)          # doubled rho of D4


def dom8(v):
    """dominant D4 rearrangement (doubled) and sign, None if singular."""
    a = sorted([abs(x) for x in v], reverse=True)
    if len(set(a)) < 4:
        return None
    neg = sum(1 for x in v if x < 0)
    perm = sorted(range(4), key=lambda i: -abs(v[i]))
    p = list(perm); sg = 1
    for i in range(4):
        while p[i] != i:
            j = p[i]; p[i], p[j] = p[j], p[i]; sg = -sg
    if neg % 2:
        if a[3] == 0:
            return None
        a[3] = -a[3]
    return tuple(a), sg


def GN(twoN, lam, D2):
    """untruncated pole sum at depth D2 = 2n - 2N (doubled): sum_k (-1)^k S_k(lam)[D2 - (k-1) 2N]."""
    n2 = D2 + twoN
    tot = 0
    for k, ser in S.items():
        d = n2 - k * twoN
        if d < 0:
            continue
        assert lam[0] <= (2 * nmax - d) // k, "outside cache region"
        tot += (-1) ** k * ser.get(d, {}).get(lam, 0)
    return tot


ok = True
cnt = 0
for l2 in (1, 2, 3):
    for nu in D:
        if nu[0] % 2 != l2 % 2 or nu[0] <= l2:
            continue
        psi = np.zeros(G + 1, dtype=object)
        for m in range(2, G + 1):
            if m * l2 > G:
                break
            psi = psi + (-1) ** m * vtable.tshift(vtable.V(tab, m, nu, G), m * l2, G)
        r = dom8((l2 + RHO8[0], nu[0] + RHO8[1], nu[1] + RHO8[2], nu[2] + RHO8[3]))
        pred = np.zeros(G + 1, dtype=object)
        if r is not None:
            dom, sg = r
            lam = tuple(dom[i] - RHO8[i] for i in range(4))
            for D2 in range(G + 1):
                pred[D2] = sg * GN(l2, lam, D2)
        good = all(int(a) == int(b) for a, b in zip(psi, pred))
        ok &= good
        cnt += 1
        if psi.any() or not good:
            print(f"2l={l2} nu={nu} lam'={lam if r else 'singular'}: {'agree' if good else 'DISAGREE'}; "
                  f"Psi={list(map(int, psi))} pred={list(map(int, pred))}", flush=True)
print(f"{cnt} non-dominant (l, nu) checked to doubled grade {G}: {'all agree with BGG' if ok else 'DISAGREEMENT'}")
