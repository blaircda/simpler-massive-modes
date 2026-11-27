"""
Executed check for PROOF_POS.md sec. 7 (search for a sign-reversing involution for Cor. 4).  Reads no data.

With V_m(nu) = [chi_nu] pi sum_{k<=m/2} q^(k-1) (1-q^(s+1)) |b(m,k)|  (Cor. 4; table from vtable.py):
 (a) Support: for 2l = 1..4 and every dominant SO(6) weight nu with nu_1 <= cmax-8 of the right parity,
     Psi_l(nu) = sum_m (-1)^m q^(ml) V_m(nu) is >= 0 if nu_1 <= l (these are the edge heads) and is
     EXACTLY 0 if l < nu_1 <= cmax-8.  With cmax = 14 this range is l < nu_1 <= l + 2 for 2l >= 2 (and
     nu_1 <= 5/2 for 2l = 1): there the BGG partner lam' has l_2 = l_3 = l+1 or is singular.  For larger
     nu_1, Psi_l(nu) is non-zero and >= 0 (probe_bgg.py), so 'exactly 0' is NOT claimed beyond this range.
 (b) Groupings that keep one removed boson mode fixed: blocks of fixed k (s varies) and of fixed
     k' = k + s + 1 (k varies).  First negative block per class (rules out involutions preserving k or k').
 (c) The first grades of the spinor class, block by block (which (m,k) must be matched with which).
 (d) Tested and ruled out: F_nu(X) = sum_m (-X)^m V_m(nu) times (-X q^(1/2); q)_inf^r, r = 0..4: negatives
     left.  At G = 24, nu = (1,1,1), r = 4 left none; at G = 30 it leaves 3, so the pattern breaks.
Usage: involution_check.py G [cmax]
"""
import sys, time
import numpy as np
import vtable

G = int(sys.argv[1]) if len(sys.argv) > 1 else 24
cmax = int(sys.argv[2]) if len(sys.argv) > 2 else 14
t0 = time.time()
tab, D = vtable.build(G, cmax, cache_dir="cache")
print(f"table G={G} cmax={cmax}: {len(tab)} entries [{time.time() - t0:.0f}s]", flush=True)
sh = lambda c, d: vtable.tshift(c, d, G)


def psi(l2, nu):
    tot = np.zeros(G + 1, dtype=object)
    for m in range(2, G + 1):
        if m * l2 > G:
            break
        tot = tot + (-1) ** m * sh(vtable.V(tab, m, nu, G), m * l2)
    return tot


print("(a) support of Psi_l")
okA = True
for l2 in (1, 2, 3, 4):
    pos, zero, bad = 0, 0, []
    for nu in D:
        if nu[0] % 2 != l2 % 2:
            continue
        p = psi(l2, nu)
        if nu[0] <= l2:
            pos += 1
            if (p < 0).any():
                bad.append(("negative", nu))
        else:
            zero += 1
            if p.any():
                bad.append(("non-zero", nu, [int(x) for x in p]))
    okA &= not bad
    print(f"  2l={l2}: {pos} dominant nu all >= 0, {zero} non-dominant nu (nu_1 <= {(cmax-8)/2}) all exactly 0: {'OK' if not bad else bad[:3]}",
          flush=True)


def term(k, s, l2, nu):
    m = 2 * k + s
    c = tab.get((m, k, nu))
    if c is None:
        return None
    c = c * (-1) ** s
    t = sh(c, 2 * (k - 1)) - sh(c, 2 * (k - 1) + 2 * (s + 1))
    return (-1) ** s * sh(t, m * l2)


print("(b) groupings keeping one removed boson mode fixed")
CL = [(1, (1, 1, 1)), (1, (1, 1, -1)), (2, (0, 0, 0)), (2, (2, 0, 0)), (3, (1, 1, 1)), (3, (3, 1, 1)), (4, (0, 0, 0))]
for l2, nu in CL:
    for name, blocks in (("fixed k", lambda K: [(K, s) for s in range(0, G + 1)]),
                         ("fixed k'", lambda K: [(K - s - 1, s) for s in range(0, K - 1)])):
        first = None
        for K in range(1, G + 2):
            ts = [term(k, s, l2, nu) for k, s in blocks(K) if k >= 1]
            ts = [t for t in ts if t is not None]
            if not ts:
                continue
            tot = sum(ts)
            neg = [(d, int(x)) for d, x in enumerate(tot) if x < 0]
            if neg and first is None:
                first = (K, neg[0])
        print(f"  2l={l2} nu={nu} {name}: " + ("all blocks >= 0" if first is None else
                                             f"first negative block {first[0]} at (doubled grade, value) {first[1]}"),
              flush=True)

print("(c) spinor nu=(1,1,1), 2l=1: per-(m,k) contributions at the first grades")
for g in range(5, min(G, 15) + 1, 2):
    row = {}
    for m in range(2, G + 1):
        for k in range(1, m // 2 + 1):
            t = term(k, m - 2 * k, 1, (1, 1, 1))
            if t is not None and t[g]:
                row[(m, k)] = int(t[g])
    print(f"  doubled grade {g}: total {sum(row.values())}  {row}")

print("(d) F_nu(X) * (-X q^(1/2); q)_inf^r: negative coefficients with m + d <= G + 1")
MM = G + 2
for nu in [(1, 1, 1), (1, 1, -1), (0, 0, 0), (2, 0, 0)]:
    F = np.zeros((MM, G + 1), dtype=object)
    for m in range(2, MM):
        F[m] = (-1) ** m * vtable.V(tab, m, nu, G)
    res = []
    for r in range(0, 5):
        neg = sum(1 for m in range(MM) for d in range(G + 1) if F[m, d] < 0 and m + d <= G + 1)
        res.append(neg)
        i = 0
        while 1 + 2 * i <= G:
            e = 1 + 2 * i
            out = F.copy()
            out[1:, e:] += F[:-1, :G + 1 - e]
            F = out
            i += 1
    print(f"  nu={nu}: r=0..4 -> {res}")
print(f"RESULT: (a) {'PASS' if okA else 'FAIL'} [{time.time() - t0:.0f}s]")
