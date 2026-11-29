"""
The E_1 page of the Fl(1,2;V) -> P(V) Leray spectral sequence (bigraded.py) is the Regge-pole expansion.

Column a of bigraded.py (z-line = e_a) has Euler characteristic
    chi_a = q^((a-1)(l+1)) [lambda] hatS_a,          hatS_a = S_a / (1 - q^(a-1)),  hatS_1 = Z_8,
because sum_b O(a,b) = q^(a-1) sum_m q^(ml) a_{m,a} = (-1)^(a+1) q^((a-1)(l+1)) [lambda] hatS_a by Lemma Z2
(PROOF_POS Prop. 2 proof).  So "fibre vanishing + E_1 concentrated at a = 1" for the edge head H_{l+1} is the
statement that the Regge-pole series  H_j = hatS_1 - q^j hatS_2 + q^(2j) hatS_3 - ...  (Prop. 1, j = l+1) is the
Euler characteristic of a complex  hatS_1 <- q^j hatS_2 <- q^(2j) hatS_3 <- ...  exact except at the start, i.e.
    T_K(j) = sum_{k>=K} (-1)^(k-K) q^((k-1)j) [lambda] hatS_k  >= 0     for every K >= 2.            (RT)
(RT) at j = N+1 for all N >= l_2 is the analogous statement for every A_n = [q^(n-N)] H_{N+1} (Prop. 1(3)).

(1) Consistency: chi_a from the residue route (../positivity_proof/vtable.py cache, Lemma 7.0) equals
    q^((a-1)(l+1)) hatS_a from the S_k class tables, for edge classes 2l <= 4, nu_1 <= 3, doubled grade <= 30.
(2) (RT) for every class (l2; nu) with nu_1 <= l2 in the S_k tables, every N >= l2 (2N = c0 mod 2), every level
    n <= nmax, all K >= 2.  Reports failures, the tightest ratio T_2 / (q^j hatS_2) per family, and the edge
    tight classes in detail.
Input: ../../data/large/sk_tables/S46_full.json.gz (full-ball S_k class tables written by
../data_run/s_rule.py via ../data_run/sk_stream.py, which reads no data).  Not a baseline file.
Usage: regge_tails.py [table]
"""
import sys, os, gzip, json
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "..", "data", "large", "sk_tables",
                                                         "S46_full.json.gz")
raw = json.load(gzip.open(path, "rt"))
assert raw["delta"] is None and raw["twoNmin"] == 0
NMAX = raw["nmax"]
# S[k][D2][c] with c = (c0, c1, c2, c3) doubled
S = {}
for k, g in raw["S"].items():
    S[int(k)] = {int(d): {tuple(r[:4]): int(r[4]) for r in rows} for d, rows in g.items()}
del raw
KS = sorted(S)
maxD = {k: max(S[k]) if S[k] else -1 for k in KS}
print(f"regge_tails.py: S_k tables k = {KS[0]}..{KS[-1]}, nmax = {NMAX}; max D2 per k (first 6):",
      {k: maxD[k] for k in KS[:6]})


def hatS(k, c, P2):
    """[q^(P2/2)] hatS_k(c), P2 doubled.  None if beyond the table's exact range."""
    tot = 0
    i = 0
    while True:
        D2 = P2 - 2 * i * (k - 1)
        if D2 < 0:
            break
        if D2 > 2 * NMAX:
            return None
        tot += S[k].get(D2, {}).get(c, 0)
        i += 1
    return tot


# ---------- (1) consistency with the residue route -------------------------------------------------------
def check_columns():
    sys.path.insert(0, os.path.join(HERE, "..", "positivity_proof"))
    import vtable
    cdir = os.path.join(HERE, "..", "positivity_proof", "cache")
    G = 30
    tab, D = vtable.build(G, 14, cache_dir=cdir)
    sh = lambda c, d: vtable.tshift(c, d, G)
    ncmp = nbad = 0
    for l2 in (1, 2, 3, 4):
        for nu in D:
            if nu[0] % 2 != l2 % 2 or nu[0] > l2:
                continue
            cols = defaultdict(lambda: [0] * (G + 1))
            for (m, k, nn), ser in tab.items():
                if nn != nu or m * l2 > G:
                    continue
                kk = m + 1 - k
                A = sh(ser, m * l2 + 2 * (k - 1))       # O(k,k') signed
                B = -sh(ser, m * l2 + 2 * (kk - 1))     # O(k',k) signed
                for d in range(G + 1):
                    cols[k][d] += int(A[d])
                    cols[kk][d] += int(B[d])
            c = (l2,) + tuple(nu)
            for a, ser in cols.items():
                if a < 2:
                    continue
                for d in range(G + 1):
                    # residue route: sum_b O(a,b) = (-1)^(a+1) chi_a; chi_a at head grade d (doubled, = 2(n-N))
                    resid = (-1) ** (a + 1) * ser[d]
                    P2 = d - (a - 1) * (l2 + 2)          # q^((a-1)(l+1)): doubled shift (a-1)(2l+2)
                    if P2 < 0:
                        val = 0
                    else:
                        val = hatS(a, c, P2)
                        if val is None:
                            continue
                    # the residue route is exact only for m*l2 <= G: column a needs every m >= a with
                    # m*l2 <= d; terms with m*l2 > G are absent from the table but also have grade > G.
                    ncmp += 1
                    if val != resid:
                        nbad += 1
                        if nbad <= 5:
                            print("   column mismatch", l2, nu, a, d, resid, val)
    print(f"(1) column Euler characteristic (residue route) == q^((a-1)(l+1)) hatS_a (S_k tables): "
          f"{ncmp - nbad}/{ncmp} agree")


# ---------- (2) (RT) ----------------------------------------------------------------------------------------
def classes():
    cs = set()
    for k in KS:
        for d, cl in S[k].items():
            cs.update(cl.keys())
    return sorted(c for c in cs if abs(c[1]) <= c[0] and c[1] >= c[2] >= abs(c[3]))


def run_rt():
    cs = classes()
    ntest = nfail = 0
    fails = []
    tight = {}     # (c, twoN - c0) -> min over n of T_2 / (q^j hatS_2) among n with hatS_2 term > 0
    detail = {}
    for c in cs:
        c0 = c[0]
        for twoN in range(c0, 2 * NMAX + 1, 2):
            j2 = twoN + 2                                   # doubled j = 2(N+1)
            for n2 in range(twoN + twoN % 2, 2 * NMAX + 1, 2):   # integer levels n, n - N >= 0
                p2 = n2 - twoN                               # doubled grade of the head series
                terms = []
                exact = True
                for k in KS:
                    P2 = p2 - (k - 1) * j2
                    if P2 < 0:
                        break
                    v = hatS(k, c, P2)
                    if v is None:
                        exact = False
                        break
                    terms.append((k, v))
                if not exact or not terms:
                    continue
                vals = [v for k, v in terms]
                if not any(vals):
                    continue
                ntest += 1
                t = 0
                bad = []
                Ts = {}
                for k, v in reversed(terms):
                    t = v - t
                    Ts[k] = t
                    if t < 0:
                        bad.append(k)
                if bad:
                    nfail += 1
                    if len(fails) < 20:
                        fails.append((c, twoN, n2 // 2, sorted(bad), vals))
                if terms[0][1] > 0:
                    key = (c, twoN - c0)
                    r = Ts[2] / terms[0][1]
                    if key not in tight or r < tight[key][0]:
                        tight[key] = (r, n2 / 2)
                if twoN == c0 and c in ((1, 1, 1, 1), (1, 1, 1, -1), (2, 0, 0, 0), (2, 2, 0, 0)):
                    detail.setdefault(c, []).append((n2 / 2, vals[:12], Ts[2]))
    print(f"(2) (RT) T_K >= 0 for all K >= 2: {ntest} (class, N, n) tests, {nfail} failures")
    for f in fails:
        print("   FAIL", f)
    worst = sorted(tight.items(), key=lambda t: t[1][0])[:12]
    print("   tightest T_2 / (q^j hatS_2)  [(class doubled, 2(N-l)): (ratio, n)]:")
    for key, v in worst:
        print("     ", key, (round(v[0], 4), v[1]))
    for c, rows in detail.items():
        print(f"   edge class {c}: n, [q^j..hatS_k terms k=2..], T_2  (last 4 levels)")
        for r in rows[-4:]:
            print("     ", r)





def margins(cs_sel, twoN_off=0, every=4):
    """min over K >= 2 of T_K / (q^((K-1)j) hatS_K) per level, for selected classes (edge if twoN_off = 0)."""
    print(f"(3) margins min_K T_K/tau_K (and argmin K), 2(N-l) = {twoN_off}:")
    for c in cs_sel:
        twoN = c[0] + twoN_off
        j2 = twoN + 2
        out = []
        for n2 in range(twoN + twoN % 2, 2 * NMAX + 1, 2):   # integer levels n
            p2 = n2 - twoN
            terms = []
            for k in KS:
                P2 = p2 - (k - 1) * j2
                if P2 < 0:
                    break
                v = hatS(k, c, P2)
                if v is None:
                    terms = None
                    break
                terms.append((k, v))
            if not terms:
                continue
            t, best = 0, None
            for k, v in reversed(terms):
                t = v - t
                if v > 0:
                    r = t / v
                    if best is None or r < best[0]:
                        best = (round(r, 3), k)
            if best and (n2 // 2) % every == 0:
                out.append((n2 // 2, best))
        print("   ", c, out)


if __name__ == "__main__":
    check_columns()
    run_rt()
    margins([(0, 0, 0, 0), (1, 1, 1, 1), (1, 1, 1, -1), (2, 0, 0, 0), (2, 2, 2, 2), (3, 1, 1, 1), (4, 0, 0, 0)])
    margins([(0, 0, 0, 0), (1, 1, 1, 1), (2, 0, 0, 0)], twoN_off=2)
