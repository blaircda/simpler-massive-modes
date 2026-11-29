"""
Regge complexes  R(lambda, j):   hatS_1 <- q^j hatS_2 <- q^(2j) hatS_3 <- ...   (degree k-1 for hatS_k),
Euler characteristic H_j(lambda) (PROOF_POS Prop. 1).  This is the E_1 page of the Fl(1,2;V) -> P(V) Leray
spectral sequence (bigraded.py, regge_tails.py).  hatS_1 = Z_8 is NOT read from anywhere: for l_2 > 0 it is
obtained from Theorem Z, hatS_1 = sum_{k>=2} (-1)^k q^((k-1) l_2) hatS_k (PROOF_Z.md, proved).

For each class lambda (l_2 > 0) of the S_k tables and each j (j = l_2 mod 1, 1/2 <= j <= l_2 + 3), at every
doubled grade of H_j where the tables are exact, list the degrees d0 in which R(lambda, j) could have ALL its
cohomology (rank inequalities, as in profile.py).  Expected:
   j >= l_2 + 1 (A_n = [q^(n-N)] H_{N+1}, N = j-1 >= l_2): d0 = 0  (existence / head positivity);
   j  = l_2      (Theorem Z, H_{l_2} = 0): the complex can be exact;
   j <  l_2, lambda in the BGG image I_{j-1} (Prop. 5): Psi_{j-1}(nu) = det(w) H_j(lambda) >= 0 by (S'), so the
                 cohomology should sit in one degree of parity det(w) = (-1)^p, p = position of j+2 in the
                 dominant weight lambda + rho_8 (p = 1: l_3 = j; 2: l_4 = j+1; 3: |l_5| = j+2);
   j <  l_2, lambda not in I_{j-1}: no prediction (recorded).
Input: ../../data/large/sk_tables/S46_full.json.gz (written by ../data_run/s_rule.py / sk_stream.py, which read
no data).  Usage: regge_complex.py [table]
"""
import sys, os, gzip, json
from collections import defaultdict, Counter

HERE = os.path.dirname(os.path.abspath(__file__))
path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "..", "data", "large", "sk_tables",
                                                         "S46_full.json.gz")
raw = json.load(gzip.open(path, "rt"))
assert raw["delta"] is None and raw["twoNmin"] == 0
NMAX = raw["nmax"]
S = {int(k): {int(d): {tuple(r[:4]): int(r[4]) for r in rows} for d, rows in g.items()}
     for k, g in raw["S"].items()}
del raw
KS = sorted(S)


def hatS(k, c, P2):
    if P2 < 0:
        return 0
    tot, i = 0, 0
    while True:
        D2 = P2 - 2 * i * (k - 1)
        if D2 < 0:
            return tot
        if D2 > 2 * NMAX:
            return None
        tot += S[k].get(D2, {}).get(c, 0)
        i += 1


def hatS1(c, P2):
    """Z_8(c) at doubled grade P2 from Theorem Z (c0 = 2 l_2 > 0)."""
    tot = 0
    for k in KS:
        sh = (k - 1) * c[0]                       # doubled (k-1) l_2
        if P2 - sh < 0:
            break
        v = hatS(k, c, P2 - sh)
        if v is None:
            return None
        tot += (-1) ** k * v
    return tot


def conc_degrees(c):
    if not c or not any(c.values()):
        return "zero"
    lo, hi = min(c), max(c)
    chi = sum((-1) ** d * v for d, v in c.items())
    res = []
    for m0 in range(min(lo, 0), max(hi, 1) + 1):
        if (-1) ** m0 * chi < 0:
            continue
        if c.get(m0, 0) == 0 and chi != 0:
            continue
        ok, h = True, 0
        for M in range(lo, m0):
            h = c.get(M, 0) - h
            if h < 0:
                ok = False; break
        t = 0
        for M in range(hi, m0, -1):
            if not ok:
                break
            t = c.get(M, 0) - t
            if t < 0:
                ok = False
        if ok:
            res.append(m0)
    return res


def image_pos(c, j2):
    """position p (1,2,3) if lambda in I_{j-1} with l_2 > j-1, else 0.  Doubled: l3 = c1, l4 = c2, l5 = c3."""
    if c[0] <= j2 - 2:
        return 0
    if c[1] == j2:
        return 1
    if c[2] == j2 + 2:
        return 2
    if abs(c[3]) == j2 + 4:
        return 3
    return 0


RECORDS = []


def main():
    cs = set()
    for k in KS:
        for d, cl in S[k].items():
            cs.update(cl.keys())
    cs = sorted(c for c in cs if c[0] > 0 and c[0] >= c[1] >= c[2] >= abs(c[3]))
    # sanity: H_{l2+1} = Z_8 - T_2 equals the head series G_{l2} = sum_k (-1)^k q^((k-1) l2) S_k
    nsan = bad = 0
    for c in cs[:400]:
        for p2 in range(c[0] % 2, 2 * NMAX + 1, 2):        # grades of H_j: parity of c0
            z = hatS1(c, p2)
            if z is None:
                break
            terms = [hatS(k, c, p2 - (k - 1) * (c[0] + 2)) for k in KS if p2 - (k - 1) * (c[0] + 2) >= 0]
            if any(t is None for t in terms):
                break
            H = z - sum((-1) ** i * t for i, t in enumerate(terms))
            G = 0
            for k in KS:
                D2 = p2 - (k - 1) * c[0]
                if D2 < 0:
                    break
                G += (-1) ** k * S[k].get(D2, {}).get(c, 0)
            nsan += 1
            bad += (H != G)
    print(f"sanity: H_(l2+1) via Theorem-Z Z_8 and Regge terms == head series G_l2 from S_k: {nsan - bad}/{nsan}")

    stats = defaultdict(Counter)       # category -> Counter of outcomes
    examples = defaultdict(list)
    for c in cs:
        for j2 in range(c[0] % 2 or 2, c[0] + 7, 2):      # j >= 1/2 (odd c0) or j >= 1 (even c0)
            if j2 <= 0:
                continue
            if j2 >= c[0] + 2:
                cat = "j>=l2+1"
            elif j2 == c[0]:
                cat = "j=l2"
            else:
                p = image_pos(c, j2)
                cat = f"j<l2,image p={p}" if p else "j<l2,outside"
            degs_all = set()
            allchi0 = True
            ngr = 0
            fail = False
            for p2 in range(c[0] % 2, 2 * NMAX + 1, 2):  # doubled grades of H_j (parity of c0)
                z = hatS1(c, p2)
                if z is None:
                    break
                cc = {0: z} if z else {}
                okx = True
                for k in KS:                              # KS = 2, 3, ...
                    P2 = p2 - (k - 1) * j2
                    if P2 < 0:
                        break
                    v = hatS(k, c, P2)
                    if v is None:
                        okx = False; break
                    if v:
                        cc[k - 1] = v
                if not okx:
                    break
                if not cc:
                    continue
                if any(v < 0 for v in cc.values()):
                    stats[cat]["negative term (hatS not genuine?)"] += 1
                    fail = True
                    continue
                a = conc_degrees(cc)
                ngr += 1
                if sum((-1) ** d * v for d, v in cc.items()) != 0:
                    allchi0 = False
                if a == "zero":
                    continue
                if not a:
                    fail = True
                    if len(examples[cat]) < 6:
                        examples[cat].append((c, j2, p2, dict(sorted(cc.items()))))
                else:
                    degs_all.add(tuple(a))
            if ngr == 0:
                continue
            rec_common = None
            if not fail and degs_all:
                for a in degs_all:
                    rec_common = set(a) if rec_common is None else rec_common & set(a)
            RECORDS.append((c, j2, "fail" if fail else ("exact" if (not degs_all or allchi0) else
                            (min(rec_common) if rec_common else "varies"))))
            if fail:
                stats[cat]["some grade admits NO single degree"] += 1
            else:
                # common admissible degree over all grades
                common = None
                for a in degs_all:
                    common = set(a) if common is None else common & set(a)
                if not degs_all or allchi0:
                    stats[cat]["exact at every grade (H_j = 0, rank inequalities hold)"] += 1
                elif common:
                    par = sorted({d % 2 for d in common})
                    stats[cat][f"one degree for all grades, parity {par}, min deg {min(common)}"] += 1
                else:
                    stats[cat]["single degree per grade, but it varies with the grade"] += 1
    print("\nRegge complexes R(lambda, j), classes with l2 > 0 in the S_k tables, exact grades only:")
    for cat in sorted(stats):
        print(f"  [{cat}]")
        for k, v in sorted(stats[cat].items()):
            print(f"      {v:6d}  {k}")
        for e in examples[cat]:
            print("      e.g.", e)


def bott_rule(c, j2):
    """Bott-type prediction for the degree of R(lambda, j): the SO(10) weight (j-1; lambda) + rho_10 has
    coordinates (j+3, l2+3, l3+2, l4+1, l5) (doubled: (j2+6, c0+6, c1+4, c2+2, |c3|)).  Rule tested:
    d0 = #{i >= 1 : coordinate_i > j+3}; 'exact' if some coordinate_i == j+3 (singular weight)."""
    first = j2 + 6
    co = [c[0] + 6, c[1] + 4, c[2] + 2, abs(c[3])]
    if first in co:
        return "exact"
    return sum(1 for x in co if x > first)


def fit_rule():
    agree = Counter()
    bad = []
    for c, j2, out in RECORDS:
        pred = bott_rule(c, j2)
        ok = (out == pred) or (out == 0 and pred == 0)
        agree[(ok, "j>l2" if j2 > c[0] else ("j=l2" if j2 == c[0] else "j<l2"))] += 1
        if not ok and len(bad) < 15:
            bad.append((c, j2, out, pred))
    print("\nBott rule d0 = #{coords of (j-1; lambda)+rho_10 beyond the first}, exact iff singular:")
    for k, v in sorted(agree.items(), key=str):
        print("   ", k, v)
    for b in bad:
        print("    mismatch (class doubled, 2j, observed, predicted):", b)


if __name__ == "__main__":
    main()
    fit_rule()
