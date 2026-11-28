"""
Characterisation of the (S) failures (post hoc, NOT pre-registered; labelled as such in STATUS.md).

For a case (n, 2N, lam') with l2' > N, put y = lam' + rho_8 (doubled: c0+6, c1+4, c2+2, c3) and x = 2N + 6
(the doubled x-coordinate of (l, nu) + rho_8 at the edge l = N).  By parabolic BGG (PROOF_POS.md Prop. 5)
lam' is the image of a non-dominant SO(6) weight nu at the edge l = N iff |y_j| = x for some j in {1,2,3};
then w is the cycle moving position 0 to position j (with a pair of sign changes if y_3 = -x) and
eps(w) = (-1)^j, and Psi_l(nu) = eps(w) G_N(lam').  Otherwise lam' is not in the BGG image.
Classes:  j=1 <=> l3' = N+1 (eps -1);  j=2 <=> l4' = N+2 (eps +1);  j=3 <=> |l5'| = N+3 (eps -1);  else "none".
(l3' <= N is never in the image.)
Post-hoc statement (S'):  eps(w) G >= 0 on the image, i.e. Psi_l >= 0 as a full SO(6) character.
Reports, per spin class (2N >= 1 / N = 0) and per j: count, negative, zero, positive, min, max; and the
(S') violations.  Reads a *_cases.tsv.gz file of s_rule.py.
Usage: analyze_S.py CASES.tsv.gz [nmax] [--window D]
"""
import gzip
import sys


def jclass(t, c):
    x = t + 6
    y = (c[0] + 6, c[1] + 4, c[2] + 2, c[3])
    for j in (1, 2, 3):
        if abs(y[j]) == x:
            return j
    return 0


def main():
    path = sys.argv[1]
    nmax = int(sys.argv[2]) if len(sys.argv) > 2 and not sys.argv[2].startswith("--") else None
    win = int(sys.argv[sys.argv.index("--window") + 1]) if "--window" in sys.argv else None
    st = {}
    viol = []
    pos_by_n = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            n, t, c0, c1, c2, c3, G, w = (int(x) for x in line.split())
            if nmax and n > nmax:
                continue
            c = (c0, c1, c2, c3)
            if win is not None and c0 - t > win:
                continue
            j = jclass(t, c)
            sp = "N=0" if t == 0 else "2N>=1"
            l3gt = c1 > t
            key = (sp, "l3>N" if l3gt else "l3<=N", j)
            s = st.setdefault(key, [0, 0, 0, 0, None, None])
            s[0] += 1
            s[1 if G < 0 else 2 if G == 0 else 3] += 1
            s[4] = G if s[4] is None else min(s[4], G)
            s[5] = G if s[5] is None else max(s[5], G)
            if j and (-1) ** j * G < 0:
                viol.append((n, t, c, G, j))
            if l3gt and G > 0 and t >= 1:
                pos_by_n.setdefault(n, []).append((t, c, G, j))
    print(f"{path}" + (f", n <= {nmax}" if nmax else "") + (f", excess <= {win}" if win is not None else ""))
    print("  key (spin, l3 vs N, j)            count   neg  zero   pos   min   max")
    for key in sorted(st):
        s = st[key]
        print(f"  {str(key):34s} {s[0]:6d} {s[1]:5d} {s[2]:5d} {s[3]:5d} {s[4]} {s[5]}")
    print(f"  (S') violations (eps*G < 0 on the BGG image): {len(viol)}" + (f"; first {viol[:5]}" if viol else ""))
    first = sorted(pos_by_n)[:3]
    for n in first:
        print(f"  (S) positives at n={n} (2N>=1): {pos_by_n[n][:8]}")
    tot = sum(len(v) for v in pos_by_n.values())
    byj = {}
    for v in pos_by_n.values():
        for (_, _, _, j) in v:
            byj[j] = byj.get(j, 0) + 1
    print(f"  (S) positives (2N>=1, l3>N): {tot} cases, first at n = {min(pos_by_n) if pos_by_n else None}; by j: {byj}")


if __name__ == "__main__":
    main()
