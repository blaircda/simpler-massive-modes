"""
Check of the GL(2) Weyl antisymmetry of the Regge series (NOTE sec. 4(b), from Prop. 2's Weyl-numerator form):
    H_j(l; nu) = - q^(l-j) H_l(j; nu)        (j, l > 0, j = l mod 1, nu_1 <= min(j, l) so both classes dominant)
with H computed from the S_k class tables (Z_8 = hatS_1 from Theorem Z).  This shows that the SIGN pattern of
regge_complex.py's Bott rule in the (j, l_2) coordinates is implied by this antisymmetry plus positivity at
dominant weights; the single-degree concentration is not.  Usage: gl2_swap_check.py
"""
import sys, os
sys.argv = sys.argv[:1]
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "regge_complex.py")).read().split("RECORDS = []")[0]
exec(src)


def H(c, j2, p2):
    z = hatS1(c, p2)
    if z is None:
        return None
    tot = z
    for k in KS:
        P2 = p2 - (k - 1) * j2
        if P2 < 0:
            break
        v = hatS(k, c, P2)
        if v is None:
            return None
        tot += (-1) ** (k - 1) * v
    return tot


n = bad = 0
for c0 in range(1, 13):
    for j2 in range(c0 % 2 or 2, c0, 2):                # j < l
        for nu in [(1, 1, 1), (1, 1, -1)] if c0 % 2 else [(0, 0, 0), (2, 0, 0), (2, 2, 0), (2, 2, 2)]:
            if nu[0] > j2:
                continue
            c, cs = (c0,) + nu, (j2,) + nu
            for p2 in range(c0 % 2, 2 * NMAX + 1, 2):
                a = H(c, j2, p2)
                q2 = p2 - (c0 - j2)                       # q^(l-j): doubled shift c0 - j2
                b = H(cs, c0, q2) if q2 >= 0 else 0
                if a is None or b is None:
                    break
                n += 1
                if a != -b:
                    bad += 1
                    if bad < 6:
                        print("mismatch", c, j2, p2, a, b)
print(f"H_j(l;nu) == -q^(l-j) H_l(j;nu): {n - bad}/{n} grade-by-grade comparisons agree")
