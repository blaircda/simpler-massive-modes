"""
Item 1 of the audit follow-up (Corollary D): the W(D5) bookkeeping of the written proof, PROOF_POS.md sec. 7.2.

For an SO(10) weight (N; lam) with SO(8)' dominant lam = (l2, l3, l4, l5) put j = N + 1 and
u = (j+3, l2+3, l3+2, l4+1, l5) = (N; lam) + rho_10.  The proof evaluates F_n(N; lam) = [q^(n-N)] H_j(lam) by
  (i)  j > l2: (N; lam) is dominant, F = A_n (Prop. 1(3));
  (ii) j = l2: H_{l2}(lam) = 0 for lam != 0 (Theorem Z) and u is singular;
  (iii) j < l2: the GL(2) swap s_12 (needs j > 0, l2 > 0, or the N = 0 lemma at j = 0), then the Kostant step
       (W(D4) on coordinates 2..5) applied to (j; l3, l4, l5), giving (l2 - 1; lam'') with
       lam'' + rho_8 = D4-sort(j+3, l3+2, l4+1, l5).
This script checks, on every weight in a box (doubled coordinates), that the route of (iii) reproduces the
direct W(D5) sort: the same dominant representative, the same determinant det(w) = -det(w'), the same
singularity, and a result to which Prop. 1(3) applies (first coordinate l2 + 3, so N' = l2 - 1 >= l2'').
It also checks, for Corollary D proper (both terms, j = N+1 and j = N, at every lam' with l2' > N), the
BGG-image statements: on Prop. 5's class j_img the second term is singular and mu_1 lies on the wall listed in
review/REVIEW.md sec. 2.2.  Negative control: the route without the swap sign (det(w') alone) must disagree
with the direct sort on every regular case of (iii).
Usage: cor_d_sorting.py [TWO_NMAX=10] [SPAN=10]
"""
import sys
from fractions import Fraction as Fr
import itertools

TWO_NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 10
SPAN = int(sys.argv[2]) if len(sys.argv) > 2 else 10


def sort_signed(u, even=True):
    """dominant rearrangement of u under signed permutations (even number of sign changes if even).
    Returns (sorted tuple, det) or (None, 0) if singular."""
    a = [abs(x) for x in u]
    if len(set(a)) < len(a):
        return None, 0
    order = sorted(range(len(u)), key=lambda i: -a[i])
    signs = [1 if u[i] >= 0 else -1 for i in order]
    zero_pos = [p for p, i in enumerate(order) if u[i] == 0]
    nneg = signs.count(-1)
    out = [a[i] for i in order]
    if even and nneg % 2 == 1:
        if zero_pos:                 # flip the zero coordinate too (no effect on the value)
            signs[zero_pos[0]] *= -1
        else:                        # the smallest coordinate stays negative
            out[-1] = -out[-1]
            signs[-1] *= -1
    # det of the signed permutation matrix: sign(perm) * prod(signs)
    perm = order
    inv = sum(1 for x in range(len(perm)) for y in range(x + 1, len(perm)) if perm[x] > perm[y])
    det = (-1) ** inv
    for s in signs:
        det *= s
    return tuple(out), det


def check():
    H = Fr(1, 2)
    rho10 = (4, 3, 2, 1, 0)
    n_iii = n_sing = n_dom = n_j0 = 0
    bad = []
    ctrl = 0
    n_reg_iii = 0
    img = {1: 0, 2: 0, 3: 0}
    img_zero = {1: 0, 2: 0, 3: 0}
    img_bad = []
    for twoN in range(0, TWO_NMAX + 1):
        N = Fr(twoN, 2)
        for d2 in range(twoN + 1, twoN + SPAN + 1, 1):
            if (d2 - twoN) % 2:
                continue
            l2 = Fr(d2, 2)
            rng = [Fr(x, 2) for x in range(-d2, d2 + 1) if (x - d2) % 2 == 0]
            for l3, l4, l5 in itertools.product(rng, repeat=3):
                if not (l2 >= l3 >= l4 >= abs(l5)):
                    continue
                lam = (l2, l3, l4, l5)
                for jshift in (1, 0):            # Cor. D: first term j = N+1, second term j = N
                    j = N + 1 if jshift == 1 else N
                    u = (j + 3, l2 + 3, l3 + 2, l4 + 1, l5)
                    direct, ddet = sort_signed(u)
                    if j > l2:
                        n_dom += 1
                        continue
                    if j == l2:
                        n_sing += 1
                        if direct is not None:
                            bad.append(("j=l2 not singular", u))
                        continue
                    n_iii += 1
                    if j == 0:
                        n_j0 += 1
                    tail, d4 = sort_signed((j + 3, l3 + 2, l4 + 1, l5))
                    if tail is None:
                        if direct is not None:
                            bad.append(("tail singular, u regular", u))
                        continue
                    n_reg_iii += 1
                    route = (l2 + 3,) + tail
                    rdet = -d4
                    if direct != route or ddet != rdet:
                        bad.append(("route != direct", u, direct, route, ddet, rdet))
                    if d4 == ddet:
                        pass
                    else:
                        ctrl += 1
                    mu = tuple(x - r for x, r in zip(route, rho10))
                    lpp2 = tail[0] - 3
                    if not (route[0] == l2 + 3 and l2 - 1 >= lpp2 and
                            mu[0] >= mu[1] >= mu[2] >= mu[3] >= abs(mu[4])):
                        bad.append(("Prop 1(3) not applicable", u, mu))
                # BGG image (Prop. 5 class of lam' relative to l = N): second term singular, wall for mu_1
                l = N
                jimg = 1 if l3 == l + 1 else (2 if l4 == l + 2 else (3 if abs(l5) == l + 3 else 0))
                if jimg:
                    img[jimg] += 1
                    u0 = (N + 3, l2 + 3, l3 + 2, l4 + 1, l5)
                    u1 = (N + 4, l2 + 3, l3 + 2, l4 + 1, l5)
                    s0, _ = sort_signed(u0)
                    s1, d1 = sort_signed(u1)
                    mu1 = None if s1 is None else tuple(x - r for x, r in zip(s1, rho10))
                    wall = {1: (l2 - 1, l + 1, l + 1, l4, l5), 2: (l2 - 1, l3 - 1, l + 2, l + 2, l5),
                            3: (l2 - 1, l3 - 1, l4 - 1, l + 3, (1 if l5 > 0 else -1) * (l + 3))}[jimg]
                    wdom = wall[0] >= wall[1] >= wall[2] >= wall[3] >= abs(wall[4])
                    if not wdom:
                        # the wall weight is not dominant (l2' = l3' = l+1, or l3' = l4' = l+2, or l4' = l+3 = |l5'|):
                        # then u1 is singular too and G = 0 (the strip vanishing of PROOF_POS.md sec. 7.2)
                        img_zero[jimg] += 1
                        if s0 is not None or s1 is not None:
                            img_bad.append((N, lam, jimg, "nondominant wall but u regular"))
                    elif s0 is not None or mu1 != wall or d1 != (-1) ** jimg:
                        img_bad.append((N, lam, jimg, s0, mu1, wall, d1))
    print(f"cor_d_sorting: 2N <= {TWO_NMAX}, 2(l2' - N) <= {SPAN}, all SO(8)'-dominant lam' (both Cor. D terms)")
    print(f"  case (i)  j > l2 (dominant): {n_dom}")
    print(f"  case (ii) j = l2 (u singular): {n_sing}")
    print(f"  case (iii) j < l2: {n_iii} ({n_reg_iii} regular; {n_j0} with j = 0, i.e. N = 0, second term)")
    print(f"  route (swap, then D4 Kostant) == direct W(D5) sort, det = -det(w'), Prop. 1(3) applicable: "
          f"{'all agree' if not bad else bad[:3]}")
    print(f"  control (route without the swap sign) disagrees on {ctrl}/{n_reg_iii} regular (iii) cases")
    print(f"  BGG image: second term singular, mu_1 on the wall of REVIEW.md sec. 2.2, det(w1) = (-1)^j: "
          f"j=1: {img[1]}, j=2: {img[2]}, j=3: {img[3]} cases (of which wall non-dominant, both terms 0: "
          f"{img_zero[1]}, {img_zero[2]}, {img_zero[3]}), failures: {len(img_bad)}" + (f" {img_bad[:2]}" if img_bad else ""))
    ok = not bad and not img_bad and ctrl == n_reg_iii and n_reg_iii > 0
    print("RESULT:", "PASS" if ok else "FAIL")


if __name__ == "__main__":
    check()
