"""
NOTE.md sec. 5 item 1: match the residue blocks with torus fixed-point formulas, factor by factor, exactly.

All products are handled by wprod.P (normal form: negative q-exponents flipped), so "residual = 1" is an
exact identity of infinite products (checked on q-exponents <= ECUT), not a series comparison.

(0) Internal consistency: b(m,k) = zeta_m W_k(q^-m) built from the defining products (Z_8 of PROOF_Z.md sec. 1,
    W_k of Lemma Z1, v = +q^(-m/2)) equals the closed form of Lemma 3 (times (-1)^s), for all s >= 0, m <= MMAX.
(1) Candidate fixed-point formulas at (z, x) = (q^-k, q^-k'), k' = m+1-k, compared with b(m,k) and with the
    Cor. 4 block B(m,k) = q^(k-1) (1 - q^(s+1)) (-1)^s b(m,k).  For each candidate the residual
    target / candidate is printed in normal form.  Candidates:
      GR2   : Gr(2, modes>=1) tangent weights at {k,k'} (plain O(l); the l-dependence q^(ml) is factored out).
      COV-a : abelian (C*_z x C*_x) localization of the covariant SO(10) Fock space: bosons 10 = z+1/z+x+1/x+6
              at modes j>=1 (pole factors 1-q^k z, 1-q^k' x removed), times the Kostant kernel of the Borel of
              GL(2) and the OG(2,10) nilradical, (1-x/z)(1-1/(zx)) det6(1-g/z) det6(1-g/x), times the ghost
              factor (q;q)_inf^2 (light-cone: 10 -> 8 transverse bosons).  Fermions: 16 at integer modes >= 1
              (Green-Schwarz moding of P in PROOF_A_B.md sec. 1), weights q^r z^(+-1/2) x^(+-1/2) {4 or 4b}.
      COV-b : same, fermions at half-integer modes >= 1/2 (NS-like).
      COV-0 : bosons and kernel only (no fermions): isolates the fermionic residual.
Usage: fpmatch.py [MMAX=9] [J=80] [ECUT=40]
"""
import sys
from fractions import Fraction as Fr
from wprod import P, W6, W4, W4B, SCAL, neg, H

MMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 9
J = int(sys.argv[2]) if len(sys.argv) > 2 else 80
ECUT = int(sys.argv[3]) if len(sys.argv) > 3 else 40


def b_products(m, k):
    """zeta_m W_k(q^-m) at v = +q^(-m/2) from the defining products (rescaled variable x)."""
    p = P()
    # Z_8(x) with (1 - q^m x) removed, x = q^-m
    p.mono(1)
    for j in range(2, J):
        if j != m:
            p.boson(j - m)            # 1/(1 - q^j x)
        p.boson(j + m)                # 1/(1 - q^j / x)
        p.rep_boson(j, W6)
    for i in range(1, J):
        for y in W4:
            p.fermion(i + H - Fr(m, 2), y)          # 1 + q^(i+1/2) v y
            p.fermion(i + H + Fr(m, 2), neg(y))     # 1 + q^(i+1/2) v^-1 y^-1
    # W_k(x)
    p.boson(k, n=-1).boson(1)                       # (1-q^k)/(1-q)
    p.rep_boson(k, W6, -1)                          # det6(1 - q^k g)
    p.rep_boson(1 - k + m, W6, -1)                  # det6(1 - q^(1-k) x^-1 g)
    p.rep_boson(1, W6, 1)                           # 1/det6(1 - q g)
    p.boson(k - 1 - m, n=-1).boson(2 * k - 1 - m, n=-1)   # (1 - q^(k-1) x)(1 - q^(2k-1) x)
    p.boson(-m).boson(1 - m)                        # 1/((1-x)(1-qx))
    for i in range(0, k - 1):
        for y in W4:
            p.fermion(i + H - Fr(m, 2), neg(y))     # G_k: 1 + q^(i+1/2) v y^-1
    for i in range(1, k):
        for y in W4:
            p.fermion(i + H - Fr(m, 2), y, n=-1)    # 1/H_k: 1/(1 + q^(i+1/2) v y)
    return p


def b_lemma3(m, k):
    """(-1)^s b(m,k), closed form of Lemma 3 (PROOF_POS.md sec. 3)."""
    s = m - 2 * k
    kk = m + 1 - k
    p = P()
    p.mono(Fr(s * s + s + 2, 2))
    p.boson(s + 1, n=-1).boson(1)                    # [s+1]_q
    for j in range(1, m + 1):
        if j not in (k, kk):
            p.boson(j)
    for j in range(1, J):
        p.boson(j)                                   # (q;q)_inf
    for j in range(m + 2, J):
        p.boson(j)                                   # (q^(m+2);q)_inf
    for j in range(1, J):
        if j not in (k, kk):
            p.rep_boson(j, W6)
    for i in range(0, J):
        for y in W4:
            p.fermion(Fr(1 - s, 2) + i, y)
    for i in range(0, k - 1):
        for y in W4:
            p.fermion(Fr(s + 3, 2) + i, y)
    for i in range(1, J):
        for y in W4:
            p.fermion(i + Fr(m + 1, 2), neg(y))
    return p


def block(m, k):
    s = m - 2 * k
    p = b_lemma3(m, k)
    p.mono(k - 1)
    p.boson(s + 1, n=-1)
    return p


def gr2(m, k):
    kk = m + 1 - k
    p = P()
    for a in (k, kk):
        for j in range(1, J):
            if j not in (k, kk):
                p.boson(j - a)
    return p


def cov(m, k, ferm):
    """abelian localization of the covariant SO(10) Fock space at z = q^-k, x = q^-k' (see docstring)."""
    kk = m + 1 - k
    p = P()
    for j in range(1, J):
        if j != k:
            p.boson(j - k)        # z
        p.boson(j + k)            # 1/z
        if j != kk:
            p.boson(j - kk)       # x
        p.boson(j + kk)           # 1/x
        p.rep_boson(j, W6)
        p.boson(j, n=-2)          # ghosts (q;q)^2
    # Kostant kernel: (1 - x/z)(1 - 1/(zx)) det6(1 - g/z) det6(1 - g/x)
    p.boson(k - kk, n=-1).boson(k + kk, n=-1)
    p.rep_boson(k, W6, -1).rep_boson(kk, W6, -1)
    if ferm is not None:
        modes = [Fr(r) for r in range(1, J)] if ferm == "int" else [r + H for r in range(0, J)]
        zx = Fr(k + kk, 2)     # z^(1/2) x^(1/2) -> q^(-(k+k')/2)
        zox = Fr(kk - k, 2)    # z^(1/2) x^(-1/2) -> q^((k'-k)/2)
        for r in modes:
            for y in W4:
                p.fermion(r - zx, y)       # z^1/2 x^1/2 4
                p.fermion(r + zx, y)       # z^-1/2 x^-1/2 4
            for y in W4B:
                p.fermion(r + zox, y)      # z^1/2 x^-1/2 4b
                p.fermion(r - zox, y)      # z^-1/2 x^1/2 4b
    return p


if __name__ == "__main__":
    print(f"fpmatch.py MMAX={MMAX} J={J} ECUT={ECUT}")
    ok = True
    for m in range(2, MMAX + 1):
        for k in range(1, m // 2 + 1):
            s = m - 2 * k
            r = b_products(m, k) / b_lemma3(m, k)
            r.mono(0, SCAL, (-1) ** s)
            if not r.is_one(ECUT):
                ok = False
                print("  MISMATCH", m, k, r.describe(ECUT))
    print("(0) zeta_m W_k(q^-m) from the products == (-1)^s * Lemma 3 closed form, all m <=", MMAX, ":", ok)

    for name, cand in (("GR2", gr2), ("COV-0", lambda m, k: cov(m, k, None)),
                       ("COV-a", lambda m, k: cov(m, k, "int")), ("COV-b", lambda m, k: cov(m, k, "half"))):
        print(f"\n== candidate {name}: residual  B(m,k) / candidate  and  b(m,k)/candidate  (normal form)")
        for m in range(2, min(MMAX, 7) + 1):
            for k in range(1, m // 2 + 1):
                c = cand(m, k)
                rB = (block(m, k) / c).describe(ECUT)
                rb = (b_lemma3(m, k) / c).describe(ECUT)
                print(f"  (m,k,k')=({m},{k},{m+1-k})  B/C: {rB}")
                print(f"  {'':14s}  b/C: {rb}")


def cov_lc(m, k, ghost_t0=0):
    """COV-LC: bosons + kernel + ghosts of COV-0, times 1/(1-q), times the fermions
         prod_{r>=1} [ (zx)^-1/2 4b ] [ z^-1/2 x^1/2 4 ] [ z^1/2 x^-1/2 4 ]  /  prod_{t>=ghost_t0} [ (zx)^-1/2 4 ]
    (12 fermions of a 16 at integer modes, the (zx)^+1/2 4b family dropped, and a 4-valued fermionic
    denominator of charge (zx)^-1/2 starting at mode t = ghost_t0)."""
    kk = m + 1 - k
    p = cov(m, k, None)
    p.boson(1)
    zx = Fr(k + kk, 2)
    zox = Fr(kk - k, 2)
    for r in range(1, J):
        for y in W4:
            p.fermion(r + zx, neg(y))      # (zx)^-1/2 4b
            p.fermion(r - zox, y)          # z^-1/2 x^1/2 4
            p.fermion(r + zox, y)          # z^1/2 x^-1/2 4
    for t in range(ghost_t0, J):
        for y in W4:
            p.fermion(t + zx, y, n=-1)     # 1/(1 + q^t (zx)^-1/2 y)
    return p


if __name__ == "__main__":
    print("\n== candidate COV-LC (see cov_lc docstring): residual b(m,k)/candidate, all s>=0, m <=", MMAX)
    allok = True
    mon = []
    for m in range(2, MMAX + 1):
        for k in range(1, m // 2 + 1):
            kk = m + 1 - k
            # b_lemma3 = (-1)^s b(m,k), (-1)^s = (-1)^m.  Claim: b(m,k) = q^(1-(k-1)k') LC(k,k')
            # <=>  b_lemma3 / LC == (-1)^m q^(1-(k-1)k')   (LC's normal form carries the sign (-1)^m of its
            # m-2 flipped bosonic directions)
            r = b_lemma3(m, k) / cov_lc(m, k)
            r.mono(-(1 - (k - 1) * kk), SCAL, (-1) ** m)
            ok = r.is_one(ECUT)
            allok &= ok
            if not ok:
                print(f"  (m,k)=({m},{k}) residual after the monomial: {r.describe(ECUT)}")
            mon.append(f"({m},{k}):{1 - (k - 1) * kk}")
    print("  exponents 1-(k-1)k' used:", " ".join(mon[:20]), "...")
    print("  b(m,k) == q^(1-(k-1)k') * COV-LC fixed-point product, for every (m,k), m <=", MMAX, ":", allok)
    print("  same with the fermionic denominator starting at t=1 instead of t=0, first case:",
          (b_lemma3(2, 1) / cov_lc(2, 1, 1)).describe(ECUT))
