"""
Item 5 of the audit follow-up (AUDIT_0312.md sec. 3.2): Theorem B5 of bbms_lift/STATUS.md, proof repair.
Run with:  bin/sage-run audit_followup/proofs/b5_repair_check.py [NSYM=8] [NNUM=20]

Conventions as in bbms_lift/STATUS.md: phi(V_lam x^Delta) = x^Delta Res^{SO(10)}_{SO(8) x SO(2)_J} V_lam |_{y=1/x},
J the 5th ambient coordinate; 8_s = (1/2)^4, 8_c = (1/2,1/2,1/2,-1/2), 16 = (1/2)^5, 16bar = (1/2^4,-1/2);
sigma = sigma_4 (swaps 8_s <-> 8_c), T = Res R(SO(9)) (tensor part of R(Spin8)^sigma = R(Spin9)).

(A) the original decomposition R(Spin8) = R^sigma + (8_s - 8_c) R^sigma fails over Z: 8_s is not in it.
(B) the integral repair:
    (B1) R(Spin8) = R^sigma (+) 8_s R^sigma (basis {1, 8_s}); worked example f = 35_s;
    (B2) phi(16 x^1/2) = 8_s + x 8_c,  phi(16bar x^1/2) = 8_c + x 8_s,  phi(126 x) = 35_s + 56_v x + 35_c x^2,
         phi(10 + 1 - x - 1/x) = 1 + 8_v;
    (B3) (1-x^2) 8_s, (1-x^2) 8_c, (1-x^2) 35_s are in the image (explicit preimages);
    (B4) 8_s (x) 8_s = 1 + 28 + 35_s and 8_s (x) 8_c = 8_v + 56_v, with 28, 56_v, 35_s + 35_c in T,
         so R(Spin8) = T + 8_s T + 8_c T + 35_s T and (1-x^2) R(Spin8)[x^+-1] lies in the image.
(C) the x = -1 (and x = +1) condition for the string levels r_n(x) = [q^n] (P(q,x) - 1)/(8_v + 8_s),
    P(q,x) = prod_m det_8s(1 + x q^m g) / det_8v(1 - x q^m g), is equivalent to the identities
       (I-)  (8_v+8_c) Phi_s^+ - (8_v-8_s) Phi_c^- = (8_s+8_c) Phi_v^+        [x = -1: eta(r) = sigma(r)]
       (I+)  (8_v+8_c) Phi_s^+ - (8_v+8_s) Phi_c^+ = (8_c-8_s) Phi_v^-        [x = +1: sigma(r) = r]
    with Phi_R^+- = prod_{m>=1} det_R(1 +- q^m g).  Checked: exactly as Laurent polynomials in z_i^(1/2) to q^NSYM;
    at random exact rational torus points to q^NNUM; and in theta-function form (Riemann's quartic relation,
    mpmath, nome q^(1/2)).  Negative controls: (I-) with the sign of its second term flipped; (I+) with 8_s and
    8_c exchanged in the prefactors.
"""
import sys
import random
from sage.all import (WeylCharacterRing, QQ, ZZ, LaurentPolynomialRing, PowerSeriesRing, prod)
import mpmath as mpm

NSYM = int(sys.argv[1]) if len(sys.argv) > 1 else 8
NNUM = int(sys.argv[2]) if len(sys.argv) > 2 else 20
h = QQ(1) / 2
D5 = WeylCharacterRing("D5")
D4 = WeylCharacterRing("D4")
B4 = WeylCharacterRing("B4")
one, v8, s8, c8 = D4(0, 0, 0, 0), D4(1, 0, 0, 0), D4(h, h, h, h), D4(h, h, h, -h)
a28, s35, c35, v56 = D4(1, 1, 0, 0), D4(1, 1, 1, 1), D4(1, 1, 1, -1), D4(1, 1, 1, 0)
V10, S16, C16, F126 = D5(1, 0, 0, 0, 0), D5(h, h, h, h, h), D5(h, h, h, h, -h), D5(1, 1, 1, 1, 1)
OK = []


def report(name, ok):
    OK.append(bool(ok))
    print(f"  {name}: {bool(ok)}")


def phi(ch, Delta):
    """{x-exponent: D4 character}"""
    buckets = {}
    for w, m in ch.weight_multiplicities().items():
        w = list(w.to_vector())
        e = Delta - w[4]
        buckets.setdefault(e, {})
        key = D4.space()(w[:4])
        buckets[e][key] = buckets[e].get(key, 0) + m
    return {e: D4.char_from_weights(d) for e, d in buckets.items()}


def padd(*terms):
    out = {}
    for t in terms:
        for e, c in t.items():
            out[e] = out.get(e, D4(0)) + c
    return {e: c for e, c in out.items() if c != D4(0)}


def scal(c, t):
    return {e: c * x for e, x in t.items()}


def res94(ch):
    """Res^{Spin9}_{Spin8} by weights (same torus)."""
    d = {}
    for w, m in ch.weight_multiplicities().items():
        d[D4.space()(list(w.to_vector()))] = m
    return D4.char_from_weights(d)


def sigma(ch):
    d = {}
    for w, m in ch.weight_multiplicities().items():
        u = list(w.to_vector())
        u[3] = -u[3]
        d[D4.space()(u)] = m
    return D4.char_from_weights(d)


def coeffs(ch):
    return dict(ch.monomial_coefficients())


def part_A():
    print("(A) the original Z-decomposition R(Spin8) = R^sigma + (8_s-8_c)R^sigma")
    # over Q the decomposition is unique: f = (f+sigma f)/2 + (8_s-8_c) b with (8_s-8_c) b = (f - sigma f)/2
    a2 = s8 + sigma(s8)            # = 2a
    print(f"    8_s = a + (8_s-8_c) b forces 2a = 8_s + 8_c, 2b = 1: a = (8_s+8_c)/2 has multiplicities "
          f"{[c / 2 for c in coeffs(a2).values()]}")
    report("8_s is NOT in R^sigma + (8_s-8_c)R^sigma (half-integral coefficients forced)",
           any(c % 2 for c in coeffs(a2).values()))
    # the theorem's own example: f = 8_s + x 8_c is in the image (phi(16 x^1/2)) but the original generators give 2f
    f = {0: s8, 1: c8}
    report("f = 8_s + x 8_c equals phi(16 x^1/2) (so the image is larger than the Z-span used in STATUS.md)",
           padd(phi(S16, h)) == f)


def part_B():
    print("(B) integral repair")
    # (B1) basis {1, 8_s} over R^sigma: worked example f = 35_s:  f - sigma f = (8_s - 8_c) g,  g = 8_s + 8_c
    f = s35
    g = s8 + c8
    report("(B1) 35_s - 35_c == (8_s - 8_c)(8_s + 8_c)", f - sigma(f) == (s8 - c8) * g)
    rest = f - s8 * g
    report("(B1) 35_s - 8_s (8_s+8_c) = -(1 + 28 + 8_v + 56_v) is sigma-invariant", rest == sigma(rest)
           and rest == -(one + a28 + v8 + v56))
    report("(B1) R(Spin9) restricts onto the sigma-invariants: Res 16 = 8_s + 8_c, Res 9 = 1 + 8_v",
           res94(B4(h, h, h, h)) == s8 + c8 and res94(B4(1, 0, 0, 0)) == one + v8)
    # (B2) phi images
    report("(B2) phi(10 + 1 - x - 1/x) = 1 + 8_v",
           padd(phi(V10, 0), {0: one}, {1: -one}, {-1: -one}) == {0: one + v8})
    report("(B2) phi(16 x^1/2) = 8_s + x 8_c", padd(phi(S16, h)) == {0: s8, 1: c8})
    report("(B2) phi(16bar x^1/2) = 8_c + x 8_s", padd(phi(C16, h)) == {0: c8, 1: s8})
    report("(B2) phi(126 x) = 35_s + 56_v x + 35_c x^2", padd(phi(F126, 1)) == {0: s35, 1: v56, 2: c35})
    # (B3) (1-x^2) generators
    P, Pb = padd(phi(S16, h)), padd(phi(C16, h))
    xs = lambda t: {e + 1: c for e, c in t.items()}
    report("(B3) phi(16 x^1/2) - x phi(16bar x^1/2) = (1 - x^2) 8_s", padd(P, scal(-1, xs(Pb))) == {0: s8, 2: -s8})
    report("(B3) phi(16bar x^1/2) - x phi(16 x^1/2) = (1 - x^2) 8_c", padd(Pb, scal(-1, xs(P))) == {0: c8, 2: -c8})
    report("(B3) phi(126 x) - 56_v x - (35_s+35_c) x^2 = (1 - x^2) 35_s",
           padd(phi(F126, 1), {1: -v56}, {2: -(s35 + c35)}) == {0: s35, 2: -s35})
    # (B4) the T-module generators
    L = [res94(B4(1, 0, 0, 0)), res94(B4(1, 1, 0, 0)), res94(B4(1, 1, 1, 0)), res94(B4(1, 1, 1, 1))]
    lam = [v8]
    lam.append(L[1] - lam[0])          # Lambda^2 8_v = Res Lambda^2 9 - Lambda^1 8_v
    lam.append(L[2] - lam[1])
    lam.append(L[3] - lam[2])
    report("(B4) Lambda^k 8_v in T: Lambda^2 = 28, Lambda^3 = 56_v, Lambda^4 = 35_s + 35_c (from Res Lambda^k 9)",
           lam[1] == a28 and lam[2] == v56 and lam[3] == s35 + c35)
    report("(B4) 8_s (x) 8_s = 1 + 28 + 35_s", s8 * s8 == one + a28 + s35)
    report("(B4) 8_s (x) 8_c = 8_v + 56_v", s8 * c8 == v8 + v56)


def chars_laurent():
    R = LaurentPolynomialRing(QQ, "a1,a2,a3,a4")      # a_i = z_i^(1/2)
    a = R.gens()
    V = sum(a[i] ** 2 + a[i] ** -2 for i in range(4))
    Sw, Cw = [], []
    for sg in range(16):
        e = [1 if (sg >> i) & 1 == 0 else -1 for i in range(4)]
        mon = prod(a[i] ** e[i] for i in range(4))
        (Sw if e.count(-1) % 2 == 0 else Cw).append(mon)
    Vw = [a[i] ** (2 * s) for i in range(4) for s in (1, -1)]
    return R, V, Sw, Cw, Vw


def part_C_sym():
    R, V, Sw, Cw, Vw = chars_laurent()
    S, C = sum(Sw), sum(Cw)
    Q = PowerSeriesRing(R, "q", default_prec=NSYM + 1)
    q = Q.gen()

    def Phi(ws, sgn):
        r = Q(1)
        for m in range(1, NSYM + 1):
            for w in ws:
                r *= (1 + sgn * q ** m * w)
        return r.add_bigoh(NSYM + 1)

    Pv_p, Pv_m, Ps_p, Pc_p, Pc_m = Phi(Vw, 1), Phi(Vw, -1), Phi(Sw, 1), Phi(Cw, 1), Phi(Cw, -1)
    Im = (V + C) * Ps_p - (V - S) * Pc_m - (S + C) * Pv_p
    Ip = (V + C) * Ps_p - (V + S) * Pc_p - (C - S) * Pv_m
    ctrl1 = (V + C) * Ps_p + (V - S) * Pc_m - (S + C) * Pv_p
    ctrl2 = (V + S) * Ps_p - (V + C) * Pc_p - (C - S) * Pv_m
    print(f"(C) symbolic, Laurent polynomials in z_i^(1/2), through q^{NSYM}:")
    report("(I-) holds", Im.is_zero() or all(c == 0 for c in Im.list()))
    report("(I+) holds", Ip.is_zero() or all(c == 0 for c in Ip.list()))
    report("control (I-) with flipped sign fails", any(c != 0 for c in ctrl1.list()))
    report("control (I+) with 8_s <-> 8_c in the prefactors fails", any(c != 0 for c in ctrl2.list()))


def part_C_num():
    rng = random.Random(20261204)
    Q = PowerSeriesRing(QQ, "q", default_prec=NNUM + 1)
    q = Q.gen()
    ok_m = ok_p = True
    for trial in range(4):
        a = [QQ(rng.randint(1, 9)) / rng.randint(1, 9) for _ in range(4)]
        Vw = [a[i] ** (2 * s) for i in range(4) for s in (1, -1)]
        Sw, Cw = [], []
        for sg in range(16):
            e = [1 if (sg >> i) & 1 == 0 else -1 for i in range(4)]
            mon = prod(a[i] ** e[i] for i in range(4))
            (Sw if e.count(-1) % 2 == 0 else Cw).append(mon)
        V, S, C = sum(Vw), sum(Sw), sum(Cw)

        def Phi(ws, sgn):
            r = Q(1)
            for m in range(1, NNUM + 1):
                for w in ws:
                    r = (r * (1 + sgn * q ** m * w)).add_bigoh(NNUM + 1)
            return r

        Im = (V + C) * Phi(Sw, 1) - (V - S) * Phi(Cw, -1) - (S + C) * Phi(Vw, 1)
        Ip = (V + C) * Phi(Sw, 1) - (V + S) * Phi(Cw, 1) - (C - S) * Phi(Vw, -1)
        ok_m &= all(c == 0 for c in Im.list())
        ok_p &= all(c == 0 for c in Ip.list())
    print(f"(C') exact rational torus points (4 points), through q^{NNUM}:")
    report("(I-) holds", ok_m)
    report("(I+) holds", ok_p)


def part_C_theta():
    mpm.mp.dps = 30
    rng = random.Random(7)
    nome = mpm.mpf("0.21") * mpm.exp(0.3j)          # nome n, q = n^2
    u = [mpm.mpf(rng.uniform(-0.4, 0.4)) + 1j * mpm.mpf(rng.uniform(-0.1, 0.1)) for _ in range(4)]
    reps_s = [(1, 1, 1, 1), (1, 1, -1, -1), (1, -1, 1, -1), (1, -1, -1, 1)]
    reps_c = [(1, 1, 1, -1), (1, 1, -1, 1), (1, -1, 1, 1), (-1, 1, 1, 1)]
    up = [sum(e * x for e, x in zip(w, u)) / 2 for w in reps_s]
    upp = [sum(e * x for e, x in zip(w, u)) / 2 for w in reps_c]
    t2 = lambda z: mpm.jtheta(2, mpm.pi * z, nome)
    t1 = lambda z: mpm.jtheta(1, mpm.pi * z, nome)
    lhs1 = mpm.fprod(t2(z) for z in up)
    lhs2 = mpm.fprod(t1(z) for z in upp)
    rhs = mpm.fprod(t2(z) for z in u)
    d_minus = abs(lhs1 - lhs2 - rhs) / abs(rhs)
    d_plus = abs(lhs1 + lhs2 - rhs) / abs(rhs)
    print("(C'') theta form of (I-): u'_k = <w_k,u>/1 with w_k = reps_s of 8_s, u''_k with reps_c of 8_c;")
    print("     for these representatives prod_k 2i sin(pi u''_k) = 8_s - 8_v, so (I-) reads")
    print("     prod th2(u'_k) + prod th1(u''_k) = prod th2(u_k)   (all theta at nome q^(1/2), argument pi*u)")
    print(f"     relative residual = {mpm.nstr(d_plus, 3)}   (control, other sign: {mpm.nstr(d_minus, 3)})")
    report("Riemann quartic relation  prod th2(u'_k) + prod th1(u''_k) = prod th2(u_k)", d_plus < 1e-20 < d_minus)


if __name__ == "__main__":
    part_A()
    part_B()
    part_C_sym()
    part_C_num()
    part_C_theta()
    print("RESULT:", "PASS" if all(OK) else "FAIL", f"({sum(OK)}/{len(OK)})")
