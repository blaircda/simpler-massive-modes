"""
Item 3 of the audit follow-up (AUDIT_0312.md sec. 3.5): the Q* GKM congruence

    W_k(q^-m) / W_{k'}(q^-m) = - tau^(4(k'-k)),      k' = m+1-k > k,  m >= 2,  both roots v = +-q^(-m/2),

for the tau-refined W_k of torus_z1/NOTE.md sec. 1.1 at sigma = 1 (no boson charge), tau_h = tau (high 8_s
fermions), tau_2 = tau^-1 (the N_2 family G_k).  Q* = n_h - N_2.

W_k is rebuilt here from the formula of PROOF_Z.md Lemma Z1 with the two fugacities inserted (no import of
torus_z1 code, no data read):
    W_k(x) = (1-q^k)/(1-q) det6(1-q^k g) det6(1-q^(1-k) x^-1 g) / det6(1-q g)
             * (1-q^(k-1) x)(1-q^(2k-1) x) / ((1-x)(1-q x)) * G_k(tau_2) / H_k(tau_h),
    G_k = prod_{i=0}^{k-2} prod_{y in 4} (1 + tau_2 q^(i+1/2) v y^-1),
    H_k = prod_{i=1}^{k-1} prod_{y in 4} (1 + tau_h q^(i+1/2) v y),        x = v^2,  6 = Lambda^2 4.

(a) Symbolic (sympy, symbols m, k): the index bookkeeping of the proof.  The reflection i -> m-1-i maps the
    G-range of G_{k'}/G_k onto the H-range of H_{k'}/H_k; the q-exponents of the reflected factors sum to
    -(k'-k)/2 per y; hence G_{k'}/G_k = tau_2^(4(k'-k)) q^(-2(k'-k)) * [H_{k'}/H_k at tau_h = tau_2^-1].
(b) Exact rational arithmetic (Fractions): the full ratio W_k(q^-m)/W_{k'}(q^-m) at random rational points
    (t = q^(1/2), tau, y1, y2, y3; y4 = 1/(y1 y2 y3)), every pair k < k' with m <= MMAX, both roots.
(c) Symbolic (sympy) for m <= MSYM: the ratio as a rational function of (t, tau, y1, y2, y3) is identically
    -tau^(4(k'-k)).
(d) Negative controls: tau_2 = tau (charge n_h + N_2) makes the ratio non-monomial; the offsets
    b_k = -4(k-1) do not cancel residues; a charge on the bosons (sigma = tau) is not tested here (it moves
    the poles, torus_z1/NOTE.md sec. 1.1).
Usage: qstar_gkm_proof.py [MMAX=16] [MSYM=5]
"""
import sys
import random
from fractions import Fraction as Fr
import sympy as sp

MMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 16
MSYM = int(sys.argv[2]) if len(sys.argv) > 2 else 5


def W(k, m, eps, t, tau_h, tau_2, ys):
    """W_k(x) at x = q^-m, v = eps * t^-m (t = q^(1/2)); generic ring elements (Fraction or sympy)."""
    q = t ** 2
    x = q ** (-m)
    v = eps * t ** (-m)
    six = [ys[a] * ys[b] for a in range(4) for b in range(a + 1, 4)]

    def det6(c):
        r = 1
        for w in six:
            r *= (1 - c * w)
        return r

    r = (1 - q ** k) / (1 - q) * det6(q ** k) * det6(q ** (1 - k) / x) / det6(q)
    r *= (1 - q ** (k - 1) * x) * (1 - q ** (2 * k - 1) * x) / ((1 - x) * (1 - q * x))
    for i in range(0, k - 1):
        for y in ys:
            r *= (1 + tau_2 * t ** (2 * i + 1) * v / y)
    for i in range(1, k):
        for y in ys:
            r /= (1 + tau_h * t ** (2 * i + 1) * v * y)
    return r


def part_a():
    m, k, i = sp.symbols("m k i", integer=True)
    kp = m + 1 - k
    # G_{k'}/G_k = prod_{i=k-1}^{k'-2}, H_{k'}/H_k = prod_{j=k}^{k'-1}
    g_lo, g_hi = k - 1, kp - 2
    h_lo, h_hi = k, kp - 1
    refl = lambda e: m - 1 - e
    ok_range = sp.simplify(refl(g_lo) - h_hi) == 0 and sp.simplify(refl(g_hi) - h_lo) == 0
    count = sp.simplify(g_hi - g_lo + 1 - (kp - k))
    # exponent of q in the G-factor: e_i = i + 1/2 - m/2;  reflected exponent -e_i = (m-1-i) + 1/2 - m/2
    e_i = i + sp.Rational(1, 2) - m / 2
    refl_ok = sp.simplify(-e_i - ((m - 1 - i) + sp.Rational(1, 2) - m / 2)) == 0
    S = sp.simplify(sp.summation(e_i, (i, g_lo, g_hi)))
    S_ok = sp.simplify(S + (kp - k) / sp.Integer(2)) == 0
    # scalar part of Lemma Z3: W_{k'} = -q^(2(m+1-2k)) W_k on the non-fermion factors, i.e. W_k/W_k' = -q^(-2(k'-k))
    # fermion part: (G_k H_k')/(H_k G_k') = tau_2^(-4(k'-k)) q^(2(k'-k)) at tau_h = tau_2^-1
    # total: -tau_2^(-4(k'-k)) = -tau^(4(k'-k)) for tau_2 = tau^-1
    print("(a) symbolic index bookkeeping (sympy, general m, k):")
    print(f"    reflection i -> m-1-i maps [k-1, k'-2] onto [k, k'-1]: {ok_range}")
    print(f"    number of reflected factors per y equals k'-k: {count == 0}")
    print(f"    reflected exponent -e_i is the H-exponent of j = m-1-i: {refl_ok}")
    print(f"    sum_i e_i = {S}  (= -(k'-k)/2: {S_ok})  -> q^(4*sum) = q^(-2(k'-k))")
    return ok_range and count == 0 and refl_ok and S_ok


def rand_point(rng):
    t = Fr(rng.randint(2, 9), rng.randint(11, 29))
    tau = Fr(rng.randint(3, 17), rng.randint(2, 13))
    y1, y2, y3 = (Fr(rng.randint(1, 15), rng.randint(1, 15)) for _ in range(3))
    return t, tau, [y1, y2, y3, 1 / (y1 * y2 * y3)]


def part_b(rng):
    npairs = 0
    fails = []
    ctrl_monomial = 0
    ctrl_offsets = 0
    pts = [rand_point(rng) for _ in range(3)]
    for m in range(2, MMAX + 1):
        for k in range(1, (m + 1) // 2 + 1):
            kp = m + 1 - k
            if kp <= k:
                continue
            npairs += 1
            for (t, tau, ys) in pts:
                for eps in (1, -1):
                    r = W(k, m, eps, t, tau, 1 / tau, ys) / W(kp, m, eps, t, tau, 1 / tau, ys)
                    if r != -tau ** (4 * (kp - k)):
                        fails.append((m, k, eps))
                    # offsets b_k = 4(k-1): tau^b_k W_k + tau^b_k' W_k' == 0
                    a = tau ** (4 * (k - 1)) * W(k, m, eps, t, tau, 1 / tau, ys) + \
                        tau ** (4 * (kp - 1)) * W(kp, m, eps, t, tau, 1 / tau, ys)
                    if a != 0:
                        fails.append((m, k, eps, "offsets"))
                    # control 1: tau_2 = tau.  The ratio must not be -tau^d for any integer d
                    rc = W(k, m, eps, t, tau, tau, ys) / W(kp, m, eps, t, tau, tau, ys)
                    if all(rc != -tau ** d for d in range(-8 * MMAX, 8 * MMAX + 1)):
                        ctrl_monomial += 1
                    # control 2: offsets b_k = -4(k-1)
                    c2 = tau ** (-4 * (k - 1)) * W(k, m, eps, t, tau, 1 / tau, ys) + \
                        tau ** (-4 * (kp - 1)) * W(kp, m, eps, t, tau, 1 / tau, ys)
                    if c2 != 0:
                        ctrl_offsets += 1
    tot = npairs * len(pts) * 2
    print(f"(b) exact rational check, m = 2..{MMAX}: {npairs} pairs (k < k') x {len(pts)} points x 2 roots = {tot}")
    print(f"    W_k/W_k' == -tau^(4(k'-k)) and tau^(4(k-1)) W_k + tau^(4(k'-1)) W_k' == 0: "
          f"{tot - len([f for f in fails if len(f) == 3])}/{tot} and "
          f"{tot - len([f for f in fails if len(f) == 4])}/{tot}")
    print(f"    control tau_2 = tau: ratio is not -tau^d (|d| <= {8 * MMAX}) in {ctrl_monomial}/{tot} cases")
    print(f"    control offsets b_k = -4(k-1): residues fail to cancel in {ctrl_offsets}/{tot} cases")
    return not fails and ctrl_monomial == tot and ctrl_offsets == tot


def part_c():
    t, tau, y1, y2, y3 = sp.symbols("t tau y1 y2 y3", positive=True)
    ys = [y1, y2, y3, 1 / (y1 * y2 * y3)]
    ok = True
    n = 0
    for m in range(2, MSYM + 1):
        for k in range(1, (m + 1) // 2 + 1):
            kp = m + 1 - k
            if kp <= k:
                continue
            for eps in (1, -1):
                r = sp.cancel(sp.together(W(k, m, eps, t, tau, 1 / tau, ys) / W(kp, m, eps, t, tau, 1 / tau, ys)))
                good = sp.simplify(r + tau ** (4 * (kp - k))) == 0
                ok &= good
                n += 1
    print(f"(c) symbolic rational-function identity for m <= {MSYM} ({n} cases, both roots): {ok}")
    return ok


if __name__ == "__main__":
    rng = random.Random(20261204)
    a = part_a()
    b = part_b(rng)
    c = part_c()
    print("RESULT:", "PASS" if (a and b and c) else "FAIL")
