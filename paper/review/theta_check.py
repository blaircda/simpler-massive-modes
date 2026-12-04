"""Numerical check of Lemma 2.1 of the paper: the identity (I+) of Spin(8) characters
    (8v+8c) Phi+_{8s} - (8v+8s) Phi+_{8c} = (8c-8s) Phi-_{8v},
    Phi(+/-)_R = prod_{m>=1} det_R(1 +/- q^m g),
and its theta form (nome q^{1/2}, theta_i(pi u) from mpmath.jtheta)
    prod_k th2(pi u'_k) + prod_k th1(pi u_k) = prod_k th2(pi u''_k),
u_k = coordinates (vector weights e_k), u'_k / u''_k = pairings with the
8s / 8c representatives listed below.  Controls (opposite sign, 8s<->8c in the
prefactors) must fail.  Reads no data.
"""
import itertools, random
import mpmath as mp
mp.mp.dps = 40

S_REPS = [(1,1,1,1),(1,1,-1,-1),(1,-1,1,-1),(1,-1,-1,1)]          # 8s: even number of minus signs (halved)
C_REPS = [(1,1,1,-1),(1,1,-1,1),(1,-1,1,1),(-1,1,1,1)]            # 8c: odd number
def weights(rep):
    if rep == "v":
        return [tuple(s if i == j else 0 for i in range(4)) for j in range(4) for s in (2, -2)]
    out = []
    for e in itertools.product((1, -1), repeat=4):
        neg = e.count(-1)
        if (rep == "s" and neg % 2 == 0) or (rep == "c" and neg % 2 == 1):
            out.append(e)
    return out                                                   # doubled weights

def char(rep, u):
    return sum(mp.e**(mp.j*mp.pi*sum(w[i]*u[i] for i in range(4))) for w in weights(rep))

def Phi(sign, rep, q, u, M=400):
    p = mp.mpf(1)
    for m in range(1, M):
        for w in weights(rep):
            p *= 1 + sign*q**m*mp.e**(mp.j*mp.pi*sum(w[i]*u[i] for i in range(4)))
    return p

def check(q, u):
    v, s, c = char("v", u), char("s", u), char("c", u)
    lhs = (v + c)*Phi(1, "s", q, u) - (v + s)*Phi(1, "c", q, u)
    rhs = (c - s)*Phi(-1, "v", q, u)
    ctrl = (v + s)*Phi(1, "s", q, u) - (v + c)*Phi(1, "c", q, u)
    Q = mp.sqrt(q)                                               # nome
    up = [sum(r[i]*u[i] for i in range(4))/2 for r in S_REPS]
    upp = [sum(r[i]*u[i] for i in range(4))/2 for r in C_REPS]
    t2p = mp.fprod(mp.jtheta(2, mp.pi*x, Q) for x in up)
    t1 = mp.fprod(mp.jtheta(1, mp.pi*x, Q) for x in u)
    t2pp = mp.fprod(mp.jtheta(2, mp.pi*x, Q) for x in upp)
    rel = lambda a, b: abs(a - b)/max(abs(a), abs(b))
    return rel(lhs, rhs), rel(ctrl, rhs), rel(t2p + t1, t2pp), rel(t2p - t1, t2pp)

random.seed(1)
q = mp.mpf("0.3")*mp.e**(mp.j*mp.mpf("0.4"))
ok = True
for trial in range(3):
    u = [mp.mpf(random.random()) for _ in range(4)]
    a, b, c, d = check(q, u)
    print(f"point {trial}: (I+) char form rel.err {mp.nstr(a,3)}, control {mp.nstr(b,3)};"
          f" theta form rel.err {mp.nstr(c,3)}, opposite sign {mp.nstr(d,3)}")
    ok &= a < 1e-25 and c < 1e-25 and b > 1e-3 and d > 1e-3
print("PASS" if ok else "FAIL")
