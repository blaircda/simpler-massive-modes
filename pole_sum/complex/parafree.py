"""
Parabolic freeness test.  Psi(y) = sum_{l in Z/2, l>=0} y^l Psi_l, with Psi_l the FULL SO(6) character
sum_m (-1)^m q^(ml) pi_{2l} V_m^full (Cor. 4 / Prop. 5: heads at nu_1 <= l, BGG part elsewhere; for l = 0 the
k-first sum, = singlet line at nu = 0).  Candidate: Psi is free over the positive-x-charge oscillators of
the SO(8) Fock space,  x-bosons a_m (charge 1, modes m >= m0b) and v.4 fermions (charge 1/2, SO(6) 4,
modes r >= r0), i.e.
    P(y) = Psi(y) * prod_{m>=m0b} (1 - y q^m) / prod_{r>=r0} prod_{w in 4} (1 + y^(1/2) q^r e^w)  >= 0
irreducible by irreducible.  Weight arrays from ../positivity_proof/residue.py (exact for weights of
max-coordinate <= cmax).  Reads no data.  Usage: parafree.py G cmax [m0b r0x2 ...]
"""
import sys, os, time, itertools
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "positivity_proof"))
import numpy as np
import residue, so6ser as S

G = int(sys.argv[1]); cmax = int(sys.argv[2])
variants = [(int(sys.argv[i]), int(sys.argv[i + 1])) for i in range(3, len(sys.argv), 2)] or [(2, 3)]
t0 = time.time()
Rz = residue.Residues(G, cmax=cmax)
r = Rz.ring
V = {}
for m in range(2, G + 1):
    acc = r.zero()
    for k in range(1, m // 2 + 1):
        s = m - 2 * k
        B = Rz.b(m, k, cache=False) * (-1) ** s
        acc = acc + r.times_scalar(B, {2 * (k - 1): 1, 2 * (k - 1) + 2 * (s + 1): -1})
    if acc.any():
        V[m] = acc
print(f"V_m built for m <= {G} [{time.time() - t0:.0f}s]", flush=True)
assert all((S.irr_mult(r, V[m], nu) >= 0).all() for m in V for nu in [(0, 0, 0), (1, 1, 1), (2, 0, 0)])

J = G // 2 + 1                       # y-exponent in half units: l2 = 0..J-1


def psi(l2):
    tot = r.zero()
    for m, Vm in V.items():
        if m * l2 > G:
            continue
        tot = tot + (-1) ** m * r.times_scalar(Vm, {m * l2: 1})
    return S.spinor_part(r, tot) if l2 % 2 else S.tensor_part(r, tot)


Psi = [psi(l2) for l2 in range(J)]
print(f"Psi_l built [{time.time() - t0:.0f}s]", flush=True)
doms = [nu for nu in itertools.product(range(0, cmax - 7), range(0, cmax - 7), range(-(cmax - 8), cmax - 7))
        if nu[0] >= nu[1] >= abs(nu[2]) and nu[0] % 2 == nu[1] % 2 == nu[2] % 2 and nu[0] <= cmax - 8]
# sanity: Psi_l(nu) >= 0 for every nu (Prop. 5 + (S'))
neg0 = [(l2, nu) for l2 in range(J) for nu in doms if nu[0] % 2 == l2 % 2 and (S.irr_mult(r, Psi[l2], nu) < 0).any()]
print("Psi_l negative irreps (expect none, (S')):", neg0[:5])

for m0b, r0x2 in variants:
    P = [p.copy() for p in Psi]
    # * prod_{m>=m0b}(1 - y q^m): y^1 = 2 half units
    for m in range(m0b, G // 2 + 1):
        for l2 in range(J - 1, 1, -1):
            P[l2] = P[l2] - r.times_scalar(P[l2 - 2], {2 * m: 1})
    # / prod_{r>=r0} prod_{w in 4}(1 + y^(1/2) q^r e^w): X_l = F_l - e^w q^r X_(l-1)  (ascending in l)
    rr = r0x2
    while rr <= G:
        for w in S.W4:
            for l2 in range(1, J):
                P[l2] = P[l2] - r.times_scalar(r.shift(P[l2 - 1], w), {rr: 1})
        rr += 2
    negs = []
    for l2 in range(J):
        for nu in doms:
            if nu[0] % 2 != l2 % 2:
                continue
            c = S.irr_mult(r, P[l2], nu)
            for d in range(G + 1):
                if c[d] < 0:
                    negs.append((l2 / 2, tuple(x / 2 for x in nu), d, int(c[d])))
    negs.sort(key=lambda t: t[2])
    print(f"variant x-bosons m>={m0b}, 4-fermions r>={r0x2/2}: {len(negs)} negative entries; lowest grades: {negs[:8]}",
          flush=True)
