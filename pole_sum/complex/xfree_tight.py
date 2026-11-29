"""
x-freeness test (see xfree.py) to high grade, for the chirality-MERGED N=1/2 spinor chain
l = 1/2, 3/2, ..., using the per-residue series EM[m] = (-1)^m q^(m/2) V_m (merged spinor nu, global scalar
applied) saved by ../data_run/tight.py (residue form of Cor. 4; no data read there).  Since V_m does not
depend on l (only on its parity), Psi_l = sum_m EM[m] shifted by m (l - 1/2).
P_l = sum_i (-1)^i q^(i(i-1)/2 + 2i)/(q;q)_i * Psi_(l-i)   (i.e. P(x) = Psi(x) prod_{m>=2}(1 - q^m x)).
Computed mod each prime, then CRT (stability: all primes vs all-but-one must agree).
Usage: xfree_tight.py which nmax lmax2  (which = spinor|singlet; lmax2 = largest doubled l in the chain)
"""
import sys, os, json
import numpy as np

which, nmax, lmax2 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
base = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data_run", "results")
files = sorted(f for f in os.listdir(base) if f.startswith(f"tight_{which}_n{nmax}_p") and f.endswith(".npz"))
Z = [np.load(os.path.join(base, f)) for f in files]
primes = [int(p) for z in Z for p in z["primes"]]
Gt = int(Z[0]["Gt"]); l20 = int(Z[0]["l2"]); ms = [int(m) for m in Z[0]["ms"]]
EM = np.concatenate([z["EM"] for z in Z], axis=2)          # [m, d, prime]
E = np.concatenate([z["E"] for z in Z], axis=1)
print(f"{which} n={nmax}: files {files}, Gt={Gt}, doubled l0={l20}, m={ms[0]}..{ms[-1]}, primes {primes}")
pa = np.array(primes, dtype=object)
EMo = EM.astype(object)
assert all(((EMo.sum(axis=0) - E.astype(object)) % pa == 0).flatten()), "EM does not sum to E"


def crt(res):
    x, M = 0, 1
    for r, m in zip(res, primes):
        t = ((int(r) - x) * pow(M, -1, m)) % m
        x += M * t; M *= m
    if x > M // 2:
        x -= M
    x2, M2 = 0, 1
    for r, m in zip(res[:-1], primes[:-1]):
        t = ((int(r) - x2) * pow(M2, -1, m)) % m
        x2 += M2 * t; M2 *= m
    if x2 > M2 // 2:
        x2 -= M2
    return x, x == x2


def psi(l2):
    j = (l2 - l20) // 2          # integer steps
    out = np.zeros((Gt + 1, len(primes)), dtype=object)
    for idx, m in enumerate(ms):
        sh = 2 * j * m
        if sh > Gt:
            continue
        out[sh:] += EMo[idx, :Gt + 1 - sh]
    return out % pa


def qpoch_inv(i):
    s = np.zeros(Gt + 1, dtype=object); s[0] = 1
    for a in range(1, i + 1):
        for d in range(2 * a, Gt + 1):
            s[d] += s[d - 2 * a]
    return s


chain = list(range(l20, lmax2 + 1, 2))
Ps = {l2: psi(l2) for l2 in chain}
res = {}
unstable = 0
for i, l2 in enumerate(chain):
    P = np.zeros((Gt + 1, len(primes)), dtype=object)
    for a in range(0, i + 1):
        sh = 2 * (a * (a - 1) // 2 + 2 * a)
        if sh > Gt:
            break
        e = qpoch_inv(a)
        src = Ps[chain[i - a]]
        sgn = (-1) ** a
        for d0 in range(0, Gt + 1 - sh):
            if e[d0]:
                P[sh + d0:] += sgn * e[d0] * src[:Gt + 1 - sh - d0]
    P %= pa
    vals = []
    for d in range(Gt + 1):
        v, ok = crt(P[d]); unstable += (not ok); vals.append(v)
    psv = [crt(Ps[l2][d])[0] for d in range(Gt + 1)]
    neg = [(d, v) for d, v in enumerate(vals) if v < 0]
    nz = [d for d, v in enumerate(vals) if v]
    res[l2] = {"P": vals, "Psi": psv}
    print(f"l={l2/2}: P first nonzero doubled grade {nz[0] if nz else None}, negatives {len(neg)} first {neg[:5]}; "
          f"min P/Psi on support {min((v / p for v, p in zip(vals, psv) if p), default=None)}", flush=True)
print("CRT unstable entries:", unstable)
json.dump({str(k): v for k, v in res.items()}, open(f"results/xfree_{which}_n{nmax}.json", "w"))
