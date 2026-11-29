"""
High-grade version of profile.py (m-grading only) for the two tight edge classes, from the per-residue
series EM[m] = (-1)^m q^(ml) V_m saved by ../data_run/tight.py (residue form; merged spinor chiralities;
singlet = l = 0 member).  For each doubled grade d: c_m = |EM[m][d]| (sign checked = (-1)^m), and the set of
even m0 for which a grade-preserving complex with terms c_m and cohomology only in degree m0 is not excluded
(heads h_M >= 0 for M < m0, tails t_M >= 0 for M > m0).  Reports where m0 = 2 (resolution of the head by
V_2 <- V_3 <- ...) and m0 = top fail.  Usage: profile_tight.py which nmax
"""
import sys, os
import numpy as np
which, nmax = sys.argv[1], int(sys.argv[2])
base = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data_run", "results")
files = sorted(f for f in os.listdir(base) if f.startswith(f"tight_{which}_n{nmax}_p") and f.endswith(".npz"))
Z = [np.load(os.path.join(base, f)) for f in files]
primes = [int(p) for z in Z for p in z["primes"]]
Gt = int(Z[0]["Gt"]); ms = [int(m) for m in Z[0]["ms"]]
EM = np.concatenate([z["EM"] for z in Z], axis=2)


def crt(res):
    x, M = 0, 1
    for r, m in zip(res, primes):
        t = ((int(r) - x) * pow(M, -1, m)) % m
        x += M * t; M *= m
    return x - M if x > M // 2 else x


C = {m: [crt(EM[i, d]) for d in range(Gt + 1)] for i, m in enumerate(ms)}
# CRT guard: a grade is trusted only if every |c_m| < M/1000 and sum_m c_m equals the CRT of E (small)
Mod = 1
for p in primes:
    Mod *= p
E = np.concatenate([z["E"] for z in Z], axis=1)
Ev = [crt(E[d]) for d in range(Gt + 1)]
trusted = [d for d in range(Gt + 1)
           if max(abs(C[m][d]) for m in ms) < Mod // 1000 and sum(C[m][d] for m in ms) == Ev[d]]
Gok = max(d for d in range(Gt + 1) if all(e in trusted for e in range(d + 1)))
print(f"CRT-trusted prefix: doubled grades 0..{Gok} (untrusted beyond: values exceed the modulus)")
Gt = Gok
badsign = [(m, d) for m in ms for d in range(Gt + 1) if C[m][d] * (-1) ** m < 0]
print(f"{which} n={nmax} Gt={Gt} primes={len(primes)}; sign (-1)^m violations: {len(badsign)} {badsign[:5]}")
fail_bot, fail_top, none_ok = [], [], []
minratio = []
for d in range(Gt + 1):
    c = {m: abs(C[m][d]) for m in ms if C[m][d]}
    if not c:
        continue
    lo, hi = min(c), max(c)
    # tails from the top, heads from the bottom
    tails = {}
    t = 0
    for M in range(hi, lo - 1, -1):
        t = c.get(M, 0) - t; tails[M] = t
    heads = {}
    h = 0
    for M in range(lo, hi + 1):
        h = c.get(M, 0) - h; heads[M] = h
    ok = []
    for m0 in range(lo - lo % 2, hi + 2, 2):
        if all(heads[M] >= 0 for M in range(lo, m0) if M in heads) and all(tails[M] >= 0 for M in range(m0 + 1, hi + 1)):
            ok.append(m0)
    if 2 not in ok and lo == 2:
        fail_bot.append((d, min((tails[M], M) for M in range(3, hi + 1))))
    if not ok:
        none_ok.append(d)
    top = hi if hi % 2 == 0 else hi + 1
    if top not in ok:
        fail_top.append(d)
    if lo == 2 and 3 in tails and tails[2] > 0:
        minratio.append((min(tails[M] / c[M] for M in range(3, hi + 1) if c.get(M)), d))
print(f"grades with no admissible m0: {len(none_ok)} {none_ok[:10]}")
print(f"m0 = 2 (resolution) fails at {len(fail_bot)} grades; first {fail_bot[:8]}")
print(f"m0 = top fails at {len(fail_top)} grades; first {fail_top[:8]}")
if minratio:
    print("min over M>=3 of tail_M / c_M (tightness of m0=2), worst 5:", sorted(minratio)[:5])

# evolution of the m0 = 2 margin: per grade, the minimising M and min tail_M/c_M, and the bottom ratio
# Psi / c_2 (the tight one)
print("d: argmin M, min_{M>=3} t_M/c_M, Psi/c_2, top m")
for d in range(0, Gt + 1):
    c = {m: abs(C[m][d]) for m in ms if C[m][d]}
    if not c or min(c) != 2 or max(c) < 4:
        continue
    hi = max(c)
    t = 0; tails = {}
    for M in range(hi, 1, -1):
        t = c.get(M, 0) - t; tails[M] = t
    r = min((tails[M] / c[M], M) for M in range(3, hi + 1) if c.get(M))
    if d % 20 in (0, 1) or d >= Gt - 3:
        print(f"{d}: M={r[1]} ratio={r[0]:.4f}  Psi/c2={tails[2] / c[2]:.3e}  top={hi}")
