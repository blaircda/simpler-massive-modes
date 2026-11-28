"""CRT-combine tight.py outputs (same which/nmax, disjoint prime sets) into exact integers.
Usage: tight_combine.py OUT.json A.npz [B.npz ...]   (prints a stability check: CRT with all primes
vs CRT with all but the last prime must agree)."""
import json, sys
import numpy as np

def crt(res, mods):
    x, M = 0, 1
    for r, m in zip(res, mods):
        t = ((int(r) - x) * pow(M, -1, m)) % m
        x += M * t
        M *= m
    if x > M // 2:
        x -= M
    return x, M

out = sys.argv[1]
Es, Ps = [], []
meta = None
for f in sys.argv[2:]:
    z = np.load(f)
    Es.append(z["E"]); Ps += [int(p) for p in z["primes"]]
    m = (str(z["which"]), int(z["nmax"]), int(z["Gt"]), int(z["l2"]))
    assert meta is None or meta == m, (meta, m)
    meta = m
E = np.concatenate(Es, axis=1)
which, nmax, Gt, l2 = meta
assert len(set(Ps)) == len(Ps)
vals, unstable = [], []
for d in range(Gt + 1):
    v, M = crt(E[d], Ps)
    v2, _ = crt(E[d][:-1], Ps[:-1])
    if v != v2:
        unstable.append(d)
    vals.append(v)
# doubled grade d = 2 D, D = n - N:  spinor N=1/2 -> n = (d + 1)/2 ; singlet n = d/2
series = {}
for d, v in enumerate(vals):
    n2 = d + l2
    if n2 % 2 == 0:
        series[n2 // 2] = v
    else:
        assert v == 0, (d, v)
json.dump({"which": which, "nmax": nmax, "primes": Ps, "modulus_bits": int(np.sum(np.log2(Ps))),
           "unstable_grades": unstable, "series": {str(n): str(v) for n, v in sorted(series.items())}},
          open(out, "w"), indent=0)
print(f"{which} to n={nmax}: {len(series)} levels, primes {len(Ps)}, unstable grades {unstable[:5]}, "
      f"min {min(series.values())}, last {list(series.items())[-3:]}")
