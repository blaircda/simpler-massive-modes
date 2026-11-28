"""Independent recomputation (committed ../sk_fast.py, full ball, int64, no sk_stream code) of the
untruncated pole sum G_N(lam) at given (n, 2N, signed doubled class).  Reads no data.
Usage: verify_n0_case.py n twoN c0 c1 c2 c3"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import sk_fast
n, twoN = int(sys.argv[1]), int(sys.argv[2]); c = tuple(int(x) for x in sys.argv[3:7])
ks = [k for k in range(2, 2 * n + 1) if 2 * n - k * twoN >= 2 * sk_fast.e_k(k)]
G = max(2 * n - k * twoN - 2 * sk_fast.e_k(k) for k in ks)
B = sk_fast.Builder(G, log=lambda s: None)
tot, per = 0, {}
for k in ks:
    d = 2 * n - k * twoN - 2 * sk_fast.e_k(k)
    F = B.internal(k, d)
    B.check_dims(k, F)
    irr = B.T.to_dict(B.T.decompose(F[d]))
    v = irr.get(c, 0)
    if v:
        per[k] = (-1) ** k * v
        tot += per[k]
print(f"n={n} 2N={twoN} class {c}: G = {tot}, per pole {per}")
