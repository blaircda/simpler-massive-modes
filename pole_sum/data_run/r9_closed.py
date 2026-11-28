"""
r9_n for every SO(9) weight, every n <= nmax, from the proved closed form (Corollary A1 of
../PROOF_A_B.md), with c_k R_k from ../positivity_scan/ckrk_crt.build (unmodified; CRT-exact) and the
coefficient extraction r9_mult of ../positivity_scan/restriction_check.py (imported, unmodified).
Reads no data.  The comparison with uplift_structure/data/r9_to40.json is a separate step (verify_r9.py).

Output (gzip JSON): {"nmax", "generator", "conventions", "r9_dynkin": {n: {"a,b,c,d": mult}},
                     "negatives": [...]}  -- Dynkin labels in Sage 'coroots' style (dynkin_B4 of
the doubled orthogonal weight (2N, mu)), as in r9_to40.json.
Usage: r9_closed.py NMAX OUT.json.gz
"""
import gzip
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
POLE = os.path.dirname(HERE)
ROOT = os.path.dirname(POLE)
sys.path.insert(0, os.path.join(POLE, "positivity_scan"))
sys.path.insert(0, POLE)
sys.path.insert(0, os.path.join(ROOT, "so10_uplift"))
import ckrk_crt  # noqa: E402
from restriction_check import r9_mult  # noqa: E402
from weights import dynkin_B4  # noqa: E402


def main():
    nmax, out = int(sys.argv[1]), sys.argv[2]
    t0 = time.time()

    def log(s):
        print(s, flush=True)

    C = ckrk_crt.build(nmax, log)
    shapes = sorted({mu for ser in C.values() for d, cl in ser.items() if d != "top" for mu in cl})
    log(f"c_k R_k built, {len(shapes)} SO(7) shapes [{time.time() - t0:.0f}s]")
    res, neg = {}, []
    for n in range(1, nmax + 1):
        r9 = {}
        for N2 in range(0, 2 * n + 1):
            for mu in shapes:
                if mu[0] <= N2 and (mu[0] - N2) % 2 == 0:
                    v = r9_mult(C, n, N2, mu)
                    if v:
                        r9[",".join(map(str, dynkin_B4((N2,) + mu)))] = v
                        if v < 0:
                            neg.append([n, N2] + list(mu) + [v])
        res[n] = r9
        log(f"n={n}: {len(r9)} irreps, total multiplicity {sum(r9.values())} [{time.time() - t0:.0f}s]")
    with gzip.open(out, "wt", compresslevel=9) as f:
        json.dump({"nmax": nmax, "generator": "pole_sum/data_run/r9_closed.py (Corollary A1, ckrk_crt)",
                   "conventions": "Dynkin labels a,b,c,d = dynkin_B4 of the doubled orthogonal highest weight "
                                  "(Sage coroots style, as uplift_structure/data/r9_to40.json)",
                   "negatives": neg, "r9_dynkin": res}, f, separators=(",", ":"))
    import resource
    log(f"saved {out}; negatives {len(neg)}; peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024:.0f} MB; "
        f"{time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
