"""
GMSZ big tables at the top levels against the closed form (Corollary A1 of pole_sum/PROOF_A_B.md) where
it is cheap: weights (N, mu) with depth D = n - N <= DMAX at n = L + 1.  There
    r9_n(N, mu) = sum_k (-1)^(k-1) mult_mu [q^(n-kN)] q^(k(k-1)/2)/((1-q)...(1-q^(k-1))) R_k ,
and the k >= 2 terms vanish identically when 2n - 2kN < 2 e_k (asserted below for every compared weight),
so r9_n(N, mu) = mult_mu [q^D] R_1 with R_1 = Z_Regge, S15's Regge-limit SO(7) Fock space.  So this
one check is both "closed form at high spin" and "the S15 Regge-limit model where it applies".
R_1 is built with pole_sum/prop_a_check.B3.ckRk (unmodified) in int64 and mod P (ckrk_crt.B3mod), CRT,
and its dimensions are checked against prop_a_check.scalar_dims.  Reads the converted GMSZ tables only.
Usage: regge_check.py DMAX TABLE.tsv.gz:L[,L...] [TABLE2.tsv.gz:L ...]
"""
import gzip
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
POLE = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(POLE, "positivity_scan"))
sys.path.insert(0, POLE)
import ckrk_crt  # noqa: E402
from prop_a_check import B3, e_k, orbit_B3, scalar_dims  # noqa: E402
from sk_region import P, TWO64, crt  # noqa: E402


def build_R1(G):
    BA, BB = B3(G), ckrk_crt.B3mod(G)
    T = BA.T
    with np.errstate(over="ignore"):
        FA = BA.ckRk(1, G)
    FB = BB.ckRk(1, G)
    orb = np.array([orbit_B3(tuple(int(x) for x in w)) for w in T.W] + [0], dtype=np.int64)
    ref = scalar_dims(1, G)
    ser = {}
    for d in range(G + 1):
        with np.errstate(over="ignore"):
            da = int((FA[d] * orb).sum())
            ia = T.decompose(FA[d])
        assert (da - ref[d]) % TWO64 == 0 and (int((FB[d] * orb).sum()) - ref[d]) % P == 0, d
        ib = T.decompose(FB[d]) % P
        nz = np.nonzero((ia[:T.size] != 0) | (ib[:T.size] != 0))[0]
        ser[d + 2 * e_k(1)] = {tuple(int(x) for x in T.W[i]): crt(ia[i], ib[i]) for i in nz if crt(ia[i], ib[i])}
    return ser


def main():
    Dmax = int(sys.argv[1])
    t0 = time.time()
    R1 = build_R1(2 * Dmax - 2 * e_k(1))
    print(f"R_1 = Z_Regge built to depth D = {Dmax} [{time.time() - t0:.0f}s]", flush=True)
    allok = True
    for spec in sys.argv[2:]:
        path, Ls = spec.split(":")
        Ls = {int(x) for x in Ls.split(",")}
        got = {L: {} for L in Ls}
        with gzip.open(path, "rt") as f:
            for line in f:
                L = int(line[:line.index("\t")])
                if L not in Ls:
                    continue
                L, a, b, c, d, m = (int(x) for x in line.split())
                x = (2 * a + 2 * b + 2 * c + d, 2 * b + 2 * c + d, 2 * c + d, d)
                n = L + 1
                D2 = 2 * n - x[0]
                if D2 <= 2 * Dmax:
                    got[L][(x[0],) + x[1:]] = m
        for L in sorted(Ls):
            n = L + 1
            exp = {}
            for D2, cl in R1.items():
                if D2 > 2 * Dmax:
                    continue
                N2 = 2 * n - D2
                for mu, v in cl.items():
                    if mu[0] <= N2:
                        exp[(N2,) + mu] = v
            keys = set(exp) | set(got[L])
            for (N2, *mu) in keys:
                for k in range(2, 2 * n + 1):        # every k >= 2 term must vanish
                    assert 2 * n - k * N2 < 2 * e_k(k), (n, N2, k)
            bad = [(w, got[L].get(w), exp.get(w)) for w in keys if got[L].get(w) != exp.get(w)]
            print(f"{os.path.basename(path)} level key {L} (n = {n}), depth D <= {Dmax}: {len(keys)} irreps "
                  f"compared with mult_mu [q^D] R_1, {len(bad)} differences" + (f"; first {sorted(bad)[:3]}" if bad else ""),
                  flush=True)
            allok &= not bad
    print("PASS" if allok else "FAIL")


if __name__ == "__main__":
    main()
