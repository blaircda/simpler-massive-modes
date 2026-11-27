"""
Overflow-safe version of ../prop_a_check.build (c_k R_k as SO(7) characters, Corollary A1 of PROOF_A_B.md).

../prop_a_check.py is imported and not modified.  Its B3 construction is run twice:
  - as is, in int64 with numpy's silent wrap-around: exact mod 2^64;
  - in the subclass B3mod below, which reduces mod P = 2^31 - 1 after every step.
Every irreducible multiplicity is reconstructed by CRT (sk_region.crt, |v| < 2^90 asserted), and the
orbit-weighted dimension of every grade is compared with prop_a_check.scalar_dims in both rings.
(prop_a_check.build itself fails its dimension assertion at nmax = 50 because the int64 dimension sum
overflows; that is why this file exists.)

Reads no data.  Output has the format of prop_a_check.build.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
import prop_a_check  # noqa: E402
from prop_a_check import B3, EXT8, e_k, orbit_B3, scalar_dims  # noqa: E402
from sk_region import P, TWO64, crt  # noqa: E402


class B3mod(B3):
    def mul(self, f, chi):
        return super().mul(f, chi) % P

    def boson_inv(self, F, a, ext):
        for d in range(a, len(F)):
            acc = F[d]
            for i, chi in ext.items():
                if a * i > d:
                    break
                acc = acc + (1 if i % 2 else -1) * self.mul(F[d - a * i], chi)
            F[d] = acc % P

    def fermion(self, F, a):
        for d in range(len(F) - 1, a - 1, -1):
            acc = F[d]
            for i, chi in EXT8.items():
                if a * i > d:
                    break
                acc = acc + self.mul(F[d - a * i], chi)
            F[d] = acc % P

    @staticmethod
    def scalar_inv(F, a):
        for d in range(a, len(F)):
            F[d] = (F[d] + F[d - a]) % P


def build(nmax, log):
    ks = [k for k in range(1, 2 * nmax + 1) if 2 * nmax - 2 * e_k(k) >= 0]
    Gmax = max(2 * nmax - 2 * e_k(k) for k in ks)
    BA, BB = B3(Gmax), B3mod(Gmax)
    T = BA.T
    orb = np.array([orbit_B3(tuple(int(x) for x in w)) for w in T.W] + [0], dtype=np.int64)
    out = {}
    for k in ks:
        G = 2 * nmax - 2 * e_k(k)
        with np.errstate(over="ignore"):
            FA = BA.ckRk(k, G)
        FB = BB.ckRk(k, G)
        ref = scalar_dims(k, G)
        ser = {}
        for d in range(G + 1):
            with np.errstate(over="ignore"):
                da = int((FA[d] * orb).sum())
                ia = T.decompose(FA[d])
            assert (da - ref[d]) % TWO64 == 0, (k, d, "dim mod 2^64")
            assert (int((FB[d] * orb).sum()) - ref[d]) % P == 0, (k, d, "dim mod P")
            ib = T.decompose(FB[d]) % P
            nz = np.nonzero((ia[:T.size] != 0) | (ib[:T.size] != 0))[0]
            cl = {}
            for i in nz:
                v = crt(ia[i], ib[i])
                if v:
                    cl[tuple(int(x) for x in T.W[i])] = v
            if cl:
                ser[d + 2 * e_k(k)] = cl
        assert min(ser) == 2 * e_k(k), (k, min(ser))
        ser["top"] = G + 2 * e_k(k)
        out[k] = ser
    log(f"built c_k R_k for k = 1..{max(ks)} (doubled grades <= {Gmax}); dimensions checked mod 2^64 and mod P; CRT")
    return out
