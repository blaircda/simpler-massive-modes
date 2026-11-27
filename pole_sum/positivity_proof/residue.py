"""
Residue (m-sum) expansion of the heads, from PROOF_Z.md Lemmas Z1-Z3 and Lemma 7.0.

For a class (N; lambda_8) with l = l_2 > 0, lambda_8 <-> dominant (l, nu) under SO(2) x SO(6), and
delta = N - l >= 0, the heads generating function in D = n - N is

    G_delta(l, nu) = sum_k (-1)^k q^((k-1) N) mult_lambda S_k
                   = sum_{m >= 2} q^(m l) [chi_nu] pi_{2l} U_m^(delta),
    U_m^(delta) = sum_{k=1}^m (q^((k-1)(delta+1)) - q^((k-1) delta)) b(m, k),

with b(m, k) = zeta_m W_k(q^-m) at v = +q^(-m/2) (Lemma 7.0 closed form, eps = +1) and pi_{2l} the
projection onto tensor (2l even) or spinor (2l odd) SO(6) weights.  (Derivation: PROOF_POS.md, sec. 2.)
Only k <= m/2 (s = m - 2k >= 0) is built; b(m, m+1-k) = -b(m, k) (Lemma Z3) supplies the rest.

Reads no data.
"""
import numpy as np

import so6ser as S


class Residues:
    def __init__(self, G, cmax=10):
        """G: doubled grade (t = q^(1/2)) to which every b(m, k) is computed; exact for SO(6) weights
        of max-coordinate <= cmax (doubled), i.e. for [chi_nu] with nu_1 <= cmax - 8."""
        self.G = G
        self.ring = S.Ring(G, cmax=cmax)
        r = self.ring
        B = r.one()
        for j in range(1, G // 2 + 1):
            B = r.div_det6(B, j)
        self.base = B          # prod_{j>=1} 1/det_6(1 - q^j g)
        self._cache = {}

    def scal_inv_qpoch(self, F, lo, hi):
        """F / prod_{j=lo}^{hi} (1 - q^j)  (hi = None: to infinity)."""
        r = self.ring
        j = lo
        while 2 * j <= r.G and (hi is None or j <= hi):
            F = r.div_scalar_1m(F, 2 * j)
            j += 1
        return F

    def b(self, m, k, cache=True):
        key = (m, k)
        if key in self._cache:
            return self._cache[key]
        r = self.ring
        s = m - 2 * k
        assert s >= 0 and k >= 1
        # exponents (in q) of prod_y (1 + y q^e), e = (1-s)/2 + i, i >= 0
        neg = []
        zero = False
        pos4 = []          # doubled exponents of 4-type binomials
        pos4b = []         # doubled exponents of 4bar-type binomials
        i = 0
        while True:
            e2 = (1 - s) + 2 * i          # doubled exponent
            if e2 > r.G:
                break
            if e2 < 0:
                neg.append(e2)
                pos4b.append(-e2)
            elif e2 == 0:
                zero = True
            else:
                pos4.append(e2)
            i += 1
        # (-y q^((s+3)/2); q)_(k-1)
        for i in range(k - 1):
            e2 = (s + 3) + 2 * i
            if e2 <= r.G:
                pos4.append(e2)
        # prod_{i>=1} (1 + q^(i+(m+1)/2) y^-1)
        i = 1
        while 2 * i + m + 1 <= r.G:
            pos4b.append(2 * i + m + 1)
            i += 1
        offset = (s * s + s + 2) + 4 * sum(neg)    # doubled: 2 * [(s^2+s+2)/2 + 4 * sum(e<0)]
        assert offset >= 0
        if offset > r.G:
            out = r.zero()
            if cache:
                self._cache[key] = out
            return out
        F = self.base.copy()
        # remove 1/det6 at j = k and j = m+1-k: multiply by det6(1 - q^j g) = prod_w (1 - e^w q^j)
        for j in (k, m + 1 - k):
            if 2 * j <= r.G:
                for w in S.W6:
                    F = F - (np.concatenate([np.zeros_like(F[:2 * j]), r.shift(F[:r.G + 1 - 2 * j], w)]))
        for a in pos4:
            F = r.times_prod_y(F, S.W4, a)
        for a in pos4b:
            F = r.times_prod_y(F, S.W4b, a)
        if zero:
            F = r.times_prod_y(F, S.W4, 0)
        # scalars
        F = r.times_scalar(F, {0: 1, 2 * (s + 1): -1})                # (1 - q^(s+1))
        F = r.div_scalar_1m(F, 2)                                     # 1/(1-q)
        F = self.scal_inv_qpoch(F, 1, m - 2)                          # 1/(q;q)_(m-2)
        F = self.scal_inv_qpoch(F, 1, None)                           # 1/(q;q)_inf
        F = self.scal_inv_qpoch(F, m + 2, None)                       # 1/(q^(m+2);q)_inf
        F = r.times_scalar(F, {0: 1, 2 * k: -1})                      # (1 - q^k)
        F = r.times_scalar(F, {0: 1, 2 * (m + 1 - k): -1})            # (1 - q^(m+1-k))
        F = r.div_scalar_1m(F, 2 * m)
        F = r.div_scalar_1m(F, 2 * (m - 1))
        F = r.times_scalar(F, {offset: (-1) ** s})
        if cache:
            self._cache[key] = F
        return F

    def U(self, m, delta, proj):
        """pi U_m^(delta) as a weight series (proj: 'spinor' or 'tensor')."""
        r = self.ring
        tot = r.zero()
        for k in range(1, m // 2 + 1):
            kk = m + 1 - k
            poly = {}
            for kq, sg in ((k, 1), (kk, -1)):
                for d, c in ((2 * (kq - 1) * (delta + 1), 1), (2 * (kq - 1) * delta, -1)):
                    poly[d] = poly.get(d, 0) + sg * c
            poly = {d: c for d, c in poly.items() if c and d <= r.G}
            if poly:
                tot = tot + r.times_scalar(self.b(m, k), poly)
        return S.spinor_part(r, tot) if proj == "spinor" else S.tensor_part(r, tot)
