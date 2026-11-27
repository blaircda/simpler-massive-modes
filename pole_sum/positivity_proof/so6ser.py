"""
SO(6)-character-valued power series in t = q^(1/2), as dense weight arrays.

A series is an int64 (or object) numpy array F[d, a, b, c]: d = power of t (doubled grade, 0..G),
(a, b, c) = doubled D3 weight, shifted by R (box [-R, R]^3).  All operations only *add* weights
(no division by a character), so a weight outside the box can only re-enter through a later factor;
see Ring.__init__ for the box radius.

Conventions (as in PROOF_Z.md / sk_fast.py): the SO(6) spinor 4 has the doubled weights (+-1,+-1,+-1)
with an even number of minus signs, 4bar the odd ones; 6 = (+-2,0,0) and permutations.

Reads no data.
"""
import itertools

import numpy as np

W4 = [w for w in itertools.product((1, -1), repeat=3) if w.count(-1) % 2 == 0]
W4b = [w for w in itertools.product((1, -1), repeat=3) if w.count(-1) % 2 == 1]
W6 = [tuple(2 * s if i == j else 0 for i in range(3)) for j in range(3) for s in (1, -1)]


class Ring:
    def __init__(self, G, R=None, dtype=np.int64, strict=False, cmax=10):
        """strict=False: weights leaving the box are dropped silently.  This is exact for every final
        weight with max-coordinate <= cmax (doubled) provided R > (G + cmax + 4)/2: at doubled grade d
        every partial product has weights of max-coordinate <= d + 2 (the only grade-0 factor is
        prod_y (1 + y), coordinates <= 2, used at most once), and a weight of coordinate c at grade d can
        reach coordinate <= cmax by grade G only if c - cmax <= G - d + 2 (every other factor moves a
        coordinate by at most its doubled grade; scalar factors move no weight); both together force
        c <= (G + cmax + 4)/2."""
        self.G = G
        self.strict = strict
        self.cmax = cmax
        self.R = R if R is not None else (G + cmax + 4) // 2 + 1
        self.L = 2 * self.R + 1
        self.dtype = dtype

    def zero(self):
        return np.zeros((self.G + 1, self.L, self.L, self.L), dtype=self.dtype)

    def one(self, d=0):
        F = self.zero()
        if d <= self.G:
            F[d, self.R, self.R, self.R] = 1
        return F

    def shift(self, A, w):
        """A * e^w (weights only), A: [..., L, L, L]."""
        out = np.zeros_like(A)
        src = []
        dst = []
        for x in w:
            if x >= 0:
                src.append(slice(0, self.L - x))
                dst.append(slice(x, self.L))
            else:
                src.append(slice(-x, self.L))
                dst.append(slice(0, self.L + x))
        # boundary check: nothing may fall off
        sl = [slice(None)] * (A.ndim - 3)
        out[tuple(sl + dst)] = A[tuple(sl + src)]
        if self.strict:
            assert np.abs(A).sum() == np.abs(out).sum(), "weight box overflow"
        return out

    def times_binom(self, F, w, a):
        """F * (1 + e^w t^a), a >= 0 (doubled grade)."""
        if a == 0:
            return F + self.shift(F, w)
        out = F.copy()
        if a <= self.G:
            out[a:] += self.shift(F[:self.G + 1 - a], w)
        return out

    def times_prod_y(self, F, ws, a):
        """F * prod_{w in ws} (1 + e^w t^a)."""
        for w in ws:
            F = self.times_binom(F, w, a)
        return F

    def div_boson(self, F, w, a):
        """F / (1 - e^w t^a), a >= 1: X_d = F_d + e^w X_(d-a)."""
        X = F.copy()
        for d in range(a, self.G + 1):
            X[d] += self.shift(X[d - a][None], w)[0]
        return X

    def div_det6(self, F, j):
        """F / det_6(1 - q^j g)."""
        for w in W6:
            F = self.div_boson(F, w, 2 * j)
        return F

    def times_scalar(self, F, poly):
        """F * sum_d poly[d] t^d (poly: dict d -> coeff, d may be negative only if it stays >= 0 in range)."""
        out = self.zero()
        for d, c in poly.items():
            if c == 0:
                continue
            if d >= 0:
                if d <= self.G:
                    out[d:] += c * F[:self.G + 1 - d]
            else:
                assert not F[:(-d)].any(), "negative shift would drop terms"
                out[:self.G + 1 + d] += c * F[-d:]
        return out

    def div_scalar_1m(self, F, a):
        """F / (1 - t^a)."""
        X = F.copy()
        for d in range(a, self.G + 1):
            X[d] += X[d - a]
        return X


DW = []
for p in itertools.permutations(range(3)):
    sgn_p = np.linalg.det(np.eye(3)[list(p)])
    for sg in itertools.product((1, -1), repeat=3):
        if sg.count(-1) % 2 == 0:
            DW.append((p, sg, int(round(sgn_p))))
RHO = (4, 2, 0)   # doubled rho of D3


def wact(w, v):
    p, sg, _ = w
    return tuple(sg[i] * v[p[i]] for i in range(3))


def irr_mult(ring, A, nu):
    """[chi_nu] of a weight array A[L,L,L] (or [..., L,L,L]): sum_w eps(w) M(nu + rho - w rho)."""
    tot = 0
    for w in DW:
        wr = wact(w, RHO)
        mu = tuple(nu[i] + RHO[i] - wr[i] for i in range(3))
        if max(abs(x) for x in mu) > ring.R:
            continue
        idx = tuple(x + ring.R for x in mu)
        tot = tot + w[2] * A[(Ellipsis,) + idx]
    return tot


def spinor_part(ring, F):
    """Projection onto half-integral (odd doubled) SO(6) weights."""
    out = np.zeros_like(F)
    par = (np.arange(ring.L) - ring.R) % 2
    mask = par[:, None, None] * par[None, :, None] * par[None, None, :]
    out[..., mask == 1] = F[..., mask == 1]
    return out


def tensor_part(ring, F):
    out = np.zeros_like(F)
    par = (np.arange(ring.L) - ring.R) % 2
    mask = (1 - par)[:, None, None] * (1 - par)[None, :, None] * (1 - par)[None, None, :]
    out[..., mask == 1] = F[..., mask == 1]
    return out
