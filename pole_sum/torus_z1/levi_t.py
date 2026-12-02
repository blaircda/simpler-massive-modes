"""
Levi-refined Regge terms: hatS_k refined by the spectral-flow charge N2 of Lemma Z1 and by n_h, N_B,
projected onto SO(8)' classes through the parabolic BGG / Kostant formula (PROOF_Z.md sec. 2).

Formula (copied from ../regge_diff/sk_t.py = ../sk_fast.py / PROOF_Z.md sec. 1):

    hatS_k = q^(e_k) (1-q^k)/(1-q) prod_{j>=1, j!=k} 1/det_8v(1 - q^j g)
             * prod_{1<=m<k/2} det_8c(1 + q^(k/2-m) g) * [8_v + 8_s]_(k even) * prod_{i>=1} det_8s(1 + q^(k/2+i) g),
    e_k = floor(k/2) + 1;  hatS_1 = Z_8 (built from this product formula, not from Theorem Z).

Factorisation used here:  hatS_k = q^(e_k) B_k (x) W_k with
    B_k = (1-q^k)/(1-q) * bosons * high 8_s fermions        (an SO(8)'-module; graded by n_h and N_B)
    W_k = window 8_c fermions * ground states 8_v + 8_s      (an SO(2)_x x SO(6) module; graded by N2)
and the charges (NOTE.md sec. 1)
    n_h = number of high 8_s fermions,  N_B = number of 8_v bosons ((1-q^k)/(1-q) carries charge 0),
    N2  = occupation of the Z_8-frame v.4bar family G_k of Lemma Z1:
          window v.4bar fermion (first doubled coordinate +1): +1;  window v^-1.4 fermion (first coord -1): -1;
          +4 per window mode (filled sea);  ground state of doubled x-weight X2: X2 + 2  (0..4).
    Equivalently N2 = X2(W_k) + 4 M_k + 2 [k even], X2(W_k) the doubled SO(2)_x weight carried by W_k.

Class projection (c = 0, no charge on the BGG generators).  For an SO(8)' dominant lambda = (l; nu):
    m_k(lambda) = [x^l chi_nu] det_6(1 - x^-1 g) hatS_k
                = sum_{mu, w in W^P} (-1)^l(w) [mu]B_k * [L_{w.mu} (x) W_k : L_lambda]     (Kostant)
and [L_beta (x) W : L_lambda] by Klimyk over W(D3) = W(SO(6)).  Each (mu, w) group is an honest tensor
multiplicity >= 0; we keep the groups binned by l(w) (C[l], the "E_1" terms) and m_k = sum_l (-1)^l C[l].

Weights: doubled ambient D4 coordinates; coordinate 0 is the SO(2)_x direction (2 l_2), coordinates 1..3 the
SO(6) part.  B_k dominant tables use so10_uplift.weights.DomTable (primitive only, no data).

Output of build(): {k: {lam: {"m": array[D2, nh, nb, n2], "C": array[l, D2, nh, nb, n2]}}} with D2 the doubled
H-grade of hatS_k including q^(e_k).  Reads no data.
"""
import itertools
import os
import sys

import numpy as np
import scipy.sparse as sp

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "so10_uplift"))
from weights import DomTable  # noqa: E402

V8 = [tuple(2 * s if i == k else 0 for i in range(4)) for k in range(4) for s in (1, -1)]
SP = list(itertools.product((1, -1), repeat=4))
S8 = [w for w in SP if w.count(-1) % 2 == 0]
C8 = [w for w in SP if w.count(-1) % 2 == 1]
RHO8 = np.array([6, 4, 2, 0])
RHO6 = np.array([0, 4, 2, 0])          # rho of SO(6) on coordinates 1..3 (doubled)


def e_k(k):
    return k // 2 + 1


def exterior(ws):
    out = {}
    for i in range(1, len(ws) + 1):
        d = {}
        for c in itertools.combinations(ws, i):
            s = tuple(sum(x) for x in zip(*c))
            d[s] = d.get(s, 0) + 1
        out[i] = d
    return out


EXT = {"v": exterior(V8), "s": exterior(S8)}


def window_modes(k):
    return [k - 2 * m for m in range(1, (k + 1) // 2) if 2 * m < k]


def high_modes(k, G):
    return list(range(k + 2, G + 1, 2))


def boson_modes(k, G):
    return [2 * j for j in range(1, G // 2 + 1) if j != k]


def max_count(modes, G, per=8):
    n, tot = 0, 0
    for a in sorted(modes):
        for _ in range(per):
            if tot + a > G:
                return n
            tot += a
            n += 1
    return n


def weyl_D3():
    """W(SO(6)) on coordinates 1..3: (matrix 4x4 acting on doubled weights, det)."""
    out = []
    for p in itertools.permutations(range(3)):
        for sg in itertools.product((1, -1), repeat=3):
            if sg.count(-1) % 2:
                continue
            M = np.zeros((4, 4), dtype=np.int64)
            M[0, 0] = 1
            for i in range(3):
                M[1 + i, 1 + p[i]] = sg[i]
            out.append((M, int(round(np.linalg.det(M)))))
    return out


WD3 = weyl_D3()


class Builder:
    def __init__(self, P):
        self.P = P
        self.T = DomTable("D", 4, (P + 10) ** 2)
        self._mats = {}
        n = self.T.size + 1
        alt = {}
        from weights import alternation_shifts
        for s, c in alternation_shifts("D", 4).items():
            alt[tuple(-a for a in s)] = c
        self.dec = self._matrix(alt)

    def _matrix(self, chi):
        """sparse M with (f @ M.T)[..., i] = sum_w m_w f[..., gather(w)[i]]."""
        T = self.T
        n = T.size + 1
        rows, cols, vals = [], [], []
        for w, m in chi.items():
            g = T.gather(w)
            rows.append(np.arange(n))
            cols.append(g)
            vals.append(np.full(n, m, dtype=np.int64))
        M = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n),
                          dtype=np.int64)
        M.sum_duplicates()
        return M

    def mat(self, kind, i):
        key = (kind, i)
        if key not in self._mats:
            self._mats[key] = self._matrix(EXT[kind][i])
        return self._mats[key]

    @staticmethod
    def apply(M, f):
        sh = f.shape
        f2 = f.reshape(-1, sh[-1])
        return np.asarray((M @ f2.T).T).reshape(sh)

    def B(self, k, G):
        """B_k internal tables F[d, nh, nb, w] (dominant weight multiplicities), d = 0..G."""
        T = self.T
        bm, hm = boson_modes(k, G), high_modes(k, G)
        NH = max_count(hm, G) + 1
        NB = (G // min(bm) if bm else 0) + 1
        F = np.zeros((G + 1, NH, NB, T.size + 1), dtype=np.int64)
        F[0, 0, 0, T.index[(0, 0, 0, 0)]] = 1
        for a in bm:                                     # 1/det_8v(1 - q^a g), N_B += i
            for d in range(a, G + 1):
                acc = F[d].copy()
                for i in range(1, 9):
                    if a * i > d:
                        break
                    term = self.apply(self.mat("v", i), F[d - a * i])
                    sgn = 1 if i % 2 else -1
                    assert i < NB and not term[:, NB - i:].any(), "N_B overflow"
                    acc[:, i:] += sgn * term[:, :NB - i]
                F[d] = acc
        for a in hm:                                     # det_8s(1 + q^a g), n_h += i
            for d in range(G, a - 1, -1):
                acc = F[d].copy()
                for i in range(1, 9):
                    if a * i > d:
                        break
                    term = self.apply(self.mat("s", i), F[d - a * i])
                    assert i < NH and not term[NH - i:].any(), "n_h overflow"
                    acc[i:] += term[:NH - i]
                F[d] = acc
        if k > 1:                                        # (1 - q^k)/(1 - q), charge 0
            for d in range(G, 1, -1):
                for i in range(1, k):
                    if d - 2 * i < 0:
                        break
                    F[d] += F[d - 2 * i]
        F[..., T.ZERO] = 0
        return F

    def check_dims(self, k, F):
        """dimension of B_k (summed over charges) against an independent scalar recurrence."""
        T = self.T
        if not hasattr(self, "orbit"):
            self.orbit = np.array([orbit_size_D4(tuple(int(x) for x in w)) for w in T.W] + [0], dtype=object)
        G = F.shape[0] - 1
        ref = scalar_dims_B(k, G)
        tot = F.sum(axis=(1, 2))
        for d in range(G + 1):
            nz = np.nonzero(tot[d])[0]
            got = int(sum(int(x) * int(o) for x, o in zip(tot[d][nz], self.orbit[nz])))
            assert got == ref[d], (k, d, got, ref[d])

    def irr(self, F):
        """irreducible multiplicities, in place, slice by slice."""
        for d in range(F.shape[0]):
            F[d] = self.apply(self.dec, F[d])
        F[..., self.T.ZERO] = 0
        return F


def W_entries(k, G):
    """window x ground Levi module: {(d2, n2): {omega (doubled D4 weight): mult}}, d2 <= G."""
    cur = {(0, 0, (0, 0, 0, 0)): 1}
    M = 0
    for a in window_modes(k):
        M += 1
        for w in C8:
            dn = 1 if w[0] > 0 else -1
            new = dict(cur)
            for (d, n, om), v in cur.items():
                if d + a > G:
                    continue
                key = (d + a, n + dn, tuple(o + x for o, x in zip(om, w)))
                new[key] = new.get(key, 0) + v
            cur = new
    c0 = 4 * M
    if k % 2 == 0:
        new = {}
        for (d, n, om), v in cur.items():
            for w in V8 + S8:
                key = (d, n + w[0] + 2, tuple(o + x for o, x in zip(om, w)))
                new[key] = new.get(key, 0) + v
        cur = new
    out = {}
    for (d, n, om), v in cur.items():
        out.setdefault((d, n + c0), {})[om] = v
    return out


def scalar_dims_B(k, G):
    F = [0] * (G + 1)
    F[0] = 1
    for a in boson_modes(k, G):
        for _ in range(8):
            for d in range(a, G + 1):
                F[d] += F[d - a]
    for a in high_modes(k, G):
        for _ in range(8):
            for d in range(G, a - 1, -1):
                F[d] += F[d - a]
    if k > 1:
        for d in range(G, -1, -1):
            F[d] = sum(F[d - 2 * i] for i in range(k) if d - 2 * i >= 0)
    return F


def orbit_size_D4(w):
    s = set()
    for p in itertools.permutations(w):
        for sg in itertools.product((1, -1), repeat=4):
            if sg.count(-1) % 2 == 0:
                s.add(tuple(p[i] * sg[i] for i in range(4)))
    return len(s)


def extract(Bld, Birr, Wd, lams, G, reduce=False):
    """m_k / C_k for the SO(8)' dominant classes lams (list of doubled tuples) at internal grades d <= G.
    Returns C[lam_index, l, d, nh, nb, n2] (int64); with reduce=True only m[lam_index, d] summed over all
    charges (sum_l (-1)^l C[l])."""
    T = Bld.T
    L = np.array(lams, dtype=np.int64)                  # (NL, 4)
    NL = len(lams)
    _, NH, NB, _ = Birr.shape
    N2max = max(n for (_, n) in Wd) + 1
    if reduce:
        Bsum = Birr.sum(axis=(1, 2))                       # (G+1, size+1)
        C = np.zeros((NL, G + 1), dtype=np.int64)
    else:
        C = np.zeros((NL, 7, G + 1, NH, NB, N2max), dtype=np.int64)
    for (d2, n2), oms in Wd.items():
        if d2 > G:
            continue
        Om = np.array(list(oms.keys()), dtype=np.int64)   # (NO, 4)
        mult = np.array(list(oms.values()), dtype=np.int64)
        for U, du in WD3:
            lr = (L + RHO6) @ U.T - RHO6                  # u(lam + rho6) - rho6, (NL, 4)
            beta = lr[:, None, :] - Om[None, :, :]        # (NL, NO, 4)
            b = beta.reshape(-1, 4)
            ok = (b[:, 1] >= b[:, 2]) & (b[:, 2] >= np.abs(b[:, 3]))
            g = b + RHO8
            for i in (1, 2, 3):
                ok &= (g[:, 0] != g[:, i]) & (g[:, 0] != -g[:, i])
            if not ok.any():
                continue
            idx = np.nonzero(ok)[0]
            gg = g[idx]
            ell = (gg[:, [0]] < gg[:, 1:]).sum(axis=1) + (gg[:, [0]] < -gg[:, 1:]).sum(axis=1)
            mu = T.dominate(gg) - RHO8
            mi = T.lookup(mu)
            keep = mi != T.ZERO
            if not keep.any():
                continue
            idx, ell, mi = idx[keep], ell[keep], mi[keep]
            li, oi = idx // len(Om), idx % len(Om)
            coef = du * mult[oi]
            D1 = G - d2 + 1
            key = li * 7 + ell
            if reduce:
                A = sp.csr_matrix((coef * (-1) ** ell, (li, np.arange(len(li)))), shape=(NL, len(li)),
                                  dtype=np.int64)
                C[:, d2:d2 + D1] += np.asarray(A @ Bsum[:D1][:, mi].T)
                continue
            for c0 in range(0, len(key), 4000):
                sl = slice(c0, c0 + 4000)
                n = len(key[sl])
                A = sp.csr_matrix((coef[sl], (key[sl], np.arange(n))), shape=(NL * 7, n), dtype=np.int64)
                vals = Birr[:D1][:, :, :, mi[sl]]                     # (D1, NH, NB, n)
                vals = np.moveaxis(vals, -1, 0).reshape(n, -1)
                add = np.asarray(A @ vals).reshape(NL, 7, D1, NH, NB)
                C[:, :, d2:d2 + D1, :, :, n2] += add
    return C


def build(P, lams, kmax=None, log=print, check=True, reduce=False, chunk=400):
    """{k: {lam: C[l, D2, nh, nb, n2]}} for k = 1..kmax at doubled H-grade D2 <= P (exact).
    reduce=True: {k: {lam: m[D2]}} summed over all charges (validation mode; lams processed in chunks)."""
    Bld = Builder(P)
    out = {}
    k = 1
    while True:
        if kmax is not None and k > kmax:
            break
        G = P - 2 * e_k(k)
        if G < 0:
            break
        F = Bld.B(k, G)
        if check:
            Bld.check_dims(k, F)
        Birr = Bld.irr(F)
        assert (Birr[..., :Bld.T.size] >= 0).all(), f"B_{k} not genuine"
        Wd = W_entries(k, G)
        sh = 2 * e_k(k)
        res = {}
        if reduce:
            for c0 in range(0, len(lams), chunk):
                sub = lams[c0:c0 + chunk]
                C = extract(Bld, Birr, Wd, sub, G, reduce=True)
                for i, lam in enumerate(sub):
                    if C[i].any():
                        m = np.zeros(P + 1, dtype=np.int64)
                        m[sh:sh + G + 1] = C[i]
                        res[lam] = m
        else:
            C = extract(Bld, Birr, Wd, lams, G)
            assert (C >= 0).all(), f"E_1 terms of sector {k} negative (Klimyk grouping broken)"
            for i, lam in enumerate(lams):
                if C[i].any():
                    CC = np.zeros((7, P + 1) + C.shape[3:], dtype=np.int64)
                    CC[:, sh:sh + G + 1] = C[i]
                    res[lam] = CC
        out[k] = res
        log(f"  sector {k}: depth {G}, B shape {F.shape[1:3]}, W groups {len(Wd)}, classes with content {len(res)}")
        del F, Birr
        k += 1
    return out


def m_of(CC):
    """m = sum_l (-1)^l C[l]."""
    s = np.array([(-1) ** l for l in range(7)])
    return np.tensordot(s, CC, axes=(0, 0))


if __name__ == "__main__":
    import pickle
    import time
    P = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    TARGETS = [(1, 1, 1, 1), (1, 1, 1, -1), (0, 0, 0, 0), (2, 0, 0, 0), (3, 1, 1, 1), (3, 1, 1, -1),
               (5, 5, 1, 1), (5, 5, 1, -1), (7, 7, 7, 1), (7, 7, 7, -1)]
    t0 = time.time()
    tab = build(P, TARGETS)
    HERE = os.path.dirname(os.path.abspath(__file__))
    fn = os.path.join(HERE, "results", f"levi_P{P}.pkl")
    with open(fn, "wb") as fh:
        pickle.dump({"P": P, "targets": TARGETS, "C": tab}, fh)
    print(f"wrote {fn} [{time.time() - t0:.0f}s]")
