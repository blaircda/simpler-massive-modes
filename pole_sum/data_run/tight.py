"""
Tight series (N = 1/2 spinor edge head; singlet line) from the residue form of PROOF_POS.md Cor. 4,
which rests on PROOF_Z.md Lemma 7.0 / Lemma 3.  Exact, modulo a list of primes (combine with CRT in
tight_combine.py).  Reads no data.

Formula (doubled grades, t = q^(1/2)).  For an edge class (l; nu), l = l_2 = N:
    E(q) = sum_{k>=1, s>=0} (-1)^s q^{(2k+s) l + k - 1} (1 - q^{s+1}) [chi_nu] B(k, s),     m = 2k + s,
    B(k,s) = (-1)^s b(m,k)  (Lemma 3: manifestly positive), b(m,k) as in ../positivity_proof/residue.py:
    B = q^{off} (1-q^{s+1})/(1-q) / ((q;q)_{m-2} (q;q)_inf (q^{m+2};q)_inf)
          * (1-q^k)(1-q^{m+1-k}) / ((1-q^m)(1-q^{m-1}))
          * C * D_k * D_{k+s+1} * Z_s * Y-fermions,
    C = prod_{j>=1} 1/det_6(1 - q^j g),  D_j = det_6(1 - q^j g),
    off = (s^2+s+2)/2 + 4 * (sum of the negative exponents e = (1-s)/2 + i < 0),
    Z_s = prod_{y in 4}(1 + y) if s odd (the e = 0 factor), else 1,
    fermions: 4 at every positive exponent e = (1-s)/2 + i;  4bar at |e| for every negative e;
              4 at (s+3)/2 + i, 0 <= i <= k-2;  4bar at (m+1)/2 + i, i >= 1.
  Scalars collapse: 1/((q;q)_{m-2}(q^{m+2};q)_inf) * 1/((1-q^m)(1-q^{m-1})) = (1-q^{m+1})/(q;q)_inf, so
    term(k,s) = (-1)^s q^{v(k,s)} (1-q^{s+1})^2 (1-q^k)(1-q^{k+s+1})(1-q^{2k+s+1}) [chi_nu](C D_k D_{k+s+1} Z_s Y)
                / ((1-q) (q;q)_inf^2),     v = (2k+s) l + k - 1 + off,
  and the common factor 1/((1-q)(q;q)_inf^2) is applied once, at the end.
  The singlet line is the l = 0 member: there H_1(0) = sum_k q^(k-1) c_k converges absolutely (|a_{m,k}| <= C,
  PROOF_Z Cor. 7.0), so it can be summed over k <= m first, which gives exactly the same formula, and the
  singlet head is A_n(0;0) = [q^n] H_1(0) (PROOF_POS Prop. 1(3); at the edge A = E).
Recursions (only the fermion factors change):
  Y_s(k)   = C * 4[positive class modes] * 4bar[class modes <= (s-1)/2] * 4[(s+3)/2 .. k+(s-1)/2] * 4bar[>= k+(s+3)/2]
  Y_s(k+1) = Y_s(k) * 4(doubled exponent 2k+s+1) / 4bar(2k+s+3)
  Y_{s+2}(1) = Y_s(1) * 4bar(s+1) / 4bar(s+5)
  D_k D_{k'} and Z_s are applied through small tensor-product coefficients on irreducible multiplicities.
Region: weight multiplicities of Y are needed only at weights of max-coordinate <= cmax (alternation around
the small set of rho's), so grade d is computed on cube(G - d + cmax + 2) intersect ball(d + 10) (same
dependency argument as ../positivity_scan/sk_region.py; every factor moves a coordinate by at most its
doubled grade).  Table rows ordered by max coordinate; per-grade prefix arrays.

Usage: tight.py --which spinor|singlet --nmax 120 --primes 0,1 --out results/tight_spinor_n120_p01.npz
"""
import argparse
import itertools
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "so10_uplift"))
from weights import DomTable  # noqa: E402

PRIMES = [2147483647, 2147483629, 2147483587, 2147483579, 2147483563, 2147483549]
BIG = np.iinfo(np.int32).max

W4 = [w for w in itertools.product((1, -1), repeat=3) if w.count(-1) % 2 == 0]
W4b = [w for w in itertools.product((1, -1), repeat=3) if w.count(-1) % 2 == 1]
W6 = [tuple(2 * s if i == j else 0 for i in range(3)) for j in range(3) for s in (1, -1)]
RHO = (4, 2, 0)


def exterior(ws):
    out = {}
    for i in range(1, len(ws) + 1):
        d = {}
        for c in itertools.combinations(ws, i):
            s = tuple(sum(x) for x in zip(*c))
            d[s] = d.get(s, 0) + 1
        out[i] = d
    return out


EXT = {"4": exterior(W4), "4b": exterior(W4b), "6": exterior(W6)}


def weyl_D3():
    out = []
    for p in itertools.permutations(range(3)):
        inv = sum(1 for i in range(3) for j in range(i + 1, 3) if p[i] > p[j])
        for sg in itertools.product((1, -1), repeat=3):
            if sg.count(-1) % 2 == 0:
                out.append((p, sg, (-1) ** inv))
    return out


WD3 = weyl_D3()


def dom3(x):
    a = sorted((abs(v) for v in x), reverse=True)
    if sum(1 for v in x if v < 0) % 2 and a[2] != 0:
        a[2] = -a[2]
    return tuple(a)


def char_mul(A, B):
    out = {}
    for a, x in A.items():
        for b, y in B.items():
            w = tuple(i + j for i, j in zip(a, b))
            out[w] = out.get(w, 0) + x * y
    return out


def char_irrep(nu):
    """Full weight multiset of the D3 irrep nu (doubled), by Freudenthal-free brute force:
    Weyl character = alternating sum / Weyl denominator is awkward; use SU(4)-free method:
    build from products of fundamentals is overkill here, so only the two irreps we need."""
    if nu == (0, 0, 0):
        return {(0, 0, 0): 1}
    if nu == (1, 1, 1):
        return {w: 1 for w in W4}
    if nu == (1, 1, -1):
        return {w: 1 for w in W4b}
    raise ValueError(nu)


def bk3(nu, X):
    """chi_nu (x) X for a weight multiset X, by Brauer-Klimyk: {dominant rho: multiplicity}."""
    out = {}
    for mu, m in X.items():
        x = tuple(nu[i] + mu[i] + RHO[i] for i in range(3))
        for p, sg, det in WD3:
            y = tuple(sg[i] * x[p[i]] for i in range(3))
            if y[0] > y[1] > abs(y[2]):
                r = tuple(y[i] - RHO[i] for i in range(3))
                out[r] = out.get(r, 0) + det * m
                break
    return {r: v for r, v in out.items() if v}


def decompose3(ch):
    """Irreducible multiplicities of a W(D3)-invariant weight multiset (doubled coords)."""
    out = {}
    for lam in ch:
        if not (lam[0] >= lam[1] >= abs(lam[2])):
            continue
        tot = 0
        for p, sg, det in WD3:
            wr = tuple(sg[i] * RHO[p[i]] for i in range(3))
            mu = tuple(lam[i] + RHO[i] - wr[i] for i in range(3))
            tot += det * ch.get(mu, 0)
        if tot:
            out[lam] = tot
    return out


class Region:
    def __init__(self, Gmax, cmax, log):
        self.cmax = cmax
        r = 0
        for d in range(Gmax + 1):
            r = max(r, min(d + 10, int(np.ceil(np.sqrt(3) * (Gmax - d + cmax + 2)))))
        t0 = time.time()
        T = DomTable("D", 3, r * r)
        Wold = T.W
        norm2 = (Wold * Wold).sum(axis=1)
        perm = np.lexsort((norm2, Wold[:, 0]))
        self.W = Wold[perm].astype(np.int64)
        self.W0 = self.W[:, 0].copy()
        self.norm2 = (self.W * self.W).sum(axis=1)
        newpos = np.empty(len(perm) + 1, dtype=np.int64)
        newpos[perm] = np.arange(len(perm))
        newpos[len(perm)] = BIG
        self.T, self.newpos = T, newpos
        self.size = len(perm)
        self.g = {}
        T._cache.clear()
        self.index = {tuple(int(a) for a in w): i for i, w in enumerate(self.W)}
        log(f"D3 table: doubled radius {r}, {self.size} dominant weights [{time.time() - t0:.1f}s]")

    def gather(self, w):
        g = self.g.get(w)
        if g is None:
            X = self.W - np.array(w, dtype=np.int64)
            old = self.T.lookup(self.T.dominate(X))
            g = self.newpos[old].astype(np.int32)
            self.g[w] = g
        return g

    def plan(self, G):
        npre, rows = [], []
        for d in range(G + 1):
            n = int(np.searchsorted(self.W0, min(G - d + self.cmax + 2, d + 10), side="right"))
            npre.append(n)
            rows.append(np.nonzero(self.norm2[:n] <= (d + 10) ** 2)[0])
        return npre, rows


class Series:
    """Weight multiplicities (mod primes) of a W-invariant SO(6) series, grades 0..G, on the region."""

    def __init__(self, R, G, primes):
        self.R, self.G = R, G
        self.p = np.array(primes, dtype=np.int64)
        self.npre, self.rows = R.plan(G)
        self.F = [np.zeros((self.npre[d] + 1, len(primes)), dtype=np.int64) for d in range(G + 1)]

    def copy(self):
        S = Series.__new__(Series)
        S.R, S.G, S.p, S.npre, S.rows = self.R, self.G, self.p, self.npre, self.rows
        S.F = [f.copy() for f in self.F]
        return S

    def shrink(self, G):
        """Restrict to grades <= G and to the (smaller) region of depth G."""
        if G >= self.G:
            return
        npre, rows = self.R.plan(G)
        self.F = [self.F[d][:npre[d] + 1].copy() for d in range(G + 1)]
        for d in range(G + 1):
            self.F[d][npre[d]] = 0
        self.G, self.npre, self.rows = G, npre, rows

    def _take(self, d, g):
        src = self.F[d]
        return src[np.minimum(g, len(src) - 1)]

    def _terms(self, d, rows, ext, a, sign_of_i):
        acc = None
        for i, chi in ext.items():
            if a * i > d:
                break
            sg = sign_of_i(i)
            for w, m in chi.items():
                v = self._take(d - a * i, self.R.gather(w)[rows])
                v = v * (sg * m) if sg * m != 1 else v
                acc = v if acc is None else acc + v
        return acc

    def mul_ferm(self, kind, a):
        """* prod_{y in kind} (1 + y t^a), a >= 1 (descending grades, in place)."""
        for d in range(self.G, a - 1, -1):
            rows = self.rows[d]
            if not len(rows):
                continue
            acc = self._terms(d, rows, EXT[kind], a, lambda i: 1)
            if acc is not None:
                self.F[d][rows] = (self.F[d][rows] + acc) % self.p

    def div_ferm(self, kind, a):
        """/ prod_{y in kind} (1 + y t^a): X_d = F_d - sum_{i>=1} Lambda^i X_{d-ai} (ascending)."""
        for d in range(a, self.G + 1):
            rows = self.rows[d]
            if not len(rows):
                continue
            acc = self._terms(d, rows, EXT[kind], a, lambda i: -1)
            if acc is not None:
                self.F[d][rows] = (self.F[d][rows] + acc) % self.p

    def div_det6(self, a):
        """/ det_6(1 - t^a g): X_d = F_d + sum_i (-1)^(i+1) Lambda^i(6) X_{d-ai} (ascending)."""
        for d in range(a, self.G + 1):
            rows = self.rows[d]
            if not len(rows):
                continue
            acc = self._terms(d, rows, EXT["6"], a, lambda i: 1 if i % 2 else -1)
            if acc is not None:
                self.F[d][rows] = (self.F[d][rows] + acc) % self.p

    def irr(self, rhos_alt):
        """[chi_rho] at every grade: array [G+1, len(rhos), P].  rhos_alt = (allidx, allcoef, starts)."""
        allidx, allcoef, starts = rhos_alt
        out = np.zeros((self.G + 1, len(starts), len(self.p)), dtype=np.int64)
        for d in range(self.G + 1):
            f = self.F[d]
            v = f[np.minimum(allidx, len(f) - 1)] * allcoef[:, None]
            out[d] = np.add.reduceat(v, starts, axis=0) % self.p
        return out


def build(which, nmax, primes, log, custom=None):
    l2 = 1 if which == "spinor" else 0              # doubled l
    # the scan's spinor class is chirality-merged: (l3,l4,|l5|) = (1/2,1/2,1/2) <-> SO(6) 4 + 4bar
    nus = [(1, 1, 1), (1, 1, -1)] if which == "spinor" else [(0, 0, 0)]
    if custom is not None:                          # (doubled l, [doubled SO(6) highest weights])
        l2, nus = custom
    nu = nus
    Gt = 2 * nmax - l2                              # doubled D_max = 2 (nmax - N)
    P = [PRIMES[i] for i in primes]
    pa = np.array(P, dtype=np.int64)

    # ---- tensor coefficients: [chi_nu](chi_rho * Lambda^i 6 * Lambda^j 6 * Z) = [chi_rho](chi_nu * L^i * L^j * Z)
    L6 = {0: {(0, 0, 0): 1}}
    L6.update(EXT["6"])
    Zch = {(0, 0, 0): 1}
    for i, chi in EXT["4"].items():
        for w, m in chi.items():
            Zch[w] = Zch.get(w, 0) + m
    coef = {}
    rhoset = set()
    for z in (0, 1):
        for i in range(7):
            for j in range(7):
                X = char_mul(L6[i], L6[j])
                if z:
                    X = char_mul(X, Zch)
                dec = {}
                for nn in nus:
                    for r, v in bk3(nn, X).items():
                        dec[r] = dec.get(r, 0) + v
                dec = {r: v for r, v in dec.items() if v}
                coef[(z, i, j)] = dec
                rhoset |= set(dec)
    rhos = sorted(rhoset)
    cmax = max(max(abs(x) for x in r) for r in rhos) + 8
    log(f"{which}: nu={nu}, doubled l={l2}, target doubled grade {Gt}, {len(rhos)} rho's, cmax {cmax}, primes {P}")
    Nmat = {z: np.array([[coef[(z, i, j)].get(r, 0) for r in rhos] for i in range(7) for j in range(7)],
                        dtype=np.int64) for z in (0, 1)}

    R = Region(Gt, cmax, log)
    rhos_alt = []
    for r in rhos:
        acc = {}
        for p, sg, det in WD3:
            wr = tuple(sg[i] * RHO[p[i]] for i in range(3))
            mu = dom3(tuple(r[i] + RHO[i] - wr[i] for i in range(3)))
            acc[mu] = acc.get(mu, 0) + det
        idx = np.array([R.index[m] for m, c in acc.items() if c], dtype=np.int64)
        cf = np.array([c for m, c in acc.items() if c], dtype=np.int64)
        rhos_alt.append((idx, cf))
    starts = np.cumsum([0] + [len(i) for i, _ in rhos_alt[:-1]])
    rhos_alt = (np.concatenate([i for i, _ in rhos_alt]), np.concatenate([c for _, c in rhos_alt]), starts)

    def off2(s):
        neg = [(1 - s) + 2 * i for i in range(s) if (1 - s) + 2 * i < 0]
        return (s * s + s + 2) + 4 * sum(neg)

    def v2(k, s):
        return (2 * k + s) * l2 + 2 * (k - 1) + off2(s)

    Eacc = np.zeros((Gt + 1, len(P)), dtype=np.int64)
    Em = {}                                           # per residue index m = 2k + s (for margins)

    def accumulate(Y, k, s):
        """Add term(k,s) (without the global scalar) to Eacc."""
        v = v2(k, s)
        Gk = Gt - v
        M = Y.irr(rhos_alt)[:Gk + 1]                         # [g, rho, P]
        z = s % 2
        Q = np.einsum("ar,grp->agp", Nmat[z], M) % pa         # [(i,j), g, P]
        kk = k + s + 1
        Pser = np.zeros((Gk + 1, len(P)), dtype=np.int64)
        for i in range(7):
            for j in range(7):
                sh = 2 * k * i + 2 * kk * j
                if sh > Gk:
                    continue
                sg = 1 if (i + j) % 2 == 0 else -1
                Pser[sh:] += sg * Q[7 * i + j, :Gk + 1 - sh]
        Pser %= pa
        poly = {0: 1}
        for a in (2 * (s + 1), 2 * (s + 1), 2 * k, 2 * kk, 2 * (2 * k + s + 1)):
            new = {}
            for d, c in poly.items():
                new[d] = new.get(d, 0) + c
                new[d + a] = new.get(d + a, 0) - c
            poly = {d: c for d, c in new.items() if c}
        sgn = 1 if s % 2 == 0 else -1
        m = 2 * k + s
        if m not in Em:
            Em[m] = np.zeros((Gt + 1, len(P)), dtype=np.int64)
        for d, c in poly.items():
            if v + d > Gt:
                continue
            Eacc[v + d:] += (sgn * c) * Pser[:Gt + 1 - v - d]
            Em[m][v + d:] += (sgn * c) * Pser[:Gt + 1 - v - d]
        Eacc[:] %= pa
        Em[m] %= pa

    t0 = time.time()
    nterms = 0
    for par in (0, 1):
        if v2(1, par) > Gt:
            continue
        # base Y_par(1) = C * 4[class modes] * 4bar[>= (par+5)/2]
        G0 = Gt - v2(1, par)
        Y = Series(R, G0, P)
        Y.F[0][R.index[(0, 0, 0)]] = 1
        for j in range(1, G0 // 2 + 1):
            Y.div_det6(2 * j)
        a = 1 if par == 0 else 2
        while a <= G0:
            Y.mul_ferm("4", a)
            a += 2
        a = par + 5
        while a <= G0:
            Y.mul_ferm("4b", a)
            a += 2
        log(f"  base Y_{par}(1) built to doubled grade {G0} [{time.time() - t0:.0f}s]")
        s = par
        while v2(1, s) <= Gt:
            if s > par:
                Y.shrink(Gt - v2(1, s))
                Y.mul_ferm("4b", s - 1)       # 4bar at (s-1)/2  (doubled s-1)
                Y.div_ferm("4b", s + 3)       # remove 4bar at (s+3)/2
            X = Y.copy()
            k = 1
            while v2(k, s) <= Gt:
                if k > 1:
                    X.shrink(Gt - v2(k, s))
                    X.mul_ferm("4", 2 * k + s - 1)     # 4 at k-1+(s+1)/2: doubled 2(k-1)+s+1
                    X.div_ferm("4b", 2 * k + s + 1)    # remove 4bar at (k-1)+(s+3)/2
                accumulate(X, k, s)
                nterms += 1
                k += 1
            log(f"  s={s}: k=1..{k - 1} [{time.time() - t0:.0f}s, {nterms} terms]")
            del X
            s += 2
        del Y
    # global scalar 1/((1-q)(q;q)_inf^2)
    def glob(X):
        X = X.copy()
        for a in [2] + [2 * j for j in range(1, Gt // 2 + 1)] * 2:
            for d in range(a, Gt + 1):
                X[d] = (X[d] + X[d - a]) % pa
        return X
    E = glob(Eacc)
    ms = sorted(Em)
    EM = np.stack([glob(Em[m]) for m in ms]) if ms else np.zeros((0, Gt + 1, len(P)), dtype=np.int64)
    return E, P, Gt, l2, np.array(ms), EM


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--which", required=True, choices=["spinor", "singlet", "custom"])
    ap.add_argument("--l2", type=int, default=None, help="custom: doubled l")
    ap.add_argument("--nu", default=None, help="custom: doubled SO(6) weights 'a,b,c;a,b,c' (summed)")
    ap.add_argument("--nmax", type=int, required=True)
    ap.add_argument("--primes", default="0,1,2,3")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    def log(s):
        print(s, flush=True)

    t0 = time.time()
    primes = [int(x) for x in args.primes.split(",")]
    custom = None
    if args.which == "custom":
        custom = (args.l2, [tuple(int(x) for x in t.split(",")) for t in args.nu.split(";")])
    E, P, Gt, l2, ms, EM = build(args.which, args.nmax, primes, log, custom)
    np.savez_compressed(args.out, E=E, primes=np.array(P), Gt=Gt, l2=l2, which=args.which, nmax=args.nmax,
                        ms=ms, EM=EM)
    import resource
    log(f"saved {args.out}; peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024:.0f} MB, "
        f"total {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
