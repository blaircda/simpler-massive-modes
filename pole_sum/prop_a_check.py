"""
Direct SO(9) check of Proposition A (pole_sum/PROOF_A_B.md): every start is a finite alternating
sum over the Regge poles,

    c(D, N; mu) = sum_{k>=2} (-1)^k mult_mu [q^(D-(k-1)N)] c_k R_k,      N > mu_1,
    c_k R_k = q^((k-1)(k-2)/2) / ((1-q)...(1-q^(k-2))) * R_k,

with R_k the S17 Fock space

    R_k = q^(p_k) prod_{1<=m<k/2} det_8(1+q^(k/2-m) g) [1+7+8]_(k even)
          prod_{j=1}^{k-1} 1/det_7(1-q^j g) prod_{j>=k+1} 1/((1-q^j) det_7(1-q^j g))
          prod_{j>=k/2+1} det_8(1+q^j g).

c_k R_k is built here as an SO(7) character directly from this product (B3 dominant weights, doubled
coordinates and grades); it does not use S_k or Lemma B.  The lowest grade of c_k R_k is
e_k = floor(k/2) + 1 (asserted).  Compared with
  (1) the starts of uplift_structure/data/q_spin_D22.json (S16: Q computed from the light cone, every
      level, top distance D <= 22), every (D, N, mu) with N > mu_1, zero and non-zero;
  (2) the starts r9_n(N, mu) - r9_(n-1)(N-1, mu), N > mu_1, of the data, every n <= nmax;
  (3) the multiplicities themselves, at every SO(9) dominant weight (edges included), n <= nmax:
      r9_n(N, mu) = mult_mu [q^(n-N)] R_1 + sum_{k>=2} (-1)^(k-1) mult_mu [q^(n-kN)] q^(k-1)/(1-q^(k-1)) c_k R_k,
      R_1 = Z_Regge (S15).  This is the z^N coefficient of Proposition A, read at a dominant weight.
Usage: prop_a_check.py [--nmax 40] [--data path]
"""
import argparse
import itertools
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "so10_uplift"))
sys.path.insert(0, os.path.join(ROOT, "uplift_structure"))
from weights import DomTable  # noqa: E402

V7 = [tuple(2 * s if i == j else 0 for i in range(3)) for j in range(3) for s in (1, -1)] + [(0, 0, 0)]
SP8 = list(itertools.product((1, -1), repeat=3))


def e_k(k):
    return k // 2 + 1


def p_k(k):
    return k - 4 * sum(k / 2 - m for m in range(1, (k + 1) // 2) if m < k / 2)


def exterior(ws):
    out = {}
    for i in range(1, len(ws) + 1):
        d = {}
        for c in itertools.combinations(ws, i):
            s = tuple(sum(x) for x in zip(*c))
            d[s] = d.get(s, 0) + 1
        out[i] = d
    return out


EXT7, EXT8 = exterior(V7), exterior(SP8)


class B3:
    def __init__(self, Gmax):
        self.T = DomTable("B", 3, (Gmax + 10) ** 2)

    def mul(self, f, chi):
        out = self.T.zeros()
        for w, m in chi.items():
            out += m * f[self.T.gather(w)]
        return out

    def boson_inv(self, F, a, ext):                     # 1/det(1 - t^a g), ascending
        for d in range(a, len(F)):
            acc = F[d]
            for i, chi in ext.items():
                if a * i > d:
                    break
                acc = acc + (1 if i % 2 else -1) * self.mul(F[d - a * i], chi)
            F[d] = acc

    def fermion(self, F, a):                            # det_8(1 + t^a g), descending
        for d in range(len(F) - 1, a - 1, -1):
            acc = F[d]
            for i, chi in EXT8.items():
                if a * i > d:
                    break
                acc = acc + self.mul(F[d - a * i], chi)
            F[d] = acc

    @staticmethod
    def scalar_inv(F, a):                               # 1/(1 - t^a)
        for d in range(a, len(F)):
            F[d] = F[d] + F[d - a]

    def ckRk(self, k, G):
        """c_k R_k / q^(e_k) at doubled grades 0..G, as B3 weight multiplicities."""
        T = self.T
        F = [T.zeros() for _ in range(G + 1)]
        F[0][T.index[(0, 0, 0)]] = 1
        for j in range(1, G // 2 + 1):
            if j != k:
                self.boson_inv(F, 2 * j, EXT7)
            if j >= k + 1:
                self.scalar_inv(F, 2 * j)
        for i in range(1, k - 1):                       # 1/((1-q)...(1-q^(k-2)))
            self.scalar_inv(F, 2 * i)
        m = 1
        while 2 * m < k:                                # low fermions, doubled grade k - 2m
            self.fermion(F, k - 2 * m)
            m += 1
        a = k + 2                                       # high fermions, doubled grade k + 2i
        while a <= G:
            self.fermion(F, a)
            a += 2
        if k % 2 == 0:                                  # ground states 1 + 7 + 8
            gs = {(0, 0, 0): 2}
            for w in V7[:6] + SP8:
                gs[w] = gs.get(w, 0) + 1
            F = [self.mul(f, gs) for f in F]
        # lowest grade: (k-1)(k-2)/2 + p_k must equal e_k
        assert (k - 1) * (k - 2) / 2 + p_k(k) == e_k(k), k
        return F


def scalar_dims(k, G):
    F = [0] * (G + 1)
    F[0] = 1

    def inv(a, times):
        for _ in range(times):
            for d in range(a, G + 1):
                F[d] += F[d - a]

    def ferm(a):
        for _ in range(8):
            for d in range(G, a - 1, -1):
                F[d] += F[d - a]
    for j in range(1, G // 2 + 1):
        if j != k:
            inv(2 * j, 7)
        if j >= k + 1:
            inv(2 * j, 1)
    for i in range(1, k - 1):
        inv(2 * i, 1)
    m = 1
    while 2 * m < k:
        ferm(k - 2 * m)
        m += 1
    a = k + 2
    while a <= G:
        ferm(a)
        a += 2
    if k % 2 == 0:
        F = [16 * x for x in F]
    return F


def orbit_B3(w):
    s = set()
    for p in itertools.permutations(w):
        for sg in itertools.product((1, -1), repeat=3):
            s.add(tuple(p[i] * sg[i] for i in range(3)))
    return len(s)


def build(nmax, log):
    """{k: {doubled grade of c_k R_k: {B3 irrep (A,B,C) doubled: mult}}}, k >= 1, doubled grades <= 2 nmax.
    (c_1 R_1 = R_1 = Z_Regge.)"""
    ks = [k for k in range(1, 2 * nmax + 1) if 2 * nmax - 2 * e_k(k) >= 0]
    Gmax = max(2 * nmax - 2 * e_k(k) for k in ks)
    B = B3(Gmax)
    orb = np.array([orbit_B3(tuple(int(x) for x in w)) for w in B.T.W] + [0], dtype=np.int64)
    out = {}
    for k in ks:
        G = 2 * nmax - 2 * e_k(k)
        F = B.ckRk(k, G)
        ref = scalar_dims(k, G)
        ser = {}
        for d, f in enumerate(F):
            assert int((f * orb).sum()) == ref[d], (k, d)
            irr = B.T.decompose(f)
            nz = np.nonzero(irr[:B.T.size])[0]
            if len(nz):
                ser[d + 2 * e_k(k)] = {tuple(int(x) for x in B.T.W[i]): int(irr[i]) for i in nz}
        assert min(ser) == 2 * e_k(k), (k, min(ser))
        ser["top"] = G + 2 * e_k(k)                     # highest doubled grade built
        out[k] = ser
    log(f"built c_k R_k for k = 1..{max(ks)} (doubled grades <= {Gmax}); dimensions checked")
    return out


def predict(S, D2, N2, mu):
    tot = 0
    for k, ser in S.items():
        if k == 1:
            continue
        g2 = D2 - (k - 1) * N2
        if g2 < 2 * e_k(k):
            continue
        assert g2 <= ser["top"], f"grade {g2} of c_{k} R_{k} not built; raise --nmax"
        tot += (1 if k % 2 == 0 else -1) * ser.get(g2, {}).get(mu, 0)
    return tot


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nmax", type=int, default=40)
    ap.add_argument("--data", default=os.path.join(ROOT, "uplift_structure", "data", "r9_to40.json"))
    ap.add_argument("--qspin", default=os.path.join(ROOT, "uplift_structure", "data", "q_spin_D22.json"))
    args = ap.parse_args()
    t0 = time.time()

    def log(s):
        print(s, flush=True)

    S = build(args.nmax, log)
    shapes = sorted({mu for ser in S.values() for d, cl in ser.items() if d != "top" for mu in cl})

    # (1) q_spin_D22: c(D, e; mu) for e > mu_1, every level
    qs = json.load(open(args.qspin))
    stored = {}
    for D2, mu, lst in qs["starts"]:
        for e2, c in lst:
            stored[(D2, tuple(mu), e2)] = c
    allmu = sorted(set(shapes) | {k[1] for k in stored})
    bad, nz, tot = [], 0, 0
    for D2 in range(1, 2 * qs["Dmax"] + 1):
        for mu in allmu:
            for e2 in range(mu[0] + 2, D2 + 1, 2):      # e > mu_1, same parity as mu
                p = predict(S, D2, e2, mu)
                s = stored.get((D2, mu, e2), 0)
                tot += 1
                nz += (s != 0)
                if p != s:
                    bad.append((D2, mu, e2, s, p))
    log(f"(1) q_spin_D22 (D <= {qs['Dmax']}, every level): {tot} starts compared ({nz} non-zero): "
        + ("all agree" if not bad else f"{len(bad)} DIFFER, e.g. {bad[:5]}"))

    # (2) data starts, n <= nmax
    from regge_stress import load_R9
    Nd, r9, _ = load_R9(args.data)
    Nd = min(Nd, args.nmax)
    bad2, nz2, tot2 = [], 0, 0
    for n in range(1, Nd + 1):
        prev = r9.get(n - 1, {})
        keys = {l for l in r9[n] if l[0] > l[1]} | {(l[0] + 2,) + l[1:] for l in prev if l[0] + 2 > l[1]}
        for N2 in range(1, 2 * n + 1):
            for mu in shapes:
                if mu[0] < N2 and (mu[0] - N2) % 2 == 0:
                    keys.add((N2,) + mu)
        for l in keys:
            N2, mu = l[0], l[1:]
            s = r9[n].get(l, 0) - prev.get((N2 - 2,) + mu, 0)
            p = predict(S, 2 * n - N2, N2, mu)
            tot2 += 1
            nz2 += (s != 0)
            if p != s:
                bad2.append((n, l, s, p))
    log(f"(2) data starts, n <= {Nd}: {tot2} compared ({nz2} non-zero): "
        + ("all agree" if not bad2 else f"{len(bad2)} DIFFER, e.g. {sorted(bad2)[:5]}"))
    # (3) r9_n(N, mu) at every dominant weight
    def mult(n, N2, mu):
        tot = S[1].get(2 * n - N2, {}).get(mu, 0)
        for k, ser in S.items():
            if k == 1:
                continue
            g2 = 2 * n - k * N2
            j = 1                                       # q^(k-1)/(1-q^(k-1)) = sum_{j>=1} q^(j(k-1))
            while g2 - 2 * j * (k - 1) >= 2 * e_k(k):
                gg = g2 - 2 * j * (k - 1)
                assert gg <= ser["top"]
                tot += (1 if k % 2 else -1) * ser.get(gg, {}).get(mu, 0)
                j += 1
        return tot
    bad3, nz3, tot3, edge = [], 0, 0, 0
    for n in range(1, Nd + 1):
        keys = set(r9[n])
        for N2 in range(0, 2 * n + 1):
            for mu in shapes:
                if mu[0] <= N2 and (mu[0] - N2) % 2 == 0:
                    keys.add((N2,) + mu)
        for l in keys:
            s = r9[n].get(l, 0)
            p = mult(n, l[0], l[1:])
            tot3 += 1
            nz3 += (s != 0)
            edge += (l[0] == l[1] and s != 0)
            if p != s:
                bad3.append((n, l, s, p))
    log(f"(3) r9_n(N, mu) at every dominant weight, n <= {Nd}: {tot3} compared ({nz3} non-zero, {edge} of them "
        f"on the edge N = mu_1): " + ("all agree" if not bad3 else f"{len(bad3)} DIFFER, e.g. {sorted(bad3)[:5]}"))
    log(f"[{time.time() - t0:.0f}s]")


if __name__ == "__main__":
    main()
