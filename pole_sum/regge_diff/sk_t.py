"""
Fermion-number-graded Regge terms  hatS_k(t) = S_k(t) / (1 - q^(k-1)),  k >= 1  (hatS_1 = Z_8).

Formula (copied from ../sk_fast.py / FABLE_ASSESSMENT_NOVEMBER.md 3.3, PROOF_Z.md sec. 1), with a fermion
fugacity t on every fermionic factor:

    hatS_k = q^(e_k) (1-q^k)/(1-q) * prod_{j>=1, j != k} 1/det_8v(1 - q^j g) * Phi_k(t),     e_k = floor(k/2)+1,
    Phi_k(t) = prod_{1<=m<k/2} det_8c(1 + t^s_c q^(k/2-m) g) * [8_v + t 8_s]_(k even)
               * prod_{i>=1} det_8s(1 + t q^(k/2+i) g).

For k = 1 this is Z_8 = q prod_{j>=2} 1/det_8v(1-q^j g) prod_{i>=1} det_8s(1 + t q^(i+1/2) g), built here from
the product formula (NOT from Theorem Z).

Two fermion-number conventions (pre-registered in STATUS.md):
    conv = "plus": every fermion has charge +1           (s_c = +1; the brief's t-grading)
    conv = "hole": the window fermions 8_c (modes k/2 - m < k/2) have charge -1 (holes of the spectrally
                   flowed Dirac sea), the high 8_s fermions and the 8_s ground states charge +1 (s_c = -1).
Both agree mod 2.

Storage: dominant D4 weight multiplicities (so10_uplift.weights.DomTable), arrays F[d, f, w] with d the doubled
internal grade (q^(e_k) not included) and f the fermion number (offset).  Recurrences as in sk_fast:
    1/det_8v(1 - q^a g):  X_d = F_d + sum_i (-1)^(i+1) Lambda^i(8_v) X_(d-a i)          (ascending d)
    det_8x(1 + t q^a g):  Y_(d,f) = F_(d,f) + sum_i Lambda^i(8_x) F_(d-a i, f - s i)    (descending d)
Exactness: as in sk_fast, weights at doubled grade d have doubled norm <= d + 10, inside the table ball.
Dimensions (summed over f) are checked against an independent scalar recurrence.

Reads no data.  Output of classes(): {(D2, f): {signed D4 class (doubled): mult}}, D2 = d + 2 e_k.
"""
import itertools
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "so10_uplift"))
from weights import DomTable  # noqa: E402  (weight-table primitive only; no data)

V8 = [tuple(2 * s if i == k else 0 for i in range(4)) for k in range(4) for s in (1, -1)]
SP = list(itertools.product((1, -1), repeat=4))
S8 = [w for w in SP if w.count(-1) % 2 == 0]
C8 = [w for w in SP if w.count(-1) % 2 == 1]
HEADROOM = (1 << 62) // 512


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


EXT = {"v": exterior(V8), "s": exterior(S8), "c": exterior(C8)}


def charges(conv):
    """(window 8_c, high 8_s, ground 8_s) fermion charges.  plus/hole are the pre-registered conventions;
    "a,b,g" strings are the post-hoc exploratory ones (NOTE.md sec. 4)."""
    if conv == "plus":
        return (1, 1, 1)
    if conv == "hole":
        return (-1, 1, 1)
    return tuple(int(x) for x in conv.split(","))


def window_modes(k):
    """doubled grades a = k - 2m of the 8_c window fermions, 1 <= m < k/2."""
    return [k - 2 * m for m in range(1, (k + 1) // 2) if 2 * m < k]


def high_modes(k, G):
    return list(range(k + 2, G + 1, 2))


def max_count(modes, G):
    """max number of fermions (8 per mode) with total doubled grade <= G."""
    n, tot = 0, 0
    for a in sorted(modes):
        for _ in range(8):
            if tot + a > G:
                return n
            tot += a
            n += 1
    return n


class Builder:
    def __init__(self, G):
        self.G = G
        self.T = DomTable("D", 4, (G + 10) ** 2)
        self.orbit = None

    def mul(self, f, chi):
        """f: (..., size+1) array; chi: {weight: mult}."""
        out = np.zeros_like(f)
        for w, m in chi.items():
            out += m * f[..., self.T.gather(w)]
        return out

    def internal(self, k, G, conv):
        """hatS_k / q^(e_k) at doubled grades 0..G: returns (F, off) with F[d, f+off, w]."""
        T = self.T
        sc, sh_, sg = charges(conv)
        wm, hm = window_modes(k), high_modes(k, G)
        nc, nh = max_count(wm, G), max_count(hm, G)
        ng = 1 if k % 2 == 0 else 0
        lo = min(0, sc * nc) + min(0, sh_ * nh) + min(0, sg * ng)
        hi = max(0, sc * nc) + max(0, sh_ * nh) + max(0, sg * ng)
        off, NF = -lo, hi - lo + 1
        F = np.zeros((G + 1, NF, T.size + 1), dtype=np.int64)
        F[0, off, T.index[(0, 0, 0, 0)]] = 1

        def shift_add(acc, src, sh):
            if sh > 0:
                assert not src[NF - sh:].any(), "fermion-number overflow"
                acc[sh:] += src[:NF - sh]
            elif sh < 0:
                assert not src[:-sh].any(), "fermion-number underflow"
                acc[:NF + sh] += src[-sh:]
            else:
                acc += src

        for j in range(1, G // 2 + 1):                 # bosons
            if j == k:
                continue
            a = 2 * j
            for d in range(a, G + 1):
                acc = F[d].copy()
                for i, chi in EXT["v"].items():
                    if a * i > d:
                        break
                    acc += (1 if i % 2 else -1) * self.mul(F[d - a * i], chi)
                F[d] = acc

        def fermion(a, kind, s):
            for d in range(G, a - 1, -1):
                acc = F[d].copy()
                for i, chi in EXT[kind].items():
                    if a * i > d:
                        break
                    shift_add(acc, self.mul(F[d - a * i], chi), s * i)
                F[d] = acc

        for a in wm:
            fermion(a, "c", sc)
        for a in hm:
            fermion(a, "s", sh_)
        if k > 1:                                         # (1 - q^k)/(1 - q) = 1 + q + ... + q^(k-1)
            for d in range(G, 1, -1):
                for i in range(1, k):
                    if d - 2 * i < 0:
                        break
                    F[d] += F[d - 2 * i]
        if k % 2 == 0:                                    # ground states 8_v + t 8_s
            gv = {w: 1 for w in V8}
            gs = {w: 1 for w in S8}
            new = np.zeros_like(F)
            for d in range(G + 1):
                new[d] = self.mul(F[d], gv)
                shift_add(new[d], self.mul(F[d], gs), sg)
            F = new
        assert np.abs(F).max() < HEADROOM, "int64 headroom"
        F[..., T.ZERO] = 0
        return F, off

    def check_dims(self, k, F):
        if self.orbit is None:
            self.orbit = np.array([orbit_size_D4(tuple(int(x) for x in w)) for w in self.T.W] + [0],
                                  dtype=object)
        G = F.shape[0] - 1
        ref = scalar_dims(k, G)
        tot = F.sum(axis=1)
        for d in range(G + 1):
            nz = np.nonzero(tot[d])[0]
            got = int(sum(int(x) * int(o) for x, o in zip(tot[d][nz], self.orbit[nz])))
            assert got == ref[d], (k, d, got, ref[d])

    def classes(self, k, F, off):
        """{(D2, f): {signed class: mult}} with D2 = d + 2 e_k."""
        T = self.T
        out = {}
        for d in range(F.shape[0]):
            for fi in range(F.shape[1]):
                if not F[d, fi].any():
                    continue
                irr = T.decompose(F[d, fi])
                nz = np.nonzero(irr[:T.size])[0]
                cl = {}
                for i in nz:
                    v = int(irr[i])
                    assert v > 0, f"hatS_{k} not genuine at d={d}, f={fi - off}"
                    cl[tuple(int(x) for x in T.W[i])] = v
                if cl:
                    out[(d + 2 * e_k(k), fi - off)] = cl
        return out


def scalar_dims(k, G):
    """Dimension series of hatS_k / q^(e_k) by an independent scalar recurrence (t = 1)."""
    F = [0] * (G + 1)
    F[0] = 1

    def boson(a):
        for _ in range(8):
            for d in range(a, G + 1):
                F[d] += F[d - a]

    def ferm(a):
        for _ in range(8):
            for d in range(G, a - 1, -1):
                F[d] += F[d - a]
    for j in range(1, G // 2 + 1):
        if j != k:
            boson(2 * j)
    for a in window_modes(k):
        ferm(a)
    for a in high_modes(k, G):
        ferm(a)
    if k > 1:
        for d in range(G, -1, -1):
            F[d] = sum(F[d - 2 * i] for i in range(k) if d - 2 * i >= 0)
    if k % 2 == 0:
        F = [16 * x for x in F]
    return F


def orbit_size_D4(w):
    s = set()
    for p in itertools.permutations(w):
        for sg in itertools.product((1, -1), repeat=4):
            if sg.count(-1) % 2 == 0:
                s.add(tuple(p[i] * sg[i] for i in range(4)))
    return len(s)


def build(P, kmax, conv, check=True, log=print):
    """hatS_k(t) class tables for k = 1..kmax at doubled grades D2 <= P (exact)."""
    B = Builder(P)
    out = {}
    for k in range(1, kmax + 1):
        G = P - 2 * e_k(k)
        if G < 0:
            break
        F, off = B.internal(k, G, conv)
        if check:
            B.check_dims(k, F)
        out[k] = B.classes(k, F, off)
        log(f"  hatS_{k} [{conv}]: internal depth {G}, f in [{-off}, {F.shape[1] - 1 - off}], "
            f"{sum(len(c) for c in out[k].values())} (grade, f, class) entries")
    return out


if __name__ == "__main__":
    import gzip
    import json
    import time
    P = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    kmax = int(sys.argv[2]) if len(sys.argv) > 2 else 16
    HERE = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    convs = sys.argv[3].split(";") if len(sys.argv) > 3 else ["plus", "hole"]
    for conv in convs:
        t0 = time.time()
        tab = build(P, kmax, conv)
        js = {str(k): [[D2, f, list(c), v] for (D2, f), cl in g.items() for c, v in cl.items()]
              for k, g in tab.items()}
        fn = os.path.join(HERE, "results", f"shat_t_{conv.replace(',', '_')}_P{P}.json.gz")
        with gzip.open(fn, "wt") as fh:
            json.dump({"P": P, "kmax": kmax, "conv": conv, "S": js}, fh)
        print(f"wrote {fn} [{time.time() - t0:.0f}s]", flush=True)
