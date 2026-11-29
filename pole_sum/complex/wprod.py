"""
Exact bookkeeping of infinite products of the form
    c * q^e0 * g^w0 * prod_i (1 - q^{e_i} g^{w_i})^{-n_i} * prod_j (1 + q^{f_j} g^{v_j})^{m_j},
with SO(6) torus weights w (orthogonal basis, 3 half-integer coordinates).  Used by fpmatch.py to compare
fixed-point (localization) formulas factor by factor, with no series truncation: two products are equal iff
their normal forms agree (normal form = every factor with q-exponent < 0 flipped,
    1/(1-w) = -w^-1/(1-w^-1),   (1+w) = w (1+w^-1),
and multiplicities collected).  Infinite families are generated to a mode cutoff J and compared only on
q-exponents <= ECUT (< J minus every shift used), which is exact for families that agree at infinity.

Weights: SCAL = (0,0,0); W6 = {+-e_i}; W4 = {(+-1/2)^3, even number of minus signs}; W4B = odd number.
prod_{y in 4} y = 1, 6 = Lambda^2 4.  Reads no data.
"""
from fractions import Fraction as Fr
from collections import defaultdict
import itertools

H = Fr(1, 2)
SCAL = (Fr(0), Fr(0), Fr(0))
W6 = []
for i in range(3):
    for sg in (1, -1):
        w = [Fr(0)] * 3
        w[i] = Fr(sg)
        W6.append(tuple(w))
W4, W4B = [], []
for sg in itertools.product((1, -1), repeat=3):
    w = tuple(Fr(s, 2) for s in sg)
    (W4 if sg.count(-1) % 2 == 0 else W4B).append(w)


def neg(w):
    return tuple(-a for a in w)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


class P:
    """normal-form product.  bos[(e,w)] = n means (1 - q^e g^w)^(-n); fer[(e,w)] = n means (1 + q^e g^w)^n."""

    def __init__(self):
        self.sign = 1
        self.e0 = Fr(0)
        self.w0 = SCAL
        self.bos = defaultdict(int)
        self.fer = defaultdict(int)

    def copy(self):
        p = P()
        p.sign, p.e0, p.w0 = self.sign, self.e0, self.w0
        p.bos = defaultdict(int, self.bos)
        p.fer = defaultdict(int, self.fer)
        return p

    # --- building ---------------------------------------------------------------------------------
    def boson(self, e, w=SCAL, n=1):
        """multiply by (1 - q^e g^w)^(-n)."""
        e = Fr(e)
        if e < 0 or (e == 0 and w < SCAL):
            # 1/(1-W) = -W^-1/(1-W^-1)
            self.sign *= (-1) ** (n % 2)
            self.e0 -= n * e
            self.w0 = add(self.w0, tuple(-n * a for a in w))
            e, w = -e, neg(w)
        assert not (e == 0 and w == SCAL), "pole/zero at q^0 (scalar boson of weight 1)"
        self.bos[(e, w)] += n
        return self

    def fermion(self, e, w=SCAL, n=1):
        """multiply by (1 + q^e g^w)^n."""
        e = Fr(e)
        if e < 0 or (e == 0 and w < SCAL):
            self.e0 += n * e
            self.w0 = add(self.w0, tuple(n * a for a in w))
            e, w = -e, neg(w)
        self.fer[(e, w)] += n
        return self

    def mono(self, e, w=SCAL, sign=1):
        self.e0 += Fr(e)
        self.w0 = add(self.w0, w)
        self.sign *= sign
        return self

    def rep_boson(self, e, ws, n=1):
        for w in ws:
            self.boson(e, w, n)
        return self

    def rep_fermion(self, e, ws, n=1):
        for w in ws:
            self.fermion(e, w, n)
        return self

    # --- algebra ----------------------------------------------------------------------------------
    def __mul__(self, o):
        p = self.copy()
        p.sign *= o.sign
        p.e0 += o.e0
        p.w0 = add(p.w0, o.w0)
        for k, v in o.bos.items():
            p.bos[k] += v
        for k, v in o.fer.items():
            p.fer[k] += v
        return p

    def inv(self):
        p = P()
        p.sign = self.sign
        p.e0 = -self.e0
        p.w0 = neg(self.w0)
        for k, v in self.bos.items():
            p.bos[k] = -v
        for k, v in self.fer.items():
            p.fer[k] = -v
        return p

    def __truediv__(self, o):
        return self * o.inv()

    def clean(self, ecut):
        p = self.copy()
        p.bos = defaultdict(int, {k: v for k, v in p.bos.items() if v and k[0] <= ecut})
        p.fer = defaultdict(int, {k: v for k, v in p.fer.items() if v and k[0] <= ecut})
        return p

    def is_one(self, ecut):
        c = self.clean(ecut)
        return c.sign == 1 and c.e0 == 0 and c.w0 == SCAL and not c.bos and not c.fer

    # --- display ----------------------------------------------------------------------------------
    def describe(self, ecut):
        """compressed: items rep^mult over exponent runs (step 1); a run reaching ecut-1 is shown as '..inf'."""
        c = self.clean(ecut)
        parts = []
        if c.sign != 1 or c.e0 != 0 or c.w0 != SCAL:
            parts.append(f"{'-' if c.sign < 0 else '+'}q^{c.e0}" + (f"g^{c.w0}" if c.w0 != SCAL else ""))
        for name, dct in (("B", c.bos), ("F", c.fer)):
            byE = defaultdict(dict)
            for (e, w), v in dct.items():
                byE[e][w] = v
            items = []          # (rep, mult, e)
            for e in sorted(byE):
                d = dict(byE[e])
                for rep, ws in (("1", [SCAL]), ("6", W6), ("4", W4), ("4b", W4B)):
                    vals = [d.get(w, 0) for w in ws]
                    if any(vals):
                        key = vals[0] if len(set(vals)) == 1 else tuple(vals)
                        items.append((rep, key, e))
                        for w in ws:
                            d.pop(w, None)
                if d:
                    items.append(("other", tuple(sorted(d.items())), e))
            groups = defaultdict(list)
            for rep, key, e in items:
                groups[(rep, key)].append(e)
            for (rep, key), es in sorted(groups.items(), key=lambda t: (t[1][0], t[0][0])):
                runs, cur = [], [es[0]]
                for e in es[1:]:
                    if e == cur[-1] + 1:
                        cur.append(e)
                    else:
                        runs.append(cur); cur = [e]
                runs.append(cur)
                rs = []
                for r in runs:
                    if r[-1] + 1 > ecut:
                        rs.append(f"{r[0]}..inf")
                    elif len(r) == 1:
                        rs.append(f"{r[0]}")
                    else:
                        rs.append(f"{r[0]}..{r[-1]}")
                parts.append(f"{name}[{rep}]^{key}@{{{','.join(rs)}}}")
        return " ".join(parts) if parts else "1"
