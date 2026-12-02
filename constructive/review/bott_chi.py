"""Reviewer probe (constructive/review): Euler characteristic chi(E(t)), t>=0, of a Levi-graded bundle via
Borel-Weil-Bott on SO(10)/P1, for the split arc model of anchor.py (B2). If chi == Hilb(B), the
non-split H^0 equals the BWB-alternating sum of the split pieces (H^{>0}=0)."""
import sys, os
_H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [_H, os.path.dirname(_H)]
from chars import ONE4, V8, DomTable, decompose_dict, exp_log_graded, vec_weights
import numpy as np
if __name__ != "__main__":
    pass
D = int(sys.argv[1]) if __name__ == "__main__" else 0
RHO = (8, 6, 4, 2, 0)  # doubled
def bott(w):
    v = [a + r for a, r in zip(w, RHO)]
    av = [abs(a) for a in v]
    if len(set(av)) < 5: return None, 0
    neg = sum(1 for a in v if a < 0)
    order = sorted(range(5), key=lambda i: -av[i])
    # permutation sign
    perm = list(order); sgn = 1
    for i in range(5):
        for j in range(i + 1, 5):
            if perm[i] > perm[j]: sgn = -sgn
    s = [av[i] for i in order]
    if neg % 2 and s[4] != 0: s[4] = -s[4]
    return tuple(a - r for a, r in zip(s, RHO)), sgn
def bwb_chi(levi, degmax):
    out = {}
    for (d, c2, lam, m) in levi:
        t = 0
        while d + t <= degmax:
            w, s = bott((c2 + 2 * t,) + tuple(lam))
            if w is not None:
                dd = out.setdefault(d + t, {}); dd[w] = dd.get(w, 0) + s * m
            t += 1
    return {k: {w: m for w, m in v.items() if m} for k, v in out.items()}
if __name__ == '__main__':
    T5 = DomTable("D", 5, 4 * D * D); T4 = DomTable("D", 4, 4 * D * D)
    F = exp_log_graded(T5, [(m, 0, "B", vec_weights(5)) for m in range(1, D + 1)], D)
    F = [f.get(0, T5.zeros()) for f in F]
    eul = np.zeros(D + 1, dtype=np.int64); eul[0] = 1
    for m in range(2, D + 1):
        new = eul.copy(); new[m:] -= eul[:-m]; eul = new
    H = [{k: v for k, v in decompose_dict(T5, sum(int(eul[j]) * F[d - j] for j in range(d + 1))).items() if v} for d in range(D + 1)]
    lg = []
    for k in range(1, D):
        lg += [(k + 1, 2, "B", ONE4), (k + 1, 0, "B", V8)]
    L = exp_log_graded(T4, lg, D)
    levi = [(d, c2, lam, m) for d in range(D + 1) for c2, a in L[d].items() for lam, m in decompose_dict(T4, a).items()]
    chi = bwb_chi(levi, D)
    bad = [d for d in range(D + 1) if chi.get(d, {}) != H[d]]
    print(f"BWB chi(split arc bundle) == Hilb C[J_inf Q10], degrees 0..{D}: " + ("PASS" if not bad else f"FAIL at {bad[:5]}"))
    if bad:
        d = bad[0]; a, b = chi.get(d, {}), H[d]
        print(" diff", sorted({k: a.get(k, 0) - b.get(k, 0) for k in set(a) | set(b) if a.get(k, 0) != b.get(k, 0)}.items())[:10])
