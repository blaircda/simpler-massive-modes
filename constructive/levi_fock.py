"""
Builder for the Levi-Fock bundle candidates (reads no data, imports no baseline/uplift file).

A candidate is a graded Levi (SO(8) x GL1) module F, the Fock space of light-cone-type
oscillators over a null direction y:
    x_m  : 8_v (transverse vector), boson,  depth m+1,       charge c_x(m)
    th_m : 8_s (ker of y-slash),   fermion, depth m+1/2,     charge c_th(m)
(depth := fibre degree - charge, so that with any charges the Regge limit of the sections
 is q * prod_{k>=2} det_8v(1-q^k g)^-1 prod_{k>=1} det_8s(1+q^{k+1/2} g), the Z_8 of Theorem Z).
The SO(10) module is  Gamma(Q_10 minus 0, F x Sym O(1)) = sum over Levi irreps (c;lam) of F of
V_(c+t; lam), t >= 0, c+t >= l2, at degree (fibre degree)+t  [Borel-Weil on SO(10)/P_1; F is a
completely reducible P-module (unipotent radical acting trivially), so this is an honest module
and its character is non-negative by construction].

Charge rules (doubled charges c2):
    rule (alpha, beta):  c_x(m) = alpha (m-1),   c_th(m) = 1/2 + beta (m-1)
  optional truncation of the oscillator list (mmax_x, mmax_th) for the finite superparticle.

Output: {degree: {D5 doubled hw: mult}} as JSON (degree = level - 1).
Usage: levi_fock.py ALPHA BETA DMAX OUT.json [MMAX_X MMAX_TH]
"""
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chars import S8, V8, DomTable, borel_weil, decompose_dict, exp_log_graded


def gens_for(alpha2, beta2, dmax, mmax_x=None, mmax_th=None):
    """alpha2, beta2 doubled slopes.  Returns exp_log_graded generator list (d, c2, stat, wts)."""
    g = []
    m = 1
    while True:
        added = False
        c2 = alpha2 * (m - 1)
        d2 = 2 * (m + 1) + c2                 # doubled fibre degree = 2*depth + c2
        if (mmax_x is None or m <= mmax_x) and d2 <= 2 * dmax:
            assert d2 % 2 == 0
            g.append((d2 // 2, c2, "B", V8))
            added = True
        c2 = 1 + beta2 * (m - 1)
        d2 = 2 * m + 1 + c2
        if (mmax_th is None or m <= mmax_th) and d2 <= 2 * dmax:
            assert d2 % 2 == 0, "fermion degree not integral (beta must be an integer)"
            g.append((d2 // 2, c2, "F", S8))
            added = True
        if not added and (2 * (m + 1) > 2 * dmax):
            break
        m += 1
        if m > 4 * dmax + 4:
            break
    return g


def build(alpha2, beta2, dmax, mmax_x=None, mmax_th=None, log=print):
    t0 = time.time()
    T4 = DomTable("D", 4, max(64, 4 * dmax * dmax))
    gens = gens_for(alpha2, beta2, dmax, mmax_x, mmax_th)
    F = exp_log_graded(T4, gens, dmax)
    levi = []
    for d in range(dmax + 1):
        for c2, arr in F[d].items():
            for lam, m in decompose_dict(T4, arr).items():
                assert m > 0, "Fock module must be non-negative"
                levi.append((d, c2, lam, m))
    so10 = borel_weil(levi, dmax)
    log(f"built rule alpha={alpha2/2} beta={beta2/2} mmax=({mmax_x},{mmax_th}) to degree {dmax}: "
        f"{len(gens)} generators, {len(levi)} Levi irreps [{time.time()-t0:.1f}s]")
    return so10, levi


def main():
    a2, b2 = int(round(2 * float(sys.argv[1]))), int(round(2 * float(sys.argv[2])))
    dmax, out = int(sys.argv[3]), sys.argv[4]
    mx = int(sys.argv[5]) if len(sys.argv) > 5 else None
    mt = int(sys.argv[6]) if len(sys.argv) > 6 else None
    so10, _ = build(a2, b2, dmax, mx, mt)
    with open(out, "w") as f:
        json.dump({"builder": "constructive/levi_fock.py", "alpha": a2 / 2, "beta": b2 / 2,
                   "mmax": [mx, mt], "dmax": dmax,
                   "so10": {str(d): [[list(w), m] for w, m in sorted(v.items()) if m]
                            for d, v in so10.items()}}, f, separators=(",", ":"))


if __name__ == "__main__":
    main()
