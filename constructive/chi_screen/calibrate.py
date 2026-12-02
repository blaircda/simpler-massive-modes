"""
Calibration of the chi engine (reads no target data).

 (a) arc:   chi of the split arc bundle (y_k in y0-perp = 1(+1)+8v(0) at degree k+1) equals
            Hilb C[J_inf Q10] = PE[10 sum q^m] prod_{m>=2}(1-q^m) irrep by irrep (reviewer's probe).
 (b) elim:  same, but y_k in the full 10 = 1(+1)+8v(0)+1(-1) with the arc relations (Y.Y)_k,
            Levi content 1(0) at degree k+2, k>=1, entered as PE[gens - rels]: tests that an
            elimination through the base coordinate y0 is chi-transparent in this framework.
 (c) felim: fermionic analogue: theta_m in 16 = 8s(+1/2)+8c(-1/2) at degree m+1 with the arc kappa
            relations 8c(+1/2) at degree m+2 (y0-slash theta_m term), vs theta_m in 8s(+1/2) only.
            (with the bosonic arc content added in both.)
 (d) six:   writes chi of the six linear split-Fock rules of review/bott_fock.py
            (x_m: 8v, charge alpha(m-1); th_m: 8s, charge 1/2+beta(m-1); Theorem-Z depths)
            to OUTDIR/six_*.json for verify_chi.py.
Usage: calibrate.py D [OUTDIR for the six chi files; default results/]
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from chi_engine import chi, dump  # noqa: E402
from chars import DomTable, decompose_dict, exp_log_graded, vec_weights  # noqa: E402


def hilb_arc(D):
    T5 = DomTable("D", 5, 4 * D * D)
    F = exp_log_graded(T5, [(m, 0, "B", vec_weights(5)) for m in range(1, D + 1)], D)
    F = [f.get(0, T5.zeros()) for f in F]
    eul = np.zeros(D + 1, dtype=np.int64)
    eul[0] = 1
    for m in range(2, D + 1):
        new = eul.copy()
        new[m:] -= eul[:-m]
        eul = new
    return {d: {k: v for k, v in decompose_dict(T5, sum(int(eul[j]) * F[d - j] for j in range(d + 1))).items() if v}
            for d in range(D + 1)}


def cmp(a, b, D):
    bad = [d for d in range(D + 1) if a.get(d, {}) != b.get(d, {})]
    return "PASS" if not bad else f"FAIL at degrees {bad[:6]}"


def arc_content(D, full10=False):
    c = []
    for k in range(1, D + 1):
        c += [(k + 1, 2, "B", "1", 1), (k + 1, 0, "B", "8v", 1)]
        if full10:
            c += [(k + 1, -2, "B", "1", 1), (k + 2, 0, "B", "1", -1)]
    return c


def theta_content(D, sixteen):
    c = []
    for m in range(1, D + 1):
        c.append((m + 1, 1, "F", "8s", 1))
        if sixteen:
            c += [(m + 1, -1, "F", "8c", 1), (m + 2, 1, "F", "8c", -1)]
    return c


def main():
    D = int(sys.argv[1])
    outdir = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "results")
    H = hilb_arc(D)
    print(f"(a) chi(split arc bundle) == Hilb C[J_inf Q10], degrees 0..{D}: {cmp(chi(arc_content(D), D), H, D)}", flush=True)
    print(f"(b) chi(10-content + (Y.Y)_k relations) == Hilb, degrees 0..{D}: {cmp(chi(arc_content(D, True), D), H, D)}", flush=True)
    Df = min(D, 12)
    a = chi(arc_content(Df) + theta_content(Df, False), Df)
    b = chi(arc_content(Df) + theta_content(Df, True), Df)
    print(f"(c) chi(arc + theta in 16 + arc kappa) == chi(arc + theta in 8s(+1/2)), degrees 0..{Df}: {cmp(a, b, Df)}", flush=True)
    Ds = min(D, 12)
    for (a2, b2) in [(0, 0), (2, 2), (4, 2), (0, 2), (2, 0), (4, 4)]:
        cont = []
        for m in range(1, 4 * Ds):
            cx, ct = a2 * (m - 1), 1 + b2 * (m - 1)
            dx, dt = (2 * (m + 1) + cx) // 2, (2 * m + 1 + ct) // 2
            if dx <= Ds:
                cont.append((dx, cx, "B", "8v", 1))
            if dt <= Ds:
                cont.append((dt, ct, "F", "8s", 1))
        dump(os.path.join(outdir, f"six_a{a2/2:g}_b{b2/2:g}.json"), chi(cont, Ds), Ds,
             {"builder": "chi_screen/calibrate.py", "rule": [a2 / 2, b2 / 2]})
    print(f"(d) wrote chi of the six linear split-Fock rules to degree {Ds} (OUTDIR/six_*.json)")


if __name__ == "__main__":
    main()
