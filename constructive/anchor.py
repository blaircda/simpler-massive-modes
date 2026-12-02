"""
Step 1: the bosonic anchor (reads no data).

(A) B = C[J_inf(Q_10)], Q_10 the null cone of C^10, deg y_k = k+1.  The coefficients of
    Y(t).Y(t) form a regular sequence (Mustata 2001: jet schemes of the canonical lci cone are
    irreducible lci of the expected dimension), so
        Hilb(B) = PE[10 sum_{m>=1} q^m] prod_{m>=2} (1 - q^m).
    Computed as SO(10) torus characters, decomposed into SO(10) irreps (checked >= 0), restricted
    to SO(9) by Gelfand-Tsetlin interlacing, and compared irrep by irrep with the cumulative
    bosonic light-cone series PE[9 sum q^m]/(1-q), computed independently on the B4 torus.

(B1) Calibration of the Levi/Borel-Weil engine used by the candidates: the vacuum Levi module
    alone must give C[Q_10] = PE[10 q](1 - q^2) (a single quadric: complete intersection).
(B2) Side test (informative, not a calibration): Hilb(B) recomputed as sections over the
    punctured cone of the *associated graded* (Levi-split) arc bundle,
        Sym( sum_{k>=1} [ s_k (SO(8) singlet, charge 1, degree k+1) + x_k (8_v, charge 0, degree k+1) ] ),
    (the coefficient y_k over a smooth point y_0 lies in T_{y0}Q = y0^perp = C y0 + 8_v; its
    charge -1 component is solved by the t^k coefficient of Y.Y), pushed to SO(10) by
    Borel-Weil (V_(c+t;lam), t >= 0, c+t >= l2).  Since y0^perp is a NON-split P-module
    (0 -> C y0 -> y0^perp -> 8_v -> 0), the split model can only overcount; the first excess is reported.

Usage: anchor.py [DMAX]     (default 30)   Output: results/anchor.txt
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from chars import (DomTable, ONE4, V8, borel_weil, decompose_dict, exp_log_graded, res_D5_B4,
                   vec_weights)

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")


def main():
    D = int(sys.argv[1]) if len(sys.argv) > 1 else 30
    lines = []

    def log(s):
        print(s, flush=True)
        lines.append(s)

    t0 = time.time()
    # ---------- (A) product formula on the D5 torus ----------
    T5 = DomTable("D", 5, 4 * D * D)
    log(f"D5 table: {T5.size} dominant weights [{time.time()-t0:.0f}s]")
    gens = [(m, 0, "B", vec_weights(5)) for m in range(1, D + 1)]
    F = exp_log_graded(T5, gens, D)
    F = [f.get(0, T5.zeros()) for f in F]
    # multiply by prod_{m>=2}(1-q^m) (scalar series)
    eul = np.zeros(D + 1, dtype=np.int64)
    eul[0] = 1
    for m in range(2, D + 1):
        new = eul.copy()
        new[m:] -= eul[:-m]
        eul = new
    H = [sum(int(eul[j]) * F[d - j] for j in range(d + 1)) for d in range(D + 1)]
    B10 = [decompose_dict(T5, H[d]) for d in range(D + 1)]
    neg = [(d, w, m) for d in range(D + 1) for w, m in B10[d].items() if m < 0]
    log(f"(A) Hilb(B) decomposed to degree {D}: negatives {len(neg)}; irreps at top degree "
        f"{len(B10[D])} [{time.time()-t0:.0f}s]")

    # ---------- target: PE[9 sum q^m]/(1-q) on the B4 torus ----------
    T4B = DomTable("B", 4, 4 * D * D)
    G9 = exp_log_graded(T4B, [(m, 0, "B", vec_weights(4, zero=True)) for m in range(1, D + 1)], D)
    G9 = [f.get(0, T4B.zeros()) for f in G9]
    cum = T4B.zeros()
    target = []
    for d in range(D + 1):
        cum = cum + G9[d]
        target.append(decompose_dict(T4B, cum))
    bad = []
    for d in range(D + 1):
        r = res_D5_B4(B10[d])
        if r != {k: v for k, v in target[d].items() if v}:
            bad.append(d)
    log(f"(A) Res_SO(9) Hilb(B) == PE[9 sum q^m]/(1-q) irrep by irrep for degrees 0..{D}: "
        f"{'PASS' if not bad else 'FAIL at ' + str(bad)} [{time.time()-t0:.0f}s]")
    for d in range(min(D, 4) + 1):
        log(f"   degree {d}: SO(10) {sorted(B10[d].items(), reverse=True)}")

    # ---------- (B1) Borel-Weil calibration: vacuum only -> C[Q_10] ----------
    T4 = DomTable("D", 4, 4 * D * D)
    bw0 = borel_weil([(0, 0, (0, 0, 0, 0), 1)], D)
    Fq = exp_log_graded(T5, [(1, 0, "B", vec_weights(5))], D)
    Fq = [f.get(0, T5.zeros()) for f in Fq]
    CQ = [decompose_dict(T5, Fq[d] - (Fq[d - 2] if d >= 2 else 0)) for d in range(D + 1)]
    bad0 = [d for d in range(D + 1) if {k: v for k, v in CQ[d].items() if v} != bw0.get(d, {})]
    log(f"(B1) Borel-Weil(vacuum) == PE[10q](1-q^2) irrep by irrep, degrees 0..{D}: "
        f"{'PASS' if not bad0 else 'FAIL at ' + str(bad0)}")

    # ---------- (B2) split arc bundle vs Hilb(B) ----------
    lg = []
    for k in range(1, D):
        lg.append((k + 1, 2, "B", ONE4))   # s_k: charge 1 singlet
        lg.append((k + 1, 0, "B", V8))     # x_k: transverse 8_v, charge 0
    L = exp_log_graded(T4, lg, D)
    levi = []
    for d in range(D + 1):
        for c2, arr in L[d].items():
            for lam, m in decompose_dict(T4, arr).items():
                levi.append((d, c2, lam, m))
    bw = borel_weil(levi, D)
    badB = [d for d in range(D + 1)
            if {k: v for k, v in bw.get(d, {}).items() if v} != {k: v for k, v in B10[d].items() if v}]
    log(f"(B2) split arc bundle == Hilb(B) irrep by irrep, degrees 0..{D}: "
        f"{'equal' if not badB else 'differs from degree ' + str(badB[0])} [{time.time()-t0:.0f}s]")
    if badB:
        over = all(bw.get(d, {}).get(k, 0) >= v for d in range(D + 1) for k, v in B10[d].items())
        log(f"   split model >= Hilb(B) at every irrep and degree (overcount only): {over}")
    if badB:
        d = badB[0]
        a, b = bw.get(d, {}), B10[d]
        diff = {k: a.get(k, 0) - b.get(k, 0) for k in set(a) | set(b) if a.get(k, 0) != b.get(k, 0)}
        log(f"   first difference at degree {d}: (bundle - Hilb) = {sorted(diff.items())[:20]}")
    os.makedirs(RES, exist_ok=True)
    with open(os.path.join(RES, f"anchor_D{D}.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
