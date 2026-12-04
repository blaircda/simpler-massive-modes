"""
Item 4 of the audit follow-up (AUDIT_0312.md sec. 3.5): the chi-screen variant V5 obstructs even H^{>=2} = 0.

Argument.  For a P-equivariant extension E of V5's Levi content, chi = sum_i (-1)^i H^i(E) as SO(10) characters
(constructive/chi_screen/NOTE.md sec. 1).  If H^{>=2}(E) = 0 then H^0 = chi + H^1 with H^1 a genuine module, so
    Res H^0 - Res chi = Res H^1 >= 0      (restriction preserves non-negativity).
If moreover Res H^0 = R^9_n, the difference  D_n := Res chi - R^9_n  must be <= 0 at every SO(9) irrep.
A single positive entry of D_n therefore excludes H^{>=2} = 0 (with H^1 allowed).  If only H^{>=3} = 0 is
assumed, Res H^2 = Res H^1 + D_n >= D_n^+, so dim H^2 >= dim D_n^+ (SO(9) dimension of the positive part).
Control: for n <= 7 (where chi(V5) restricts exactly to R^9_n) the test must report no obstruction.

Input: a chi file written by constructive/chi_screen/run_variants.py (builder; reads no data), e.g.
    bin/sage-run constructive/chi_screen/run_variants.py 15 $SCRATCH V5
Target R^9_n from uplift_structure/data/r9_to40.json (read here, in the verification step).
Usage: bin/sage-run audit_followup/proofs/v5_h1_obstruction.py CHI.json [NMAX]
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "constructive"))
from chars import dim_irrep, res_D5_B4  # noqa: E402  (branching machinery only)


def load_R9(nmax):
    d = json.load(open(os.path.join(ROOT, "uplift_structure", "data", "r9_to40.json")))
    cum, out = {}, {}
    for n in range(1, nmax + 1):
        for e in d["levels"][str(n)]["r9_B4"]:
            w = tuple(e["ambient2"])
            cum[w] = cum.get(w, 0) + e["mult"]
        out[n] = dict(cum)
    return out


def main():
    cand = json.load(open(sys.argv[1]))
    nmax = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    so10 = {int(k): {tuple(w): m for w, m in v} for k, v in cand["so10"].items()}
    dmax = min(cand["dmax"], nmax - 1)
    R9 = load_R9(dmax + 1)
    print(f"v5_h1_obstruction on {os.path.basename(sys.argv[1])} ({cand.get('variant', '')}), levels 1..{dmax + 1}")
    print("  n | chi<0 (SO(10))   | D_n^+ : dim, irreps (SO(9) dims)                 | D_n^- dim | H^{>=2}=0 ?")
    first = None
    ctrl_ok = True
    for d in range(dmax + 1):
        n = d + 1
        ch = so10.get(d, {})
        res = res_D5_B4(ch)
        D = {k: res.get(k, 0) - R9[n].get(k, 0) for k in set(res) | set(R9[n])}
        pos = {k: v for k, v in D.items() if v > 0}
        negd = {k: v for k, v in D.items() if v < 0}
        dpos = sum(dim_irrep(k, "B", 4) * v for k, v in pos.items())
        dneg = sum(dim_irrep(k, "B", 4) * -v for k, v in negd.items())
        nchi = sum(1 for v in ch.values() if v < 0)
        items = sorted(pos.items(), key=lambda kv: (dim_irrep(kv[0], "B", 4), kv[0]))
        txt = " + ".join(f"{v}x{dim_irrep(k, 'B', 4)}" if v > 1 else f"{dim_irrep(k, 'B', 4)}" for k, v in items[:5])
        if len(items) > 5:
            txt += " + ..."
        verdict = "EXCLUDED" if pos else "not excluded"
        if pos and first is None:
            first = n
        if n <= 7 and (pos or negd):
            ctrl_ok = False
        print(f" {n:2d} | {nchi:16d} | {dpos:6d} : {txt:42s} | {dneg:9d} | {verdict}")
    print(f"  control n <= 7 (exact match, no obstruction): {'PASS' if ctrl_ok else 'FAIL'}")
    print(f"  first level excluding H^(>=2) = 0: n = {first}")
    print("  (with only H^(>=3) = 0 assumed, dim H^2 >= dim D_n^+ at each level)")


if __name__ == "__main__":
    main()
