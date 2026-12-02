"""Reviewer probe (constructive/review, NOT pre-registered): BWB Euler characteristic of split Levi-Fock
bundles (levi_fock.gens_for, charges alpha(m-1), 1/2+beta(m-1)) restricted to SO(9) vs R^9_n."""
import sys, os, json
_H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [_H, os.path.dirname(_H)]
from chars import DomTable, decompose_dict, exp_log_graded, res_D5_B4
from levi_fock import gens_for
from bott_chi import bwb_chi
from verify import load_R9
dmax = int(sys.argv[1]); R9 = load_R9(dmax + 1)
T4 = DomTable("D", 4, max(64, 4 * dmax * dmax))
for (a2, b2) in [(0, 0), (2, 2), (4, 2), (0, 2), (2, 0), (4, 4)]:
    F = exp_log_graded(T4, gens_for(a2, b2, dmax), dmax)
    levi = [(d, c2, lam, m) for d in range(dmax + 1) for c2, a in F[d].items() for lam, m in decompose_dict(T4, a).items()]
    chi = bwb_chi(levi, dmax)
    out = []
    for d in range(dmax + 1):
        neg = sum(1 for m in chi.get(d, {}).values() if m < 0)
        df = {k: v for k in set(res_D5_B4(chi.get(d, {}))) | set(R9[d + 1]) if (v := res_D5_B4(chi.get(d, {})).get(k, 0) - R9[d + 1].get(k, 0))}
        out.append(f"n{d+1}:" + ("ok" if not df else f"x{len(df)}") + (f"(neg{neg})" if neg else ""))
    print(f"alpha={a2/2} beta={b2/2}: " + " ".join(out), flush=True)
