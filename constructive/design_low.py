"""
Design stage (allowed by the pre-registration protocol): compare candidate restrictions with
R^9_n for n <= 5 ONLY (q-degree <= 4).  Hard-coded cap; never reads data beyond n = 5.
Prints, per rule, the per-degree difference Res(candidate) - R^9 at degrees 0..4.
Usage: design_low.py
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from chars import res_D5_B4
from levi_fock import build

CAP = 4  # q-degree cap (level n = degree + 1 <= 5)


def load_R9_cap():
    d = json.load(open(os.path.join(os.path.dirname(HERE), "uplift_structure", "data", "r9_to40.json")))
    cum, out = {}, {}
    for n in range(1, CAP + 2):
        for e in d["levels"][str(n)]["r9_B4"]:
            w = tuple(e["ambient2"])
            cum[w] = cum.get(w, 0) + e["mult"]
        out[n - 1] = dict(cum)
    return out


def diff(a, b):
    return {k: a.get(k, 0) - b.get(k, 0) for k in set(a) | set(b) if a.get(k, 0) != b.get(k, 0)}


def main():
    R9 = load_R9_cap()
    rules = [(0, 0), (0, 2), (2, 2), (4, 2), (0, 4), (2, 4), (4, 4)]
    for (a2, b2) in rules:
        for trunc in [(None, None), (1, 1)]:
            so10, _ = build(a2, b2, CAP, *trunc, log=lambda s: None)
            res = []
            for d in range(CAP + 1):
                df = diff(res_D5_B4(so10.get(d, {})), R9[d])
                res.append(f"d{d}:" + ("ok" if not df else str(sorted(df.items()))))
            print(f"alpha={a2/2} beta={b2/2} trunc={trunc}: " + "  ".join(res))


if __name__ == "__main__":
    main()
