"""
Verification step (separate from the builders; the builders never import this file).

Reads a candidate file written by a builder ({degree: [[D5 doubled hw, mult], ...]}), restricts
each degree to SO(9) by Gelfand-Tsetlin interlacing, and compares irrep by irrep with the
cumulative SO(9) content R^9_n = sum_{i<=n} r^9_i at n = degree + 1, read from
uplift_structure/data/r9_to40.json (light-cone partition function, so10_uplift/derive_r9.py;
equal to the Cor. A1 closed form, pole_sum/data_run/results/r9_closed_n70_verify.txt).

Pre-registered criteria (STATUS.md): survive = match at every computed level; kill = first
mismatch.  Reports the first mismatch with its size (irreps, multiplicities, dimensions).
Usage: verify.py CANDIDATE.json [NMAX]
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from chars import dim_irrep, res_D5_B4


def load_R9(nmax):
    d = json.load(open(os.path.join(ROOT, "uplift_structure", "data", "r9_to40.json")))
    assert d["meta"]["max_level"] >= nmax
    cum, out = {}, {}
    for n in range(1, nmax + 1):
        for e in d["levels"][str(n)]["r9_B4"]:
            w = tuple(e["ambient2"])
            cum[w] = cum.get(w, 0) + e["mult"]
        out[n] = {k: v for k, v in cum.items() if v}
    return out


def name(w, typ="B", n=4):
    return f"{list(w)}[{dim_irrep(w, typ, n)}]"


def main():
    cand = json.load(open(sys.argv[1]))
    nmax = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    so10 = {int(k): {tuple(w): m for w, m in v} for k, v in cand["so10"].items()}
    dmax = min(cand["dmax"], nmax - 1)
    R9 = load_R9(dmax + 1)
    neg10 = [(d, w, m) for d, v in so10.items() for w, m in v.items() if m < 0]
    print(f"candidate {os.path.basename(sys.argv[1])}: SO(10) negatives {len(neg10)}; comparing levels 1..{dmax + 1}")
    for d in range(dmax + 1):
        n = d + 1
        res = res_D5_B4(so10.get(d, {}))
        tgt = R9[n]
        df = {k: res.get(k, 0) - tgt.get(k, 0) for k in set(res) | set(tgt) if res.get(k, 0) != tgt.get(k, 0)}
        if df:
            over = {k: v for k, v in df.items() if v > 0}
            under = {k: -v for k, v in df.items() if v < 0}
            dimt = sum(dim_irrep(k, "B", 4) * v for k, v in tgt.items())
            dimc = sum(dim_irrep(k, "B", 4) * v for k, v in res.items())
            print(f"KILL at level n={n} (q-degree {d}): {len(df)} SO(9) irreps differ")
            print(f"  excess (candidate - R9 > 0): {sum(over.values())} irreps, dim {sum(dim_irrep(k,'B',4)*v for k,v in over.items())}")
            print(f"  deficit (R9 - candidate > 0): {sum(under.values())} irreps, dim {sum(dim_irrep(k,'B',4)*v for k,v in under.items())}")
            print(f"  dim Res(candidate) = {dimc}, dim R9_n = {dimt}")
            small = sorted(df.items(), key=lambda kv: (dim_irrep(kv[0], 'B', 4), kv[0]))[:12]
            print("  smallest differing irreps: " + ", ".join(f"{name(k)}:{v:+d}" for k, v in small))
            return
        print(f"  level {n}: match ({len(tgt)} SO(9) irreps)")
    print(f"SURVIVES all computed levels n <= {dmax + 1}")


if __name__ == "__main__":
    main()
