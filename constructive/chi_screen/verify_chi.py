"""
Verification step for the chi-screen (separate from the builders; no builder imports this file).

Reads a chi file written by a builder ({degree: [[D5 doubled hw, mult], ...]}), restricts each degree
to SO(9) (Gelfand-Tsetlin interlacing) and compares irrep by irrep with R^9_n = sum_{i<=n} r^9_i at
n = degree + 1, read from uplift_structure/data/r9_to40.json.

Pre-registered criteria (STATUS.md):
  diagnostic (seen data, non-deciding): levels n <= 8
  deciding window: 9 <= n <= 12.  KILL = a mismatch at 9 <= n <= 12, or a negative SO(10)
  coefficient of chi at n <= 12.  SURVIVE = exact match on 9..12 and chi >= 0 for n <= 12.
Levels n > 12 (if computed) are reported as an extension.
Usage: verify_chi.py CHI.json [NMAX]
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.dirname(HERE))
from chars import dim_irrep, res_D5_B4  # noqa: E402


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


def nm(w, typ, n):
    return f"{list(w)}[{dim_irrep(w, typ, n)}]"


def level_report(so10_d, tgt):
    neg = {w: m for w, m in so10_d.items() if m < 0}
    res = res_D5_B4(so10_d)
    df = {k: res.get(k, 0) - tgt.get(k, 0) for k in set(res) | set(tgt) if res.get(k, 0) != tgt.get(k, 0)}
    return neg, df


def describe(neg, df):
    s = []
    if neg:
        sm = sorted(neg.items(), key=lambda kv: (dim_irrep(kv[0], "D", 5), kv[0]))[:6]
        s.append(f"SO(10) negatives {len(neg)} (dim {sum(dim_irrep(k,'D',5)*-v for k,v in neg.items())}): "
                 + ", ".join(f"{nm(k,'D',5)}:{v:+d}" for k, v in sm))
    if df:
        ex = sum(dim_irrep(k, "B", 4) * v for k, v in df.items() if v > 0)
        de = sum(dim_irrep(k, "B", 4) * -v for k, v in df.items() if v < 0)
        sm = sorted(df.items(), key=lambda kv: (dim_irrep(kv[0], "B", 4), kv[0]))[:8]
        s.append(f"Res != R9: {len(df)} SO(9) irreps differ, excess dim {ex}, deficit dim {de}; smallest: "
                 + ", ".join(f"{nm(k,'B',4)}:{v:+d}" for k, v in sm))
    return " | ".join(s) if s else "match, chi>=0"


def main():
    cand = json.load(open(sys.argv[1]))
    nmax = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    so10 = {int(k): {tuple(w): m for w, m in v} for k, v in cand["so10"].items()}
    dmax = min(cand["dmax"], nmax - 1)
    R9 = load_R9(dmax + 1)
    print(f"chi file {os.path.basename(sys.argv[1])} ({cand.get('variant', cand.get('rule', ''))}): levels 1..{dmax + 1}")
    first_diag, verdict, kill_at = None, None, None
    for d in range(dmax + 1):
        n = d + 1
        neg, df = level_report(so10.get(d, {}), R9[n])
        tag = "diag" if n <= 8 else ("DECIDE" if n <= 12 else "ext")
        print(f"  n={n:2d} [{tag}] {describe(neg, df)}")
        if (neg or df) and n <= 8 and first_diag is None:
            first_diag = n
        if n <= 12 and neg and kill_at is None:
            kill_at = n
        if 9 <= n <= 12 and df and kill_at is None:
            kill_at = n
    print(f"  first deviation in seen window n<=8: {first_diag}")
    if dmax + 1 < 12:
        print(f"  VERDICT: incomplete (computed only to n={dmax+1})" + (f"; KILL at n={kill_at}" if kill_at else ""))
    else:
        print(f"  VERDICT: " + (f"KILL (first deciding failure at n={kill_at})" if kill_at else "SURVIVES 9<=n<=12"))


if __name__ == "__main__":
    main()
