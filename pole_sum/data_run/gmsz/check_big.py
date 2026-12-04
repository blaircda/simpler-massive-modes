"""
Verification of the converted GMSZ big tables (separate step; reads the converted tables, the
summaries, and -- for (c) only -- our r9 data).

(a) dims:   per level, sum_rep mult * dim(rep)  ==  [q^n] prod_m ((1+q^m)/(1-q^m))^8 / 16  (super,
            n = L + 1) or 16 x that (ordinary = r9 x (44+84+128), n = L).  Independent of our data.
(b) overlap: two super tables agree line by line on their common levels (streamed, constant memory).
(c) r9:     every entry with n = L + offset <= 40 equals r9_to40.json at the same Dynkin label, and
            every r9 irrep at those levels occurs (super tables only; ordinary in check_small.py).
Usage: check_big.py dims SUMMARY.json super|ordinary
       check_big.py overlap A.tsv.gz B.tsv.gz
       check_big.py r9 TABLE.tsv.gz R9JSON
"""
import gzip
import json
import sys


def pf_dims(nmax):
    """[q^n] prod_m ((1+q^m)/(1-q^m))^8, n = 0..nmax."""
    f = [0] * (nmax + 1)
    f[0] = 1
    for m in range(1, nmax + 1):
        for _ in range(8):
            for d in range(nmax, m - 1, -1):      # * (1 + q^m)
                f[d] += f[d - m]
            for d in range(m, nmax + 1):          # / (1 - q^m)
                f[d] += f[d - m]
    return f


def dims(summary, kind):
    S = json.load(open(summary))
    per = S["per_level"]
    Lmax = max(int(L) for L in per)
    f = pf_dims(Lmax + 2)
    bad = []
    for L, r in sorted(per.items(), key=lambda x: int(x[0])):
        L = int(L)
        got = int(r["sum_dim"])
        if kind == "super":
            exp, rem = divmod(f[L + 1], 16)
            assert rem == 0
        else:
            exp = 16 * f[L]
        if got != exp:
            bad.append((L, got, exp))
    print(f"(a) {summary}: {len(per)} levels, sum mult*dim vs partition function ({kind}): "
          f"{len(per) - len(bad)} equal, {len(bad)} differ" + (f"; first {bad[:3]}" if bad else ""))
    return not bad


def overlap(a, b):
    n = 0
    la = None
    with gzip.open(a, "rt") as fa, gzip.open(b, "rt") as fb:
        for la in fa:
            lb = fb.readline()
            if la != lb:
                print(f"(b) first difference at line {n + 1}: {la.strip()!r} vs {lb.strip()!r}")
                return False
            n += 1
        if la is None:  # 2026-12-04 hygiene: empty A used to leave `la` unbound (NameError)
            print(f"(b) {a} is empty: nothing to compare")
            return False
        # b must continue with a higher level
        lb = fb.readline()
        La = int(la.split("\t")[0])
        Lb = int(lb.split("\t")[0]) if lb else None
    print(f"(b) {a} is a prefix of {b}: {n} lines identical (levels <= {La}); next level in b: {Lb}")
    return Lb is None or Lb == La + 1


def r9(table, r9json, offset=1):
    D = json.load(open(r9json))["levels"]
    ref = {}
    for n, lv in D.items():
        ref[int(n)] = {tuple(e["dynkin"]): e["mult"] for e in lv["r9_B4"]}
    nmax = max(ref)
    seen = {}
    bad = []
    cnt = 0
    with gzip.open(table, "rt") as f:
        for line in f:
            L, a, b, c, d, m = (int(x) for x in line.split())
            n = L + offset
            if n > nmax:
                break
            cnt += 1
            exp = ref[n].get((a, b, c, d), 0)
            seen.setdefault(n, set()).add((a, b, c, d))
            if exp != m:
                bad.append((n, (a, b, c, d), m, exp))
    missing = [(n, w) for n in range(1 + offset, nmax + 1) for w in ref[n] if w not in seen.get(n, set())]
    print(f"(c) {table} vs r9_to40 with n = L + {offset}: {cnt} entries at n <= {nmax}, {len(bad)} mismatches, "
          f"{len(missing)} r9 irreps missing" + (f"; first {bad[:3]} {missing[:3]}" if bad or missing else ""))
    return not bad and not missing


if __name__ == "__main__":
    mode = sys.argv[1]
    ok = {"dims": lambda: dims(sys.argv[2], sys.argv[3]),
          "overlap": lambda: overlap(sys.argv[2], sys.argv[3]),
          "r9": lambda: r9(sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 1)}[mode]()
    print("PASS" if ok else "FAIL")
