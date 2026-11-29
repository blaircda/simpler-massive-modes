"""
Pre-registered report for (S') on Tier F to n = 46 (STATUS.md, "Pre-registration (S'), Tier F to n = 46").

Reads the cases file written by ../data_run/s_rule.py (columns n, 2N, c0..c3 (signed, doubled), G, window flag),
classifies every case with ../data_run/analyze_S.py's `jclass` (imported, unmodified), and reports:
  1. totals and per-level counts (count / neg / zero / pos, min / max) per spin (2N >= 1, N = 0) and class:
       j1, j2, j3 (BGG image, eps = (-1)^j) and, outside the image, the chamber p = #{j >= 1 : |y_j| > x}
       (p = 0 <=> l3 <= N; p = 1, 2, 3 <=> l3 > N, not in image);
  2. (S') violations: 2N >= 1, j in {1,2,3}, (-1)^j G < 0 (also N = 0, secondary);
  3. the same on the NEW region: 31 <= n <= nmax and (n, 2N, c) in neither earlier cases file (W60, P80);
  4. secondary hypothesis (X): 2N >= 1, outside the image, p in {2,3}: (-1)^p G >= 0;
  5. consistency: F46 at n <= 30 equals F30 case by case (both directions); every case common with W60 / P80 has
     the same G;
  6. exploratory: positives outside the image per chamber and level, and descriptors of the p = 1 positives.
Usage: analyze_F46.py results/F46_cases.tsv.gz
"""
import collections
import gzip
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DR = os.path.join(os.path.dirname(HERE), "data_run")
sys.path.insert(0, DR)
from analyze_S import jclass  # noqa: E402  (unmodified)

OLD = {"W60": os.path.join(DR, "results/W60_cases.tsv.gz"), "P80": os.path.join(DR, "results/P80_cases.tsv.gz")}
F30 = os.path.join(DR, "results/F30_cases.tsv.gz")
CLASSES = ["p0", "j1", "j2", "j3", "p1", "p2", "p3"]


def read(path):
    with gzip.open(path, "rt") as f:
        for line in f:
            n, t, c0, c1, c2, c3, G, w = (int(x) for x in line.split())
            yield n, t, (c0, c1, c2, c3), G


def klass(t, c):
    j = jclass(t, c)
    if j:
        return f"j{j}", j
    x = t + 6
    y = (c[1] + 4, c[2] + 2, abs(c[3]))
    return f"p{sum(1 for v in y if v > x)}", 0


def new_stat():
    return [0, 0, 0, 0, None, None]


def add(s, G):
    s[0] += 1
    s[1 if G < 0 else 2 if G == 0 else 3] += 1
    s[4] = G if s[4] is None else min(s[4], G)
    s[5] = G if s[5] is None else max(s[5], G)


def table(title, st, keys_sp=("2N>=1", "N=0")):
    print(title)
    print(f"  {'spin':6s} {'class':5s} {'count':>8s} {'neg':>8s} {'zero':>7s} {'pos':>8s}   min   max")
    for sp in keys_sp:
        for cl in CLASSES:
            s = st.get((sp, cl))
            if s:
                print(f"  {sp:6s} {cl:5s} {s[0]:8d} {s[1]:8d} {s[2]:7d} {s[3]:8d}   {s[4]}   {s[5]}")


def main():
    path = sys.argv[1]
    old = {}
    for name, p in OLD.items():
        for n, t, c, G in read(p):
            old[(n, t, c)] = (G, name)
    f30 = {(n, t, c): G for n, t, c, G in read(F30)}
    print(f"read {len(old)} earlier cases (W60, P80) and {len(f30)} F30 cases")

    tot, totnew = {}, {}
    lev = collections.defaultdict(dict)
    levnew = collections.defaultdict(dict)
    viol, violnew, violX, violXnew = [], [], [], []
    mism_old, n_common_old = [], 0
    f46_le30 = {}
    pos_out = collections.Counter()
    p1pos = collections.Counter()
    first_pos = {}
    nmax = 0
    for n, t, c, G in read(path):
        nmax = max(nmax, n)
        sp = "N=0" if t == 0 else "2N>=1"
        cl, j = klass(t, c)
        key = (n, t, c)
        isnew = n >= 31 and key not in old
        if n <= 30:
            f46_le30[key] = G
        if key in old:
            n_common_old += 1
            if old[key][0] != G:
                mism_old.append((key, G, old[key]))
        for st, levst, cond in ((tot, lev, True), (totnew, levnew, isnew)):
            if not cond:
                continue
            add(st.setdefault((sp, cl), new_stat()), G)
            add(levst[n].setdefault((sp, cl), new_stat()), G)
        if j and (-1) ** j * G < 0:
            viol.append((n, t, c, G, cl))
            if isnew:
                violnew.append((n, t, c, G, cl))
        if t >= 1 and cl in ("p2", "p3") and (-1) ** int(cl[1]) * G < 0:
            violX.append((n, t, c, G, cl))
            if isnew:
                violXnew.append((n, t, c, G, cl))
        if not j and cl != "p0" and G > 0:
            pos_out[(sp, cl)] += 1
            first_pos.setdefault((sp, cl), (n, t, c, G))
            if cl == "p1" and t >= 1:
                x = t + 6
                p1pos[("y1-x", c[1] + 4 - x, "x-y2", x - (c[2] + 2))] += 1

    print(f"F46 cases file: {path}, levels 1..{nmax}")
    table("\n1. All exact cases, n <= %d (totals)" % nmax, tot)
    table("\n3. NEW region (31 <= n <= %d, not in W60 or P80)" % nmax, totnew)

    print("\n2. (S') violations (j in {1,2,3}, (-1)^j G < 0):")
    v1 = [v for v in viol if v[1] >= 1]
    v0 = [v for v in viol if v[1] == 0]
    print(f"   all cases:   2N>=1: {len(v1)}   N=0 (secondary): {len(v0)}" + (f"   first {viol[:10]}" if viol else ""))
    vn1 = [v for v in violnew if v[1] >= 1]
    print(f"   new region:  2N>=1: {len(vn1)}   N=0: {len(violnew) - len(vn1)}" + (f"   first {violnew[:10]}" if violnew else ""))
    nimg = sum(s[0] for (sp, cl), s in tot.items() if sp == "2N>=1" and cl[0] == "j")
    nimg_new = sum(s[0] for (sp, cl), s in totnew.items() if sp == "2N>=1" and cl[0] == "j")
    nimg0 = sum(s[0] for (sp, cl), s in tot.items() if sp == "N=0" and cl[0] == "j")
    nimg0_new = sum(s[0] for (sp, cl), s in totnew.items() if sp == "N=0" and cl[0] == "j")
    print(f"   image cases: 2N>=1 all {nimg}, new {nimg_new};  N=0 all {nimg0}, new {nimg0_new}")
    print("RESULT (S'): " + ("PASS: 0 violations with 2N >= 1 on the BGG image, n <= %d (full ball)" % nmax
                             if not v1 else f"FAIL: {len(v1)} violations, first {v1[0]}"))

    print("\n4. Secondary (X): 2N>=1, outside the image, p in {2,3}, (-1)^p G < 0:")
    print(f"   all: {len(violX)}   new region: {len(violXnew)}" + (f"   first {violX[:10]}" if violX else ""))

    print("\n5. Consistency:")
    miss30 = [k for k in f30 if k not in f46_le30]
    extra30 = [k for k in f46_le30 if k not in f30]
    diff30 = [k for k in f30 if k in f46_le30 and f30[k] != f46_le30[k]]
    print(f"   F46 (n<=30) vs F30: {len(f46_le30)} vs {len(f30)} cases; missing {len(miss30)}, extra {len(extra30)}, "
          f"different G {len(diff30)} -> {'EQUAL' if not (miss30 or extra30 or diff30) else 'DIFFER'}")
    print(f"   cases common with W60/P80: {n_common_old}, different G: {len(mism_old)}"
          + (f" first {mism_old[:5]}" if mism_old else ""))

    print("\n6. Per level (all cases; columns count/neg/zero/pos), 2N>=1:")
    print("   n   " + "  ".join(f"{cl:>22s}" for cl in CLASSES))
    for n in sorted(lev):
        row = []
        for cl in CLASSES:
            s = lev[n].get(("2N>=1", cl))
            row.append(f"{s[0]}/{s[1]}/{s[2]}/{s[3]}" if s else "-")
        print(f"   {n:2d}  " + "  ".join(f"{r:>22s}" for r in row))
    print("\n   Per level, N=0:")
    for n in sorted(lev):
        row = []
        for cl in CLASSES:
            s = lev[n].get(("N=0", cl))
            row.append(f"{s[0]}/{s[1]}/{s[2]}/{s[3]}" if s else "-")
        print(f"   {n:2d}  " + "  ".join(f"{r:>22s}" for r in row))
    print("\n   Per level, NEW region, 2N>=1 (count/neg/zero/pos):")
    for n in sorted(levnew):
        row = []
        for cl in CLASSES:
            s = levnew[n].get(("2N>=1", cl))
            row.append(f"{s[0]}/{s[1]}/{s[2]}/{s[3]}" if s else "-")
        print(f"   {n:2d}  " + "  ".join(f"{r:>22s}" for r in row))

    print("\n7. Exploratory: positives outside the image")
    for k in sorted(pos_out):
        print(f"   {k}: {pos_out[k]} positive, first {first_pos[k]}")
    print("   p=1 positives (2N>=1) by (y1-x, x-y2) doubled gaps, top 12:")
    for k, v in p1pos.most_common(12):
        print(f"     {k}: {v}")


if __name__ == "__main__":
    main()
