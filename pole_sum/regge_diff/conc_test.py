"""
Fermion-graded concentration test for a Regge differential (pre-registered in STATUS.md).

R(lambda, j): hatS_1 <- q^(2j/2) hatS_2 <- ... (hatS_k in degree k-1).  A grading b = (b_1 = 0, b_2, ...) splits
it into subcomplexes of fixed Q = F + b_k (Z, or Z/2 for parity).  A grading passes a class if every Q-piece,
at every doubled H-grade p <= P, has all its cohomology in the Bott degree d0 (rank inequalities, as in
complex/regge_complex.py conc_degrees but at the fixed degree d0), or is exact for a singular weight.

Input: results/shat_t_{plus,hole}_P{P}.json.gz written by sk_t.py (this folder's builder; reads no data).
Usage: conc_test.py [P=30] [R=30]
"""
import gzip
import itertools
import json
import os
import sys
import time
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
P = int(sys.argv[1]) if len(sys.argv) > 1 else 30
R = int(sys.argv[2]) if len(sys.argv) > 2 else 30
CAP = 20000            # stop counting survivors beyond this

PRIMARY = [  # label, doubled signed lambda, 2j, Bott degree
    ("A+", (1, 1, 1, 1), 3, 0), ("A-", (1, 1, 1, -1), 3, 0),
    ("B", (0, 0, 0, 0), 4, 0), ("C", (2, 0, 0, 0), 4, 0),
    ("D+", (1, 1, 1, 1), 5, 0), ("D-", (1, 1, 1, -1), 5, 0),
    ("E+", (3, 1, 1, 1), 1, 1), ("E-", (3, 1, 1, -1), 1, 1),
    ("F+", (5, 5, 1, 1), 1, 2), ("F-", (5, 5, 1, -1), 1, 2),
    ("G+", (7, 7, 7, 1), 1, 3), ("G-", (7, 7, 7, -1), 1, 3),
]
SINGULAR = [("Z:A+", (1, 1, 1, 1), 1, None), ("Z:A-", (1, 1, 1, -1), 1, None), ("Z:C", (2, 0, 0, 0), 2, None),
            ("Z:E+", (3, 1, 1, 1), 3, None), ("Z:E-", (3, 1, 1, -1), 3, None)]


def bott(c, j2):
    first = j2 + 6
    co = [c[0] + 6, c[1] + 4, c[2] + 2, abs(c[3])]
    return None if first in co else sum(1 for x in co if x > first)


for lab, c, j2, d0 in PRIMARY + SINGULAR:
    assert bott(c, j2) == d0, (lab, bott(c, j2), d0)


def load(conv):
    raw = json.load(gzip.open(os.path.join(HERE, "results", f"shat_t_{conv}_P{P}.json.gz"), "rt"))
    S = defaultdict(lambda: defaultdict(lambda: defaultdict(dict)))   # S[k][D2][class][f] = v
    for k, rows in raw["S"].items():
        for D2, f, c, v in rows:
            S[int(k)][D2][tuple(c)][f] = v
    return S


def conditions(S, classes):
    out = []
    for lab, c, j2, d0 in classes:
        for p2 in range(P + 1):
            terms = {}
            for k in S:
                D2 = p2 - (k - 1) * j2
                if D2 < 0:
                    continue
                fv = S[k].get(D2, {}).get(c)
                if fv:
                    terms[k] = fv
            if terms:
                out.append(dict(lab=lab, c=c, j2=j2, d0=d0, p2=p2, terms=terms, kmax=max(terms)))
    return out


def conc(x, d0):
    """x: {degree: dim}.  None if all cohomology can sit in degree d0 (exact if d0 is None), else
    (kind, degree, deficit)."""
    if not x:
        return None
    lo, hi = 0, max(x)
    if d0 is None:
        h = 0
        for M in range(lo, hi + 1):
            h = x.get(M, 0) - h
            if h < 0:
                return ("below", M, h)
        return None if h == 0 else ("chi", hi, h)
    h = 0
    for M in range(lo, d0):
        h = x.get(M, 0) - h
        if h < 0:
            return ("below", M, h)
    t = 0
    for M in range(hi, d0, -1):
        t = x.get(M, 0) - t
        if t < 0:
            return ("above", M, t)
    H = x.get(d0, 0) - h - t
    return None if H >= 0 else ("at d0", d0, H)


def check(cond, b, mod):
    """worst failure of a condition under grading b ({k: b_k}); mod = 2, 0 (Z) or None (ungraded)."""
    pieces = defaultdict(lambda: defaultdict(int))
    for k, fv in cond["terms"].items():
        for f, v in fv.items():
            if mod is None:
                Q = 0
            elif mod == 2:
                Q = (f + b[k]) % 2
            else:
                Q = f + b[k]
            pieces[Q][k - 1] += v
    worst = None
    for Q, x in pieces.items():
        r = conc(x, cond["d0"])
        if r and (worst is None or r[2] < worst[1][2]):
            worst = (Q, r, dict(sorted(x.items())))
    return worst


def search(conds, mod, cap=CAP):
    """Exhaustive backtracking over b (b_1 = 0).  Returns (number of survivors (capped), one survivor, sectors)."""
    sectors = sorted({k for cd in conds for k in cd["terms"]} | {1})
    by_k = defaultdict(list)
    for cd in conds:
        by_k[cd["kmax"]].append(cd)
    rng = (0, 1) if mod == 2 else range(-R, R + 1)
    b = {1: 0}
    found = [0, None]
    for cd in by_k[1]:
        if check(cd, b, mod):
            return 0, None, sectors

    def rec(i):
        if found[0] >= cap:
            return
        if i == len(sectors):
            found[0] += 1
            if found[1] is None:
                found[1] = dict(b)
            return
        k, prev = sectors[i], sectors[i - 1]
        for D in rng:
            b[k] = (b[prev] + D) % 2 if mod == 2 else b[prev] + D
            if all(check(cd, b, mod) is None for cd in by_k[k]):
                rec(i + 1)
        del b[k]
    rec(1)
    return found[0], found[1], sectors


def first_death(conds, b, mod):
    for cd in sorted(conds, key=lambda c: (c["p2"], c["lab"])):
        w = check(cd, b, mod)
        if w:
            return cd, w
    return None, None


def fmt_death(cd, w):
    if cd is None:
        return "SURVIVES all p<=%d" % P
    Q, (kind, M, deficit), x = w
    return f"dies p2={cd['p2']} class {cd['lab']} Q={Q} [{kind} deg {M}, deficit {deficit}] piece {x}"


def pstar(conds, mod):
    """largest cutoff p* with a surviving grading on all conditions p2 <= p*; survivor counts by cutoff."""
    counts = []
    best = -1
    for pc in range(P + 1):
        sub = [cd for cd in conds if cd["p2"] <= pc]
        if not sub:
            continue
        n, _, _ = search(sub, mod)
        counts.append((pc, n))
        if n == 0:
            break
        best = pc
    return best, counts


def closed_forms(sectors):
    ks = range(1, max(sectors) + 1)
    w = lambda k: 8 * (-(-k // 2) - 1)   # noqa: E731
    out = []
    for A in range(-12, 13):
        out.append((f"lin A={A}", {k: A * (k - 1) for k in ks}))
    for A in range(-12, 13):
        for B in range(-4, 5):
            if B:
                out.append((f"quad A={A} B={B}", {k: A * (k - 1) + B * k * (k - 1) // 2 for k in ks}))
    for A in range(-12, 13):
        for sg in (-1, -0.5, 0.5, 1):
            for tau in (-1, 0, 1):
                out.append((f"win A={A} sigma={sg} tau={tau}",
                            {k: int(A * (k - 1) + sg * w(k) + tau * (k % 2 == 0)) for k in ks}))
    return out


def main():
    t0 = time.time()
    tabs = {conv: load(conv) for conv in ("plus", "hole")}
    print(f"P={P} (doubled H-grade), R={R}; loaded tables [{time.time() - t0:.0f}s]")
    conds = {conv: conditions(tabs[conv], PRIMARY) for conv in tabs}
    sconds = {conv: conditions(tabs[conv], SINGULAR) for conv in tabs}
    print("conditions per class:", {lab: sum(1 for c in conds["plus"] if c["lab"] == lab) for lab, *_ in PRIMARY})
    secs = sorted({k for cd in conds["plus"] for k in cd["terms"]})
    print("sectors occurring:", secs)

    print("\n== (3) ungraded sanity (t = 1): Bott degree concentration ==")
    bad = [(cd["lab"], cd["p2"], check(cd, {}, None)) for cd in conds["plus"] if check(cd, {}, None)]
    print("  failures:", bad if bad else "none", f"({len(conds['plus'])} conditions)")
    bad = [(cd["lab"], cd["p2"]) for cd in sconds["plus"] if check(cd, {}, None)]
    print("  singular weights exact (Theorem Z):", "all" if not bad else bad)

    print("\n== (a) parity, universal ==")
    cp = conds["plus"]
    n, surv, sectors = search(cp, 2)
    print(f"  survivors: {n}" + (f", e.g. eps = {surv}" if surv else ""))
    best, counts = pstar(cp, 2)
    print(f"  p* = {best}; survivors by cutoff: {counts}")
    # every parity assignment: first death, histogram
    occ = sorted({k for cd in cp for k in cd["terms"]} - {1})
    hist = defaultdict(int)
    latest = []
    for bits in itertools.product((0, 1), repeat=len(occ)):
        b = {1: 0, **dict(zip(occ, bits))}
        cd, w = first_death(cp, b, 2)
        key = cd["p2"] if cd else 999
        hist[key] += 1
        latest.append((key, bits, cd, w))
    print(f"  {2 ** len(occ)} sign vectors over sectors {occ}; first-death grade histogram: {dict(sorted(hist.items()))}")
    latest.sort(key=lambda r: -r[0])
    for key, bits, cd, w in latest[:4]:
        print("   latest:", "eps(k)=", {k: (-1) ** x for k, x in zip(occ, bits)}, fmt_death(cd, w))
    for lab in ("trivial eps=+1", "eps=(-1)^k"):
        b = {k: (0 if lab.startswith("trivial") else k % 2) for k in [1] + occ}
        print(f"   {lab}:", fmt_death(*first_death(cp, b, 2)))

    for conv in ("plus", "hole"):
        cs = conds[conv]
        print(f"\n== (b0) integer shifts, universal, convention {conv}, |D_k| <= {R} ==")
        n, surv, sectors = search(cs, 0)
        print(f"  survivors: {n}" + (f", e.g. b = {surv}" if surv else ""))
        best, counts = pstar(cs, 0)
        print(f"  p* = {best}; survivors by cutoff: {counts}")
        print(f"== (b1) closed forms, convention {conv} ==")
        hist = defaultdict(int)
        rows = []
        for name, b in closed_forms(sectors):
            cd, w = first_death(cs, b, 0)
            hist[cd["p2"] if cd else 999] += 1
            rows.append((cd["p2"] if cd else 999, name, fmt_death(cd, w)))
        print(f"  {len(rows)} closed forms; first-death grade histogram: {dict(sorted(hist.items()))}")
        rows.sort(key=lambda r: -r[0])
        for r in rows[:6]:
            print(f"   {r[1]}: {r[2]}")
        for name in ("lin A=0", "lin A=1", "lin A=-1", "lin A=8", "lin A=-8"):
            r = [x for x in rows if x[1] == name][0]
            print(f"   {r[1]}: {r[2]}")

    print("\n== secondary (1): per-class gradings (b may depend on the class) ==")
    for mod, conv in ((2, "plus"), (0, "plus"), (0, "hole")):
        line = []
        for lab, *_ in PRIMARY:
            sub = [cd for cd in conds[conv] if cd["lab"] == lab]
            n, surv, _ = search(sub, mod)
            if n:
                line.append(f"{lab}: survives ({n}{'+' if n >= CAP else ''})")
            else:
                best, counts = pstar(sub, mod)
                cd, w = None, None
                line.append(f"{lab}: dead, p*={best}")
        print(f"  [{'parity' if mod == 2 else 'Z ' + conv}] " + "; ".join(line))

    print("\n== secondary (2): singular weights, exact in every Q-piece (t-refined Theorem Z) ==")
    for mod, conv in ((2, "plus"), (0, "plus"), (0, "hole")):
        line = []
        for lab, *_ in SINGULAR:
            sub = [cd for cd in sconds[conv] if cd["lab"] == lab]
            n, surv, _ = search(sub, mod)
            line.append(f"{lab}: {'survives (%d%s)' % (n, '+' if n >= CAP else '') if n else 'dead, p*=%d' % pstar(sub, mod)[0]}")
        print(f"  [{'parity' if mod == 2 else 'Z ' + conv}] " + "; ".join(line))
    print(f"\ndone [{time.time() - t0:.0f}s]")


if __name__ == "__main__":
    main()
