"""
Cross-check of the converted GMSZ small-zip per-rep series (verification step; reads converted GMSZ
tables, our r9 data, and optionally a closed-form r9 table).

Super per-rep files (rep_fundamentals_1000, rep_0_0_0_0_level_1000, rep_2_0_0_0_level_1000,
rep_50lowest_level_500): key L, Dynkin (a,b,c,d) -> multiplicity of the SO(9) super-rep.
  (1) offset: n = L + 1 established by exact agreement with r9_to40 (both offsets 0 and 1 tested);
  (2) every entry at n <= 40 equals r9_to40; every r9 irrep of the listed Dynkin labels occurs;
  (3) internal: every entry with L <= 225 equals the big table Super/level_225 (streamed);
  (4) optional: entries with 40 < n <= nmax_cf equal a closed-form r9 table (Corollary A1), if given.
Ordinary/level_1000_50low: key L -> the 50 lowest SO(9) irreps of the full level (expected r9_n x (44+84+128)).
  (5) offsets 0/1 tested against r9_n x 256 (Brauer-Klimyk tensor product in B4), n <= 40.
Usage: check_small.py CONVERTED_SMALL_DIR R9JSON [BIG225.tsv.gz] [CLOSED_FORM_R9.json.gz]
"""
import gzip
import itertools
import json
import os
import sys

RHO = (7, 5, 3, 1)


def dyn_to_amb(a, b, c, d):
    return (2 * a + 2 * b + 2 * c + d, 2 * b + 2 * c + d, 2 * c + d, d)


def amb_to_dyn(x):
    return ((x[0] - x[1]) // 2, (x[1] - x[2]) // 2, (x[2] - x[3]) // 2, x[3])


def load_gz(p):
    with gzip.open(p, "rt") as f:
        return json.load(f)


def r9_ref(path):
    D = json.load(open(path))["levels"]
    return {int(n): {tuple(e["dynkin"]): e["mult"] for e in lv["r9_B4"]} for n, lv in D.items()}


def parse_key(s):
    return tuple(int(x) for x in s.split(","))


def check_super(name, data, ref, offset):
    """Returns (#compared, #mismatch, #missing) for n = L + offset <= max(ref)."""
    nmax = max(ref)
    reps = set()
    for L, dd in data.items():
        reps |= {parse_key(k) for k in dd}
    comp = mis = miss = 0
    first = []
    for L, dd in data.items():
        n = int(L) + offset
        if n < 1 or n > nmax:
            continue
        got = {parse_key(k): v for k, v in dd.items()}
        for w in reps:
            e = ref[n].get(w, 0)
            g = got.get(w, 0)
            if e or g:
                comp += 1
                if e != g:
                    mis += 1
                    if g == 0:
                        miss += 1
                    if len(first) < 3:
                        first.append((n, w, g, e))
    return comp, mis, miss, first, reps


# ---------------------------------------------------------------- B4 tensor products
def weights_9():
    return {**{tuple(2 * s if i == j else 0 for i in range(4)): 1 for j in range(4) for s in (1, -1)}, (0, 0, 0, 0): 1}


def mul(A, B):
    out = {}
    for a, x in A.items():
        for b, y in B.items():
            w = tuple(i + j for i, j in zip(a, b))
            out[w] = out.get(w, 0) + x * y
    return out


def sub(A, B):
    out = dict(A)
    for w, v in B.items():
        out[w] = out.get(w, 0) - v
    return {w: v for w, v in out.items() if v}


def sym2(A):
    """Sym^2 of a weight multiset (with multiplicities)."""
    items = list(A.items())
    out = {}
    for i, (a, x) in enumerate(items):
        w = tuple(2 * t for t in a)
        out[w] = out.get(w, 0) + x * (x + 1) // 2
        for b, y in items[i + 1:]:
            w = tuple(s + t for s, t in zip(a, b))
            out[w] = out.get(w, 0) + x * y
    return out


def lam3_9():
    ws = [w for w, m in weights_9().items() for _ in range(m)]
    out = {}
    for c in itertools.combinations(range(len(ws)), 3):
        w = tuple(sum(ws[i][j] for i in c) for j in range(4))
        out[w] = out.get(w, 0) + 1
    return out


def V256():
    w9 = weights_9()
    w16 = {w: 1 for w in itertools.product((1, -1), repeat=4)}
    s44 = sub(sym2(w9), {(0, 0, 0, 0): 1})
    l84 = lam3_9()
    g128 = sub(mul(w9, w16), w16)
    V = {}
    for C in (s44, l84, g128):
        for w, v in C.items():
            V[w] = V.get(w, 0) + v
    assert sum(V.values()) == 256
    return V


def bk_tensor(r9n, V):
    """r9_n (dict Dynkin -> mult) x V, by Brauer-Klimyk; returns dict Dynkin -> mult."""
    out = {}
    for dyn, m in r9n.items():
        lam = dyn_to_amb(*dyn)
        for nu, c in V.items():
            x = [lam[i] + nu[i] + RHO[i] for i in range(4)]
            ab = [abs(t) for t in x]
            if 0 in ab or len(set(ab)) < 4:
                continue
            order = sorted(range(4), key=lambda i: -ab[i])
            y = [ab[i] for i in order]
            # sign: permutation parity * (-1)^(number of negative entries)
            inv = sum(1 for i in range(4) for j in range(i + 1, 4) if order[i] > order[j])
            sg = (-1) ** inv * (-1) ** sum(1 for t in x if t < 0)
            mu = tuple(y[i] - RHO[i] for i in range(4))
            k = amb_to_dyn(mu)
            out[k] = out.get(k, 0) + sg * m * c
    return {k: v for k, v in out.items() if v}


def main():
    src, r9p = sys.argv[1], sys.argv[2]
    big = sys.argv[3] if len(sys.argv) > 3 and sys.argv[3] != "-" else None
    cf = sys.argv[4] if len(sys.argv) > 4 else None
    ref = r9_ref(r9p)
    ok = True
    files = ["rep_fundamentals_1000", "rep_0_0_0_0_level_1000", "rep_2_0_0_0_level_1000", "rep_50lowest_level_500"]
    datas = {f: load_gz(os.path.join(src, "Super", f + ".json.gz")) for f in files}
    for f in files:
        res = {off: check_super(f, datas[f], ref, off)[:4] for off in (0, 1)}
        print(f"(1,2) Super/{f}: offset 0 -> {res[0][:3]} ; offset 1 -> compared {res[1][0]}, mismatches {res[1][1]}, "
              f"missing {res[1][2]}" + (f", first {res[1][3]}" if res[1][1] else ""))
        ok &= res[1][1] == 0 and res[0][1] > 0
    if big:
        want = {}
        for f in files:
            for L, dd in datas[f].items():
                if int(L) <= 225:
                    for k, v in dd.items():
                        want[(int(L), parse_key(k))] = (v, f)
        reps = {w for (_, w) in want}
        seen = {}
        with gzip.open(big, "rt") as fh:
            for line in fh:
                L, a, b, c, d, m = line.split()
                key = (int(L), (int(a), int(b), int(c), int(d)))
                if key[1] in reps:
                    seen[key] = int(m)
        mis = [(k, want[k][0], seen.get(k)) for k in want if seen.get(k) != want[k][0]]
        extra = [k for k in seen if k not in want and k[1] in {w for (_, w) in want if True}]
        # entries present in the big table but absent (zero) in a per-rep file covering that rep
        covered = {}
        for f in files:
            rs = set()
            for L, dd in datas[f].items():
                rs |= {parse_key(k) for k in dd}
            Ls = {int(L) for L in datas[f]}
            covered[f] = (rs, Ls)
        extra = [k for k in seen if k not in want and any(k[1] in rs and k[0] in Ls for rs, Ls in covered.values())]
        print(f"(3) per-rep files vs big Super/level_225 (L <= 225): {len(want)} entries compared, "
              f"{len(mis)} mismatches, {len(extra)} entries in the big table missing from the per-rep files"
              + (f"; first {mis[:3]} {extra[:3]}" if mis or extra else ""))
        ok &= not mis and not extra
    if cf:
        C = load_gz(cf)
        crf = {int(n): {parse_key(k): int(v) for k, v in lv.items()} for n, lv in C["r9_dynkin"].items()}
        lo = max(ref) + 1
        hi = max(crf)
        for f in files:
            comp = mis = 0
            first = []
            reps = set()
            for L, dd in datas[f].items():
                reps |= {parse_key(k) for k in dd}
            for L, dd in datas[f].items():
                n = int(L) + 1
                if not lo <= n <= hi:
                    continue
                got = {parse_key(k): v for k, v in dd.items()}
                for w in reps:
                    e, g = crf[n].get(w, 0), got.get(w, 0)
                    if e or g:
                        comp += 1
                        if e != g:
                            mis += 1
                            first = first or [(n, w, g, e)]
            print(f"(4) Super/{f} vs closed-form r9, {lo} <= n <= {hi}: {comp} compared, {mis} mismatches {first}")
            ok &= mis == 0
    # ordinary
    od = load_gz(os.path.join(src, "Ordinary", "level_1000_50low.json.gz"))
    V = V256()
    reps = set()
    for L, dd in od.items():
        reps |= {parse_key(k) for k in dd}
    res = {}
    for off in (0, 1):
        comp = mis = 0
        first = []
        for n in range(1, max(ref) + 1):
            L = n - off
            if str(L) not in od:
                continue
            full = bk_tensor(ref[n], V)
            got = {parse_key(k): v for k, v in od[str(L)].items()}
            for w in reps:
                e, g = full.get(w, 0), got.get(w, 0)
                if e or g:
                    comp += 1
                    if e != g:
                        mis += 1
                        if len(first) < 3:
                            first.append((n, w, g, e))
        res[off] = (comp, mis, first)
    print(f"(5) Ordinary/level_1000_50low vs r9_n x (44+84+128), n <= {max(ref)}: offset L=n -> {res[0][:2]} "
          f"{res[0][2] if res[0][1] else ''}; offset L=n-1 -> {res[1][:2]}")
    ok &= min(res[0][1], res[1][1]) == 0
    print("PASS" if ok else "FAIL")


if __name__ == "__main__":
    main()
