"""
Positivity scan of the truncated pole sum (pre-registered in STATUS.md, 2026-11-27).

For every level n <= nmax and every class (N; lambda_8), 2N >= 1, l2 <= N:
    E_n(N; lambda_8) = sum_{k>=2} (-1)^k mult_{lambda_8} [q^(n-kN)] S_k,
with S_k built by sk_region.py (formula of ../sk_fast.py, chiralities scs, not re-fitted).
Also the singlet line  1 + sum_k (-1)^k mult_singlet [q^n] S_k.

Classes are chirality-merged, key (2N; l2, l3, l4, |l5|) doubled, as in ../validate_heads.py: this is
criterion (P).  The same sum over signed l5 is recorded alongside (not part of (P)).

Per level it records: number of non-zero classes, number of classes cancelling to 0, sum of heads,
largest contributing pole, minimum coefficient and where, every negative class with its per-pole
contributions, and the singlet-line value.  It does not stop at a negative.

Reads no data.  Usage: scan.py --nmax 50 [--cache S50.json] [--out results/scan_n50.jsonl]
"""
import argparse
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sk_region  # noqa: E402


def load_or_build(nmax, cache, log):
    if cache and os.path.exists(cache):
        raw = json.load(open(cache))
        if raw["nmax"] >= nmax and raw["twoNmin"] == 0:
            log(f"S_k from cache {cache} (nmax {raw['nmax']})")
            return {int(k): {int(d): {tuple(json.loads(c)): v for c, v in cl.items()} for d, cl in g.items()}
                    for k, g in raw["S"].items()}
    t0 = time.time()
    S = sk_region.build_all(nmax, 0, log=log)
    log(f"built S_k for k = 2..{max(S)} [{time.time() - t0:.0f}s]")
    if cache:
        json.dump({"nmax": nmax, "twoNmin": 0,
                   "S": {k: {d: {json.dumps(list(c)): v for c, v in cl.items()} for d, cl in g.items()}
                         for k, g in S.items()}}, open(cache, "w"))
    return S


def level(S, n):
    """Truncated pole sum at level n, every 2N >= 1: {(2N,) + class: (total, {k: contribution})}."""
    F = {}
    kmax = 0
    for twoN in range(n, 0, -1):
        for k, ser in S.items():
            cl = ser.get(2 * n - k * twoN)
            if not cl:
                continue
            sgn = 1 if k % 2 == 0 else -1
            used = False
            for c, v in cl.items():
                if c[0] <= twoN and (c[0] - twoN) % 2 == 0:
                    key = (twoN,) + c
                    tot, per = F.get(key, (0, {}))
                    per[k] = per.get(k, 0) + sgn * v
                    F[key] = (tot + sgn * v, per)
                    used = True
            if used:
                kmax = max(kmax, k)
    return F, kmax


def singlet(S, n):
    tot, per = 1, {}
    for k, ser in S.items():
        v = ser.get(2 * n, {}).get((0, 0, 0, 0), 0)
        if v:
            per[k] = (1 if k % 2 == 0 else -1) * v
            tot += per[k]
    return tot, per


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nmax", type=int, default=40)
    ap.add_argument("--cache", default=None)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    t0 = time.time()

    def log(s):
        print(s, flush=True)

    Ssigned = load_or_build(args.nmax, args.cache, log)
    S = sk_region.merged(Ssigned)
    out = open(args.out, "w") if args.out else None
    negative_levels = []
    for n in range(1, args.nmax + 1):
        F, kmax = level(S, n)
        nz = {c: t for c, (t, _) in F.items() if t != 0}
        zeros = sum(1 for t, _ in F.values() if t == 0)
        neg = {c: F[c] for c, t in nz.items() if t < 0}
        cmin = min(nz, key=lambda c: (nz[c], c)) if nz else None
        s, sper = singlet(S, n)
        Fs, _ = level(Ssigned, n)
        nzs = {c: t for c, (t, _) in Fs.items() if t != 0}
        negs = sorted((t, c) for c, (t, _) in Fs.items() if t < 0)
        rec = {"n": n, "classes": len(nz), "zero_classes": zeros, "heads": sum(nz.values()), "kmax": kmax,
               "min": nz[cmin] if nz else None, "argmin": list(cmin) if cmin else None,
               "negatives": [{"class": list(c), "value": t, "per_pole": {str(k): v for k, v in sorted(p.items())}}
                             for c, (t, p) in sorted(neg.items(), key=lambda x: x[1][0])],
               "singlet": s,
               "signed_classes": len(nzs), "signed_min": min(nzs.values()) if nzs else None,
               "signed_negatives": [[list(c), t] for t, c in negs]}
        if out:
            out.write(json.dumps(rec) + "\n")
            out.flush()
        if neg:
            negative_levels.append(n)
        log(f"n={n}: {len(nz)} classes (+{zeros} cancel to 0), {rec['heads']} heads, poles up to k={kmax}, "
            f"min {rec['min']} at {rec['argmin']}, {len(neg)} negative; singlet line {s}; "
            f"signed l5: {len(nzs)} classes, {len(negs)} negative"
            + ("  NEGATIVE SINGLET" if s < 0 else "") + f" [{time.time() - t0:.0f}s]")
        for r in rec["negatives"][:10]:
            log(f"    NEG {r['class']} = {r['value']}  per pole {r['per_pole']}")
    import resource
    log(f"peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024:.0f} MB, total {time.time() - t0:.0f}s")
    log("RESULT: " + ("PASS (P): no negative class with 2N >= 1 for n <= %d" % args.nmax if not negative_levels
                      else f"FAIL (P): negative classes at n = {negative_levels}"))


if __name__ == "__main__":
    main()
