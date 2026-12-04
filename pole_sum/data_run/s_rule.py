"""
Sign rule (S) and positivity scan (P) from one S_k build (pre-registered in STATUS.md, 2026-11-28).

Builds every S_k with sk_stream.py (region: --delta D (doubled excess window) or --delta full), or loads
its own gzip cache, then for every level n <= nmax:

(S)  untruncated pole sum G_N(lam) = sum_k (-1)^k mult_lam [q^(n-kN)] S_k on signed classes lam with
     l2 > N, split into  l3 > N  (prediction: G <= 0)  and  l2 > N >= l3  (no prediction),
     for 2N >= 1 and separately for N = 0.  A case counts only if it is exact: for every k that can
     contribute at doubled grade D2 = 2n - k 2N, c0 <= (2 nmax - D2)//k + delta (always, for full).
     "window" cases additionally satisfy c0 - 2N <= delta.
(P)  the truncated pole sum and the singlet line, with the functions `level` and `singlet` of
     ../positivity_scan/scan.py (imported, unmodified), records in scan.py's jsonl format.

Reads no data.  Outputs (prefix OUT):
  OUT_S.jsonl      per level: counts / min / max / argmax per category and region, positives in full
  OUT_P.jsonl      per level (P) records, exactly scan.py's fields
  OUT_cases.tsv.gz every exact (S)-region case: n, 2N, c0..c3, G, window flag (l2 > N only)
  cache            --cache path (.json.gz): the signed S_k class tables
Usage: s_rule.py --nmax 60 --delta 16 --twoNmin 0 --out results/W60 --cache ../../data/large/sk_tables/S60_d16.json.gz
"""
import argparse
import gzip
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
POLE = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(POLE, "positivity_scan"))
import sk_stream  # noqa: E402
import scan  # noqa: E402  (level, singlet: unmodified)
import sk_region  # noqa: E402  (merged: unmodified)
from sk_fast import e_k, depth  # noqa: E402


def load_or_build(nmax, twoNmin, delta, cache, log):
    if cache and os.path.exists(cache):
        with gzip.open(cache, "rt") as f:
            raw = json.load(f)
        assert raw["nmax"] == nmax and raw["twoNmin"] == twoNmin and raw["delta"] == delta, "cache mismatch"
        log(f"S_k from cache {cache}")
        return {int(k): {int(d): {tuple(r[:4]): int(r[4]) for r in rows} for d, rows in g.items()}
                for k, g in raw["S"].items()}
    t0 = time.time()
    S = sk_stream.build_all(nmax, twoNmin, delta, log=log)
    log(f"built S_k for k = 2..{max(S)} [{time.time() - t0:.0f}s, peak {sk_stream.rss_mb():.0f} MB]")
    if cache:
        os.makedirs(os.path.dirname(os.path.abspath(cache)), exist_ok=True)
        tmp = cache + ".tmp"
        with gzip.open(tmp, "wt", compresslevel=9) as f:
            json.dump({"nmax": nmax, "twoNmin": twoNmin, "delta": delta,
                       "format": "S[k][doubled grade D2] = list of [c0,c1,c2,c3 (signed, doubled), mult]; "
                                 "built by pole_sum/data_run/sk_stream.py",
                       "S": {k: {d: [list(c) + [v] for c, v in cl.items()] for d, cl in g.items()}
                             for k, g in S.items()}}, f, separators=(",", ":"))
        os.replace(tmp, cache)
    return S


def s_level(S, n, nmax, twoNmin, delta):
    """All exact cases with l2 > N at level n: list of (twoN, c, G, window, per_pole)."""
    out = []
    for twoN in range(max(twoNmin, 0), n + 1):
        vals, per = {}, {}
        for k, ser in S.items():
            D2 = 2 * n - k * twoN
            if D2 < 2 * e_k(k):
                continue
            for c, v in ser.get(D2, {}).items():
                if c[0] > twoN and (c[0] - twoN) % 2 == 0:
                    sg = 1 if k % 2 == 0 else -1
                    vals[c] = vals.get(c, 0) + sg * v
                    per.setdefault(c, {})[k] = sg * v
        for c, G in vals.items():
            if delta is not None:
                ok = all(c[0] <= (2 * nmax - (2 * n - k * twoN)) // k + delta
                         for k in S if 2 * n - k * twoN >= 2 * e_k(k))
                if not ok:
                    continue
                win = c[0] - twoN <= delta
            else:
                win = True
            out.append((twoN, c, G, win, per[c]))
    return out


def cat_of(twoN, c):
    a = "N=0" if twoN == 0 else "2N>=1"
    b = "l3>N" if c[1] > twoN else "l3<=N"
    return a + "," + b


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nmax", type=int, required=True)
    ap.add_argument("--delta", required=True)
    ap.add_argument("--twoNmin", type=int, default=0)
    ap.add_argument("--out", required=True)
    ap.add_argument("--cache", default=None)
    ap.add_argument("--noS", action="store_true")
    args = ap.parse_args()
    delta = None if args.delta == "full" else int(args.delta)
    t0 = time.time()

    def log(s):
        print(s, flush=True)

    S = load_or_build(args.nmax, args.twoNmin, delta, args.cache, log)
    log(f"[{time.time() - t0:.0f}s] S_k ready; rss {sk_stream.cur_rss_mb():.0f} MB")

    # ---------------------------------------------------------------- (P) and singlet line
    if args.twoNmin == 0:
        # restrict to the delta = 0 region so that scan.level sees exactly what it is defined on
        M = sk_region.merged(S)
        fP = open(args.out + "_P.jsonl", "w")
        negP = []
        for n in range(1, args.nmax + 1):
            F, kmax = scan.level(M, n)
            nz = {c: t for c, (t, _) in F.items() if t != 0}
            zeros = sum(1 for t, _ in F.values() if t == 0)
            neg = {c: F[c] for c, t in nz.items() if t < 0}
            cmin = min(nz, key=lambda c: (nz[c], c)) if nz else None
            s, sper = scan.singlet(M, n)
            Fs, _ = scan.level(S, n)
            nzs = {c: t for c, (t, _) in Fs.items() if t != 0}
            negs = sorted((t, c) for c, (t, _) in Fs.items() if t < 0)
            rec = {"n": n, "classes": len(nz), "zero_classes": zeros, "heads": sum(nz.values()), "kmax": kmax,
                   "min": nz[cmin] if nz else None, "argmin": list(cmin) if cmin else None,
                   "negatives": [{"class": list(c), "value": t, "per_pole": {str(k): v for k, v in sorted(p.items())}}
                                 for c, (t, p) in sorted(neg.items(), key=lambda x: x[1][0])],
                   "singlet": s,
                   "signed_classes": len(nzs), "signed_min": min(nzs.values()) if nzs else None,
                   "signed_negatives": [[list(c), t] for t, c in negs]}
            fP.write(json.dumps(rec) + "\n")
            fP.flush()
            if neg or negs or s < 0:  # 2026-12-04 hygiene: also fail on chirality-resolved negatives
                negP.append(n)
            log(f"(P) n={n}: {len(nz)} classes, heads {rec['heads']}, min {rec['min']}, {len(neg)} negative, "
                f"singlet {s}{'  NEGATIVE SINGLET' if s < 0 else ''}, signed negatives {len(negs)}")
        fP.close()
        del M
        log("RESULT (P): " + ("PASS: no negative class (2N>=1, merged and chirality-resolved) and singlet line >= 0 for n <= %d" % args.nmax
                              if not negP else f"FAIL at n = {negP}"))

    # ---------------------------------------------------------------- (S)
    if args.noS:
        return
    fS = open(args.out + "_S.jsonl", "w")
    fC = gzip.open(args.out + "_cases.tsv.gz", "wt", compresslevel=6)
    tot = {}
    positives = []
    for n in range(1, args.nmax + 1):
        cases = s_level(S, n, args.nmax, args.twoNmin, delta)
        rec = {"n": n}
        for twoN, c, G, win, per in cases:
            fC.write(f"{n}\t{twoN}\t{c[0]}\t{c[1]}\t{c[2]}\t{c[3]}\t{G}\t{int(win)}\n")
            for reg in (("window",) if win else ()) + ("exact",):
                key = cat_of(twoN, c) + "|" + reg
                r = rec.setdefault(key, {"count": 0, "neg": 0, "zero": 0, "pos": 0, "min": None, "max": None,
                                         "argmax": None})
                r["count"] += 1
                if G < 0:
                    r["neg"] += 1
                elif G == 0:
                    r["zero"] += 1
                else:
                    r["pos"] += 1
                if r["min"] is None or G < r["min"]:
                    r["min"] = G
                if r["max"] is None or G > r["max"]:
                    r["max"], r["argmax"] = G, [twoN] + list(c)
                t = tot.setdefault(key, {"count": 0, "neg": 0, "zero": 0, "pos": 0, "min": None, "max": None,
                                         "argmax": None, "nmax_case": 0})
                for f in ("count",):
                    t[f] += 1
                t["neg" if G < 0 else "zero" if G == 0 else "pos"] += 1
                if t["min"] is None or G < t["min"]:
                    t["min"] = G
                if t["max"] is None or G > t["max"]:
                    t["max"], t["argmax"] = G, [n, twoN] + list(c)
                t["nmax_case"] = n
            if G > 0 and c[1] > twoN:
                positives.append({"n": n, "twoN": twoN, "class": list(c), "G": G, "window": win,
                                  "per_pole": {str(k): v for k, v in sorted(per.items())}})
        rec["positives_l3gtN"] = [p for p in positives if p["n"] == n]
        fS.write(json.dumps(rec, default=str) + "\n")
        fS.flush()
        k1 = "2N>=1,l3>N|exact"
        r = rec.get(k1, {})
        log(f"(S) n={n}: l3>N exact cases {r.get('count', 0)} (neg {r.get('neg', 0)}, zero {r.get('zero', 0)}, "
            f"pos {r.get('pos', 0)}), min {r.get('min')}, max {r.get('max')}; "
            f"N=0,l3>0: {rec.get('N=0,l3>N|exact', {}).get('count', 0)} cases, "
            f"pos {rec.get('N=0,l3>N|exact', {}).get('pos', 0)} [{time.time() - t0:.0f}s]")
        for p in rec["positives_l3gtN"][:20]:
            log(f"    POSITIVE {p}")
    fC.close()
    fS.write(json.dumps({"totals": tot}, default=str) + "\n")
    fS.close()
    for key in sorted(tot):
        log(f"TOTAL {key}: {tot[key]}")
    bad = [p for p in positives if p["twoN"] >= 1]
    log("RESULT (S): " + ("PASS: no positive G with 2N>=1, l3>N among exact cases for n <= %d" % args.nmax
                          if not bad else f"FAIL: {len(bad)} positive cases, first {bad[0]}"))
    log(f"peak RSS {sk_stream.rss_mb():.0f} MB, total {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
