"""
Separate verification of sk_stream.py against the committed builders (no data read).

(1) delta = 0 against ../positivity_scan/sk_region.py (signed classes, every k, every grade): equal.
(2) delta = None (full ball, no truncation) against ../sk_fast.py Builder.internal + DomTable.decompose
    (all signed classes, no truncation): equal.
(3) delta = D > 0 against (2): the kept classes are exactly the full classes with c0 <= lmax_d + D.
Usage: check_sk_stream.py NMAX [D]
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
POLE = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(POLE, "positivity_scan"))
sys.path.insert(0, POLE)
import sk_stream  # noqa: E402
import sk_region  # noqa: E402
import sk_fast  # noqa: E402

nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 14
D = int(sys.argv[2]) if len(sys.argv) > 2 else 8
log = lambda s: print(s, flush=True)  # noqa: E731

t0 = time.time()
ref0 = sk_region.build_all(nmax, 0, log=lambda s: None)
t1 = time.time()
new0 = sk_stream.build_all(nmax, 0, 0, log=lambda s: None)
t2 = time.time()
assert set(ref0) == set(new0), "k sets"
bad = [k for k in ref0 if ref0[k] != new0[k]]
log(f"(1) delta=0 vs sk_region, nmax={nmax}: {len(ref0)} k, "
    f"{sum(len(c) for s in ref0.values() for c in s.values())} classes, mismatching k: {bad} "
    f"[{t1 - t0:.1f}s vs {t2 - t1:.1f}s]")
assert not bad

# full reference from sk_fast (twoNmin = 0 depth), all signed classes
Gmax = max(sk_fast.depth(k, nmax, 0) for k in ref0)
B = sk_fast.Builder(Gmax, log=lambda s: None)
full = {}
for k in ref0:
    F = B.internal(k, sk_fast.depth(k, nmax, 0))
    ser = {}
    for d, f in enumerate(F):
        irr = B.T.to_dict(B.T.decompose(f))
        irr = {w: v for w, v in irr.items() if v}
        if irr:
            ser[d + 2 * sk_fast.e_k(k)] = irr
    full[k] = ser
t3 = time.time()
newf = sk_stream.build_all(nmax, 0, None, log=lambda s: None)
t4 = time.time()
bad = [k for k in full if full[k] != newf[k]]
log(f"(2) full vs sk_fast (untruncated), nmax={nmax}: "
    f"{sum(len(c) for s in full.values() for c in s.values())} classes, mismatching k: {bad} "
    f"[{t3 - t2:.1f}s vs {t4 - t3:.1f}s]")
assert not bad

newd = sk_stream.build_all(nmax, 0, D, log=lambda s: None)
bad = []
for k in full:
    exp = {}
    for D2, cl in full[k].items():
        lm = (2 * nmax - D2) // k
        if lm < 0:
            continue
        c = {w: v for w, v in cl.items() if w[0] <= lm + D}
        if c:
            exp[D2] = c
    if exp != newd[k]:
        bad.append(k)
log(f"(3) delta={D} vs truncated full, nmax={nmax}: "
    f"{sum(len(c) for s in newd.values() for c in s.values())} classes, mismatching k: {bad}")
assert not bad
log("ALL PASS")
