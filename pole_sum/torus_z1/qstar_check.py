"""
Post-hoc check (not pre-registered): the GKM charge Q* = n_h - N2 with the GKM offsets b_k = 4(k-1).
(1) refined Theorem Z at the five singular classes, every Q-piece, p <= P, with these fixed offsets;
(2) the first concentration failures of the primary classes with these offsets.
Input: results/levi_P{P}.pkl (levi_t.py).  Usage: qstar_check.py [P=30]
"""
import conc_levi as cl

D = cl.Data(cl.load())
ch = (1, 0, -1)
b = {k: 4 * (k - 1) for k in D.C}
sc = cl.conditions(D, cl.SINGULAR, ch)
bad = [(cd["lab"], cd["p2"], cl.check(cd, b, "chi")) for cd in sc if cl.check(cd, b, "chi")]
print(f"(1) refined Theorem Z, Q* = n_h - N2, b_k = 4(k-1): {len(sc)} singular conditions, failures: {bad or 'none'}")
alt = {k: -4 * (k - 1) for k in D.C}
print("    control b_k = -4(k-1):", sum(1 for cd in sc if cl.check(cd, alt, "chi")), "failures")
conds = cl.conditions(D, cl.PRIMARY, ch)
fails = [(cd["p2"], cd["lab"], cl.check(cd, b, "rank")) for cd in conds if cl.check(cd, b, "rank")]
print(f"(2) concentration with b_k = 4(k-1): {len(fails)} of {len(conds)} primary conditions fail; first five:")
for f in sorted(fails)[:5]:
    print("   ", f)
line = []
for lab, *_ in cl.PRIMARY:
    sub = [cd for cd in conds if cd["lab"] == lab]
    if not sub:
        continue
    n, s = cl.search(sub, "rank")
    line.append(f"{lab}: survives {s}" if n else f"{lab}: p*={cl.pstar(sub, 'rank')[0]}")
print("(3) class-dependent offsets (any b, |D_k| <= R), Q*:", "; ".join(line))
print("(4) regge_diff's own deaths in isolation (A+- p=7, E+- p=9; universal offsets):")
for c in [(1, 0, -1), (0, 0, 1), (1, 0, 1), (0, 1, 1), (1, 2, 1)]:
    cc = cl.conditions(D, cl.PRIMARY, c)
    a = [cd for cd in cc if cd["lab"] in ("A+", "A-") and cd["p2"] <= 7]
    e = [cd for cd in cc if cd["lab"] in ("E+", "E-") and cd["p2"] <= 9]
    ae = a + e + [cd for cd in cc if cd["lab"] == "C" and cd["p2"] <= 8]
    am = [cd for cd in cc if cd["lab"] in ("A+", "A-", "C") and cd["p2"] <= 9]
    print(f"    {c}: A+- p<=7 {'lifted' if cl.search(a)[0] else 'dead'}; E+- p<=9 {'lifted' if cl.search(e)[0] else 'dead'}; "
          f"A+-(p<=7)+C(p<=8)+E+-(p<=9) {'lifted' if cl.search(ae)[0] else 'dead'}; A+-,C p<=9 {'ok' if cl.search(am)[0] else 'dead'}")
