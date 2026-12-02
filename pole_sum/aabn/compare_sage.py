"""
Pre-registered comparison (STATUS.md): AABN objects O1..O5 vs our V1 = G = sum A_n q^n, V2 = (1-q) G.
Test  O_h == sign * [q^(h+s)] (F * tau^eps V)  for every h in 0..5 with 1 <= h+s <= 5.
Kill if no combination agrees at both h = 2 and h = 3; survive if one agrees at every testable h.
Diagnostic: ratio series O(q) / (tau^eps V(q)) (q-shifted), first terms.
Run: ../../bin/sage-run compare_sage.py   (reads results_A.json, results_aabn.json; writes results_compare.txt)
"""
import itertools
import json
import os
import sys

from sage.all import WeylCharacterRing, QQ

HERE = os.path.dirname(os.path.abspath(sys.argv[0]))
R = WeylCharacterRing("D5", style="coroots")
HM = 5
log = open(os.path.join(HERE, "results_compare.txt"), "w")


def say(s=""):
    print(s)
    log.write(s + "\n")


def ch(d):
    out = R(0)
    for k, v in d.items():
        if k == "NOT_DIVISIBLE":
            raise SystemExit("non-divisible object")
        out += v * R(R.space()([QQ(int(x)) / 2 for x in k.split(",")]))
    return out


def tau(c):
    out = R(0)
    for w, m in c.monomial_coefficients().items():
        v = list(w.to_vector())
        v[4] = -v[4]
        out += m * R(R.space()(v))
    return out


A = json.load(open(os.path.join(HERE, "results_A.json")))
O = json.load(open(os.path.join(HERE, "results_aabn.json")))
G = {n: (ch(A[str(n)]) if 1 <= n <= HM else R(0)) for n in range(0, HM + 1)}
V = {"V1": G, "V2": {n: G[n] - (G[n - 1] if n >= 1 else R(0)) for n in range(HM + 1)}}
OBJ = {k: {h: ch(O[k][str(h)]) for h in range(HM + 1)} for k in ("O1", "O2", "O3", "O4", "O5")}

one = R(0, 0, 0, 0, 0)
S16, S16b, V10 = R(0, 0, 0, 0, 1), R(0, 0, 0, 1, 0), R(1, 0, 0, 0, 0)
delta = S16 - S16b
# F as {q-power: character}; (1-q)^-1 truncated
FACT = {"1": {0: one}, "(1-q)": {0: one, 1: -one}, "(1-q)^-1": {i: one for i in range(HM + 1)},
        "delta": {0: delta}, "(1-q)delta": {0: delta, 1: -delta},
        "1-10+16": {0: one - V10 + S16}, "1-10+16bar": {0: one - V10 + S16b}}


def coeff(F, X, m):
    return sum((F[i] * X[m - i] for i in F if 0 <= m - i <= HM), R(0))


say("Objects (dims):")
for k, seq in OBJ.items():
    say(f"  {k}: " + ", ".join(str(seq[h].degree()) + f"[{len(seq[h].monomial_coefficients())}]" for h in range(HM + 1)))
for k, seq in V.items():
    say(f"  {k}: " + ", ".join(str(seq[n].degree()) for n in range(HM + 1)))

best = []
survivors, h23 = [], []
for on, vn, eps, sg, s, fn in itertools.product(OBJ, V, (0, 1), (1, -1), range(-2, 3), FACT):
    X = {n: (tau(V[vn][n]) if eps else V[vn][n]) for n in range(HM + 1)}
    tested, agree = [], []
    for h in range(HM + 1):
        m = h + s
        if not (1 <= m <= HM):
            continue
        tested.append(h)
        if OBJ[on][h] == sg * coeff(FACT[fn], X, m):
            agree.append(h)
    tag = (on, vn, "tau" if eps else "id", "+" if sg > 0 else "-", s, fn)
    if 2 in agree and 3 in agree:
        h23.append((tag, tested, agree))
    if tested and agree == tested:
        survivors.append((tag, tested))
    best.append((len(agree), tag, tested, agree))

ncomb = len(best)
say(f"\n{ncomb} combinations tested.")
say(f"agree at h=2 and h=3: {len(h23)}")
for t in h23:
    say(f"  {t}")
say(f"agree at every testable h: {len(survivors)}")
for t in survivors:
    say(f"  {t}")
anyh = [b for b in best if any(h >= 1 for h in b[3])]
say(f"combinations agreeing at ANY level h >= 1: {len(anyh)}")
for b in anyh[:20]:
    say(f"  agree {b[3]} of tested {b[2]}: {b[1]}")
best.sort(key=lambda x: -x[0])
say("\nlargest agreement sets (top 12):")
for b in best[:12]:
    say(f"  {b[0]} agree {b[3]} of tested {b[2]}: {b[1]}")
say("\nVERDICT: " + ("SURVIVE" if survivors and any(2 in t[1] and 3 in t[1] for t in survivors) else
                     ("KILL" if not h23 else "NO KILL, NO SURVIVOR")))

# ---- diagnostic ratio  K(q) = O(q) / (q^-1 G(q))  (G = q + 10 q^2 + ...), to available order
say("\nDiagnostic ratio K = O(q) / (G(q)/q), id chirality, first terms (not a criterion):")
Gs = {n - 1: G[n] for n in range(1, HM + 1)}       # Gs_0 = 1
for on, seq in OBJ.items():
    K = {}
    for m in range(HM):
        acc = seq[m] - sum((K[i] * Gs[m - i] for i in range(m)), R(0))
        K[m] = acc                                 # Gs_0 = 1
    say(f"  {on}: " + " | ".join(f"q^{m}: dim {K[m].degree()}, {len(K[m].monomial_coefficients())} classes"
                                 for m in range(HM)))
    say(f"      K_1 = {K[1]}")
log.close()
