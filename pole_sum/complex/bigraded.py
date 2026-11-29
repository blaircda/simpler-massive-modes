"""
NOTE.md sec. 5 item 2: bigraded (k, k') profile of the Cousin picture on the partial flag variety
Fl(1,2; V) = {line_z in plane in V}, V = modes >= 1.

Background (fpmatch.py): the bosonic part of b(m,k) is the fixed-point formula of Fl(1,2;V) at the ordered pair
(z-line = e_k, x-line = e_k'): z-tangent weights q^(j-k), j != k (P(V)), x-tangent weights q^(j-k'), j != k, k'
(P(V/line_z)); the Kostant factor (1-x/z) removes exactly the x-direction j = k.  The Weyl numerator of
PROOF_POS / NOTE sec. 4(b) writes the edge head as a sum over ORDERED pairs,
    Psi_l = sum_{(k,k') ordered, k+k'=m+1}  q^(ml) q^(k-1) a_{m,k},   a_{m,k'} = -a_{m,k}  (Lemma Z3),
i.e. the localization sum of Fl(1,2;V) with the line bundle of GL(2) weight (l+1, l).  Its Cousin degree is
    c(k,k') = (k-1) + (k'-1-[k<k'])     (flipped weights of Fl at the ordered pair),
and the sign of every ordered term is (-1)^c (checked below: 'sign' column), so the ordered terms
    O(k,k') = q^(ml) q^(k-1) |a_{m,k}|   (k<k', degree m-2),      O(k',k) = q^(ml) q^(k'-1) |a_{m,k}|  (degree m-1)
are the candidate Cousin terms of Fl(1,2;V).  Tests, per (2l, nu, doubled grade d):
  [sign] every ordered term has sign (-1)^c.
  [Fl0]  total degree c: cohomology can be concentrated in degree 0 (rank inequalities + Euler sign).
  [fib0] Leray for Fl -> P(V) (line_z): for every column a (z-line = e_a) the fibre complex (x-line b != a,
         fibre degree b-1-[a<b]) can have its cohomology only in fibre degree 0.
  [fibU] the same with ONE fibre degree f in {0,1} common to all non-zero columns (Bott-shifted fibre).
  [E1]   for such f, the E_1 page (|chi_a| in total degree a-1+f) can have its cohomology in one degree
         (rank inequalities for the higher differentials d_r, r >= 1, all of total degree +1).
  [Gr0]  for comparison, the Gr(2) blocks B_{m,k} = O(k,k') - O(k',k) at degree m-2 (profile.py's test).
Reads no data: the table is ../positivity_proof/vtable.py's (cache of residue.py, Lemma 7.0 closed form).
Usage: bigraded.py G cmax
"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "positivity_proof"))
import vtable

G = int(sys.argv[1]); cmax = int(sys.argv[2])
cdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "positivity_proof", "cache")
if not os.path.exists(os.path.join(cdir, f"vtab_G{G}_c{cmax}.pkl")):
    cdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cache")   # never write outside complex/
tab, D = vtable.build(G, cmax, cache_dir=cdir)
sh = lambda c, d: vtable.tshift(c, d, G)


def ordered_terms(l2, nu):
    """dict (a, b) -> (degree, signed series) for ordered pairs (z-line a, x-line b); doubled grades."""
    out = {}
    for (m, k, nn), c in tab.items():
        if nn != nu or m * l2 > G:
            continue
        kk = m + 1 - k
        out[(k, kk)] = (m - 2, sh(c, m * l2 + 2 * (k - 1)))          # q^(ml) q^(k-1) a_{m,k}
        out[(kk, k)] = (m - 1, -sh(c, m * l2 + 2 * (kk - 1)))       # q^(ml) q^(k'-1) a_{m,k'} = -...
    return out


def conc_degrees(c):
    """c: dict degree -> nonneg int.  Degrees m0 in which a complex with these terms can have ALL its
    cohomology (rank inequalities h_M >= 0 for M < m0, t_M >= 0 for M > m0, and (-1)^m0 chi >= 0)."""
    if not c or not any(c.values()):
        return "zero"
    lo, hi = min(c), max(c)
    chi = sum((-1) ** d * v for d, v in c.items())
    res = []
    for m0 in range(min(lo, 0), max(hi, 1) + 1):
        if (-1) ** m0 * chi < 0:
            continue
        if c.get(m0, 0) == 0 and chi != 0:
            continue                      # no term in degree m0: the complex must be exact
        ok, h = True, 0
        for M in range(lo, m0):
            h = c.get(M, 0) - h
            if h < 0:
                ok = False; break
        t = 0
        for M in range(hi, m0, -1):
            if not ok:
                break
            t = c.get(M, 0) - t
            if t < 0:
                ok = False
        if ok:
            res.append(m0)
    return res


def run():
    keys = ("sign", "Fl0", "fib0", "fibU", "E1", "Gr0")
    tot = {k: [0, 0] for k in keys}
    firsts = {k: [] for k in keys}
    for l2 in (1, 2, 3, 4):
        for nu in D:
            if nu[0] % 2 != l2 % 2:
                continue
            O = ordered_terms(l2, nu)
            if not O:
                continue
            row = {k: [] for k in keys}
            fpat = set()
            for d in range(G + 1):
                vals = {ab: (deg, int(ser[d])) for ab, (deg, ser) in O.items() if int(ser[d])}
                if not vals:
                    continue
                res = {}
                res["sign"] = all((-1) ** deg * v >= 0 for deg, v in vals.values())
                cF = {}
                for deg, v in vals.values():
                    cF[deg] = cF.get(deg, 0) + abs(v)
                a = conc_degrees(cF)
                res["Fl0"] = (a == "zero") or (0 in a)
                cols = {}
                for (aa, b), (deg, v) in vals.items():
                    fdeg = b - 1 - (1 if aa < b else 0)
                    cols.setdefault(aa, {})
                    cols[aa][fdeg] = cols[aa].get(fdeg, 0) + abs(v)
                adm = {aa: conc_degrees(cc) for aa, cc in cols.items()}
                res["fib0"] = all(x == "zero" or 0 in x for x in adm.values())
                # uniform fibre degree f (same for all non-zero columns), f in {0, 1}
                fU = [f for f in (0, 1) if all(x == "zero" or f in x for x in adm.values())]
                res["fibU"] = bool(fU)
                okE = False
                for f in fU:
                    e = {}
                    for aa, cc in cols.items():
                        chi = sum((-1) ** fd * v for fd, v in cc.items())
                        if chi:
                            e[aa - 1 + f] = e.get(aa - 1 + f, 0) + abs(chi)
                    ae = conc_degrees(e)
                    if ae == "zero" or ae:
                        okE = True
                        fpat.add((f, "zero" if ae == "zero" else min(ae)))
                res["E1"] = okE
                cG = {}
                for (aa, b), (deg, v) in vals.items():
                    m = aa + b - 1
                    cG[m - 2] = cG.get(m - 2, 0) + ((-1) ** (m - 2)) * v
                okG = all(v >= 0 for v in cG.values())
                aG = conc_degrees(cG) if okG else []
                res["Gr0"] = okG and (aG == "zero" or 0 in aG)
                for k in keys:
                    tot[k][0] += 1
                    row[k].append(res[k])
                    if not res[k]:
                        tot[k][1] += 1
                        if len(firsts[k]) < 8:
                            firsts[k].append((l2, nu, d))
            print(f"2l={l2} nu={nu} grades={len(row['sign'])} " +
                  " ".join(f"{k}_fail={row[k].count(False)}" for k in keys) +
                  f"  (fibre deg f, E1 conc. deg) seen: {sorted(fpat, key=str)}", flush=True)
    print("\nTOTAL (class, grade) pairs and failures:")
    for k, (n, f) in tot.items():
        print(f"  [{k}] {n} pairs, {f} fail; first failures (2l, nu doubled, doubled grade): {firsts[k]}")


if __name__ == "__main__":
    print(f"bigraded.py G={G} cmax={cmax}")
    run()
