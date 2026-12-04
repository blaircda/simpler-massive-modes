"""
Audit hygiene check (2026-12-04): the one Bott-rule exception of pole_sum/complex/results/regge_complex_n46.txt,
class (doubled) c = (85, 1, 1, -1), i.e. lambda = (85/2; 1/2, 1/2, -1/2), at 2j = 1.

AUDIT_0312.md claims it is a table-truncation artefact: the only non-empty exact grade is p2 = 91, where the
complex is (hatS1, hatS2, hatS3) = (0, 1, 1) with chi = 0, so regge_complex.py's classifier records 'exact'
(all chi = 0) while the Bott rule predicts degree 1 (a regular weight, hence H_j not identically 0).

This script re-evaluates R(c, j) grade by grade with the functions of regge_complex.py, imported unmodified
(its main() is not run), on the same table data/large/sk_tables/S46_full.json.gz.  regge_complex.py scans
p2 <= 2*NMAX; here the scan runs on until the exactness guards of hatS / hatS1 (None = an S_k entry beyond the
exact table would be needed) stop it.  Per non-empty grade: the complex {degree: rank}, chi, the admissible
single degrees (conc_degrees).  Also run for (87, 1, 1, -1), the one mismatch left when every pair uses all
table-exact grades (bott_extended_range.py).
Output: results/bott_exception.txt
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.argv = [sys.argv[0]]
sys.path.insert(0, os.path.join(ROOT, "pole_sum", "complex"))
import regge_complex as rc   # noqa: E402  (loads the S46 table at import)

lines = [f"table nmax = {rc.NMAX} (S_k exact at doubled grades <= {2 * rc.NMAX}); KS = {rc.KS[0]}..{rc.KS[-1]}"]


def report(c, j2):
    lines.append(f"class (doubled) {c}, 2j = {j2}; Bott prediction: {rc.bott_rule(c, j2)}")
    nonempty, stop = [], None
    for p2 in range(c[0] % 2, 10 ** 6, 2):
        z = rc.hatS1(c, p2)
        if z is None:
            stop = (p2, "hatS1 needs S_k beyond the table")
            break
        cc = {0: z} if z else {}
        why = None
        for k in rc.KS:
            P2 = p2 - (k - 1) * j2
            if P2 < 0:
                break
            v = rc.hatS(k, c, P2)
            if v is None:
                why = f"hatS({k}, c, {P2}) needs S_k beyond the table"
                break
            if v:
                cc[k - 1] = v
        if why:
            stop = (p2, why)
            break
        if cc:
            chi = sum((-1) ** d * v for d, v in cc.items())
            nonempty.append((p2, dict(sorted(cc.items())), chi, rc.conc_degrees(cc)))
    for p2, cc, chi, a in nonempty:
        lines.append(f"  p2 = {p2}{'' if p2 <= 2 * rc.NMAX else ' (> 2*NMAX, not scanned by regge_complex.py)'}: "
                     f"complex {cc}, chi = {chi}, admissible single degrees {a}")
    lines.append(f"  scan stops at p2 = {stop[0]}: {stop[1]}")
    for label, rng in (("p2 <= 2*NMAX", [x for x in nonempty if x[0] <= 2 * rc.NMAX]), ("all exact grades", nonempty)):
        allchi0 = all(chi == 0 for _, _, chi, _ in rng)
        common = None
        for *_, a in rng:
            common = set(a) if common is None else common & set(a)
        lines.append(f"  {label}: grades {[x[0] for x in rng]}, all chi = 0: {allchi0} -> classified "
                     f"{'exact' if allchi0 else ('degree ' + str(min(common)) if common else 'varies')}")


report((85, 1, 1, -1), 1)   # recorded: mismatch ((85, 1, 1, -1), 1, 'exact', 1)
report((87, 1, 1, -1), 1)
out = "\n".join(lines) + "\n"
print(out, end="")
open(os.path.join(HERE, "results", "bott_exception.txt"), "w").write(out)
