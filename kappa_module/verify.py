"""Separate comparison step. verify.py target.json H1.json [H2.json ...]
 'all' files: H = A_n at every tested class.  'edge' files: against the stored tight series (pole_sum/data_run)."""
import json, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
T = json.load(open(sys.argv[1])); st = json.load(open(os.path.join(ROOT, "pole_sum/data_run/results/tight_n160.json")))
sg, sp = st["singlet"]["series"], st["spinor"]["series"]
for f in sys.argv[2:]:
    d = json.load(open(f)); print(f"{os.path.basename(f)}: mode {d['mode']}, prime {d['prime']}, c {d['c']}")
    for n, r in d["H"].items():
        H = {(N, tuple(l)): v for N, l, v in r}
        if d["mode"] == "all":
            A = {(N, tuple(l)): v for N, l, v in T[n]}
            bad = [(k, H.get(k, 0), A.get(k, 0)) for k in set(A) | set(H) if A.get(k, 0) != H.get(k, 0)]
            print(f"  n={n}: classes tested {d['classes_tested'][n]}, nonzero A {len(A)}, sum of mult {sum(A.values())}, MISMATCHES {len(bad)} {bad[:3]}")
        else:
            s, p, m = (H.get(k, 0) for k in [(0,(0,0,0,0)), (1,(1,1,1,1)), (1,(1,1,1,-1))])
            ok = s == int(sg[n]) and p+m == int(sp[n])
            print(f"  n={n}: singlet {s} (stored {sg[n]}), spinor {p}+{m}={p+m} (stored {sp[n]})  {'MATCH' if ok else 'DIFFER'}")
