"""
Regenerate the Levi-refined Regge tables with ../torus_z1/levi_t.py (code import only; no stored output is read)
and write them to a path outside the repo (default: $QSF_SCRATCH or ./results, which is git-ignored only if
you add it; prefer the scratch path).  Usage: build_tables.py [P=30] [outdir]
"""
import os
import pickle
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "torus_z1"))
import levi_t  # noqa: E402

P = int(sys.argv[1]) if len(sys.argv) > 1 else 30
out = sys.argv[2] if len(sys.argv) > 2 else os.environ.get("QSF_SCRATCH", os.path.join(HERE, "results"))
TARGETS = [(1, 1, 1, 1), (1, 1, 1, -1), (0, 0, 0, 0), (2, 0, 0, 0), (3, 1, 1, 1), (3, 1, 1, -1),
           (5, 5, 1, 1), (5, 5, 1, -1), (7, 7, 7, 1), (7, 7, 7, -1)]
t0 = time.time()
tab = levi_t.build(P, TARGETS)
os.makedirs(out, exist_ok=True)
fn = os.path.join(out, f"levi_P{P}.pkl")
with open(fn, "wb") as fh:
    pickle.dump({"P": P, "targets": TARGETS, "C": tab}, fh)
print(f"wrote {fn} [{time.time() - t0:.0f}s]")
