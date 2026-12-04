"""
Audit hygiene check (2026-12-04) of the so10_uplift/uplift.py edits (integrality guard in canonical_uplift,
count_uplifts docstring): re-derive the canonical R^10_n from the stored R9_B4 of so10_uplift/data/R10.json
and compare with the stored canonical uplift; for n <= 11 also compare count_uplifts with the stored count and
check the cap semantics (capped result > cap whenever the true count exceeds cap).
Usage: bin/sage-run audit_followup/hygiene/check_canonical_uplift.py NMAX   (NMAX = 24 took ~3 min)
"""
import json, sys, os, time
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, 'so10_uplift'))
from uplift import canonical_uplift, count_uplifts
R10 = json.load(open(os.path.join(ROOT, 'so10_uplift', 'data', 'R10.json')))['levels']
nmax = int(sys.argv[1])
for n in range(1, nmax + 1):
    e = R10[str(n)]
    m = {tuple(x['ambient2']): x['mult'] for x in e['R9_B4']}
    t = time.time()
    sol, best = canonical_uplift(m)
    stored = {tuple(x['ambient2']): x['mult'] for x in e['canonical_R10_D5']}
    line = f"n={n}: canonical {'==' if sol == stored else '!='} stored ({len(sol)} classes, {time.time()-t:.1f}s)"
    if 'num_uplifts_mod_chirality' in e and n <= 11:
        full = count_uplifts(m)
        capped = count_uplifts(m, cap=max(1, full // 2))
        line += f"; count {full} vs stored {e['num_uplifts_mod_chirality']}; cap={max(1, full // 2)} -> {capped} ({'>cap ok' if capped > max(1, full//2) or full <= max(1, full//2) else 'BAD'})"
    print(line, flush=True)
