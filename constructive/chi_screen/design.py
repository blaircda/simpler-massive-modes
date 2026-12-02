"""
Design-stage scan (reads target data, HARD-CAPPED at q-degree 4, i.e. n <= 5; written before the
pre-registration in STATUS.md).  Computes chi of every combination of variants.content options to
degree 4 and reports the first deviating level n <= 5 (or 'ok').
"""
import os
import sys
from itertools import product

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from chi_engine import chi  # noqa: E402
from variants import content  # noqa: E402
from verify_chi import describe, level_report, load_R9  # noqa: E402

CAP = 4
R9 = load_R9(CAP + 1)
for X, TH, K, TW in product(["T", "P"], ["S", "16", "16A", "Q", "16Q"], ["none", "c", "s"], ["none", "C1"]):
    so10 = chi(content(X, TH, K, TW, CAP), CAP)
    first = "ok n<=5"
    for d in range(CAP + 1):
        neg, df = level_report(so10.get(d, {}), R9[d + 1])
        if neg or df:
            first = f"n={d+1}: {describe(neg, df)[:150]}"
            break
    print(f"X={X} TH={TH:4s} kappa={K:4s} twist={TW:4s} : {first}", flush=True)
