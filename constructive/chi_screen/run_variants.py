"""
Builder for the pre-registered chi-screen variants V1..V8 (STATUS.md).  Reads no data; imports no
verification, target, uplift or baseline file.
Usage: run_variants.py DMAX OUTDIR [V5 ...]
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from chi_engine import chi, dump  # noqa: E402
from variants import content  # noqa: E402

VARIANTS = {          # frozen 2026-12-02 (STATUS.md pre-registration)
    "V1": ("T", "S", "none", "none"),
    "V2": ("P", "S", "none", "none"),
    "V3": ("P", "16A", "none", "none"),
    "V4": ("T", "16A", "none", "none"),
    "V5": ("T", "Q", "none", "none"),
    "V6": ("P", "Q", "none", "none"),
    "V7": ("T", "Q", "s", "none"),
    "V8": ("T", "Q", "none", "C1"),
}


def main():
    dmax, outdir = int(sys.argv[1]), sys.argv[2]
    names = sys.argv[3:] or list(VARIANTS)
    for v in names:
        t0 = time.time()
        X, TH, K, TW = VARIANTS[v]
        so10 = chi(content(X, TH, K, TW, dmax), dmax)
        dump(os.path.join(outdir, f"{v}_D{dmax}.json"), so10, dmax,
             {"builder": "chi_screen/run_variants.py", "variant": f"{v}: X={X} TH={TH} kappa={K} twist={TW}"})
        print(f"{v} X={X} TH={TH} kappa={K} twist={TW}: chi to degree {dmax} [{time.time()-t0:.1f}s]", flush=True)


if __name__ == "__main__":
    main()
