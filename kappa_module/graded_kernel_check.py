"""phi(X_n - window lift) = 0 ?  Together with phi(window lift) = r_n (checked in bbms_lift/ for n<=24) this gives phi(X_n) = r_n beyond the data of graded_lift_check.py.
Usage: bin/sage-run kappa_module/graded_kernel_check.py diff.json"""
import sys,os,json
from collections import defaultdict
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','bbms_lift'))
from graded import phi
for n,d in json.load(open(sys.argv[1])).items():
    o=defaultdict(int)
    for L,D,c in d:
        for k,m in phi(tuple(L),D).items(): o[k]+=c*m
    print(f"n={n}: terms in the difference {len(d)}, in the kernel of phi: {not any(o.values())}",flush=True)
