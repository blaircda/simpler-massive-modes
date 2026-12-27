"""pole sum for all dominant classes with n<=NMAX, written to a scratch file (rectangles in (e2,nu2))"""
from excess import *
import json,time,sys
G=2*int(sys.argv[1])-2; out=sys.argv[2]; t=time.time(); A={}
steps=[int(x) for x in sys.argv[3].split(',')]        # doubled nu caps, increasing
lo=0
for nm in steps:
    for k,c in pole_terms(G-lo,nm).items():
        if k[0]+k[1]<=G:
            assert A.get(k,c)==c; A[k]=c
    print("nu2<=",nm,"e2<=",G-lo,len(A),"%.0fs"%(time.time()-t),flush=True); lo=nm+1
json.dump([[*k[:2],list(k[2]),c] for k,c in sorted(A.items())],open(out,'w')); print("min",min(A.values()))
