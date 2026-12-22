"""PROOF_ONEREL.md, theorem on the full kappa-module (kernel mod p in the slice module, kappa_module.block), one nu-degree.
Usage: onerel_module.py seconds l1 l2 l3 m [...]   doubled; Lambda=(l1,l2,l3,m+1,m), nu=l1+l2+l3+1.  Levels from one below the first non-zero one to two past the last; formula: onerel_formula.hw"""
import sys,time
TB=float(sys.argv[1]); a=list(map(int,sys.argv[2:])); sys.argv=['x']
import kappa_module as km
from onerel_formula import hw
t0=time.time(); n=bad=0
for i in range(0,len(a),4):
    l1,l2,l3,m=a[i:i+4]; f=hw((l1,l2,l3,m+2,-m)); nu2=l1+l2+l3+2; p=(nu2-l1)//2; row=[]; skip=[]; last=0
    assert (nu2-l1)%2==0 and min(f.values())>0
    for e in range(min(f)-1,max(f)+3):
        D2=2*e-l1
        if time.time()-t0+3*last>TB: skip.append(e+1); continue
        t1=time.time(); row.append((e+1,km.block(((l2,l3,m+2,m),l1,D2,p,777))[3] if D2>=0 else 0,f.get(e,0))); last=time.time()-t1
    ok=all(x[1]==x[2] for x in row); n+=1; bad+=not ok
    print("Lambda",(l1/2,l2/2,l3/2,m/2+1,m/2),"nu",nu2/2,"(n, module, formula)",row,"equal",ok,"skipped n",skip,f"{time.time()-t0:.0f}s",flush=True)
print("irreps",n,"wrong",bad)
