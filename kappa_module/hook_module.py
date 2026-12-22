"""PROOF_HOOK.md: full module H (kappa_module.block, mod p) against the closed formula, Lam=(l1,l2,l3,m,m), nu=l1+l2+l3, p=l2+l3 variables, every level up to two past the last non-zero one.
Usage: hook_module.py seconds l1 l2 l3 m [l1 l2 l3 m ...]   (doubled weights)"""
import sys,time
import kappa_module as km
from hook_formula import hook
TB=float(sys.argv[1]); a=list(map(int,sys.argv[2:])); t0=time.time()
for i in range(0,len(a),4):
    l1,l2,l3,m=a[i:i+4]; f=hook((l1,l2,l3,m,m)); p=(l2+l3)//2; row=[]; skip=[]; assert (l2+l3)%2==0
    for e in range(min(f)-1,max(f)+3):
        D2=2*e-l1
        if D2<0: continue
        if time.time()-t0>TB: skip.append(e+1); continue
        row.append((e+1,km.block(((l2,l3,m,m),l1,D2,p,777))[3],f.get(e,0)))
    print(f"Lam=({l1/2:g},{l2/2:g},{l3/2:g},{m/2:g},{m/2:g}) nu={(l1+l2+l3)/2:g}: (n,module,formula) {row} equal {all(x[1]==x[2] for x in row)} levels skipped for time {skip}  {time.time()-t0:.0f}s",flush=True)
