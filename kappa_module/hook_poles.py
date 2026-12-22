"""PROOF_HOOK.md: closed formula against the refined pole sum, every Lam=(l1,l2,l3,m,m) with nu=l1+l2+l3<=NU2/2 whose formula fits below n=NMAX.
Usage: hook_poles.py NU2 NMAX [controls]
controls: the same comparison with one ingredient of the formula changed; each change must give mismatches."""
import sys
from collections import defaultdict
NU2,NM=int(sys.argv[1]),int(sys.argv[2]); CTL=len(sys.argv)>3; sys.argv=['x',str(NU2),str(NM)]
import sym_match as sm
from hook_formula import hook,family
A=defaultdict(dict)
for (nu2,L,m),v in sm.pole_side().items(): A[(nu2,L)][m]=v
def compare(nu2,**kw):
    t=w=skip=mx=0; bad=[]
    for L in family(nu2):
        if max(hook(L))>NM-1: skip+=1; continue
        f=hook(L,**kw); t+=1; mx=max(mx,max(f)+1)
        if A.get((nu2,L),{})!=f: w+=1; bad.append((L,f,A.get((nu2,L))))
    return t,w,skip,mx,bad
if CTL:
    for name,kw in (("unchanged",{}),("chi weight 1",{'chi':1}),("chi weight 3",{'chi':3}),("beta not transposed",{'transpose':False}),("ordinary binomial",{'qshuffle':False}),("smallest b only",{'all_b':False})):
        r=[compare(n,**kw) for n in range(1,NU2+1)]; print(f"{name}: wrong {sum(x[1] for x in r)} of {sum(x[0] for x in r)}",flush=True)
else:
    for nu2 in range(1,NU2+1):
        t,w,skip,mx,bad=compare(nu2)
        print(f"nu={nu2/2:g}: irreps {t} (with fermion pairs b>=2: {sum(1 for L in family(nu2) if L[2]>=2)}), wrong {w}, cap too low {skip}, largest n {mx}",str(bad[:1])[:200] if bad else "",flush=True)
