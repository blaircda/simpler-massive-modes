"""PROOF_HOOK.md: closed formula against the refined pole sum, every Lam=(l1,l2,l3,m,m) with nu=l1+l2+l3<=NU2/2 whose formula fits below n=NMAX. Usage: hook_poles.py NU2 NMAX [mirror]
mirror: control with (l1,l2,l3,m,-m)."""
import sys
from collections import defaultdict
NU2,NM=int(sys.argv[1]),int(sys.argv[2]); MIR=len(sys.argv)>3; sys.argv=['x',str(NU2),str(NM)]
import sym_match as sm
from hook_formula import hook,family
A=defaultdict(dict)
for (nu2,L,m),v in sm.pole_side().items(): A[(nu2,L)][m]=v
for nu2 in range(1,NU2+1):
    t=w=skip=mx=0; bad=[]
    for L in family(nu2):
        f=hook(L)
        if max(f)>NM-1: skip+=1; continue
        K=L[:4]+(-L[4],) if MIR else L
        if MIR and L[4]==0: continue
        t+=1; mx=max(mx,max(f)+1); ok=A.get((nu2,K),{})==f; w+=not ok
        if not ok: bad.append((K,f,A.get((nu2,K))))
    print(f"nu={nu2/2:g}: irreps {t} (with fermion pairs b>=2: {sum(1 for L in family(nu2) if L[2]>=2)}), wrong {w}, cap too low {skip}, largest n {mx}",str(bad[:1])[:200] if bad and not MIR else "",flush=True)
