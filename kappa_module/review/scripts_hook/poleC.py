"""refined pole sum (author's sym_match.pole_side, used as is) against own formula; also: no other nonzero entry with <Lam,(1,1,1,0,0)>=nu, i.e. of the form (l1,l2,l3,m,m5). usage poleC.py NU2 NMAX"""
import sys
from collections import defaultdict
NU2,NM=int(sys.argv[1]),int(sys.argv[2]); sys.argv=['x',str(NU2),str(NM)]
import sym_match as sm, time
from myform import thmC
t0=time.time(); A=defaultdict(dict)
for (nu2,L,m),v in sm.pole_side().items(): A[(nu2,L)][m]=v
tot=bad=other=0
for nu2 in range(0,NU2+1):
    c=w=0; mx=0
    for l1 in range(nu2+1):
        for l2 in range(min(l1,nu2-l1)+1):
            l3=nu2-l1-l2
            if l3>l2 or (l1-l2)%2 or (l1-l3)%2: continue
            for m in range(l3%2,l3+1,2):
                f=thmC(l1,l2,l3,m)
                if max(f)+1>NM: print("cap",(l1,l2,l3,m)); continue
                c+=1; mx=max(mx,max(f)+1); w+=A.get((nu2,(l1,l2,l3,m,m)),{})!=f
    o=[(L,v) for (n2,L),v in A.items() if n2==nu2 and L[0]+L[1]+L[2]==nu2 and L[3]!=L[4]]
    above=[L for (n2,L) in A if n2==nu2 and L[0]+L[1]+L[2]+L[3]-L[4]>nu2]
    tot+=c; bad+=w; other+=len(o)
    print(f"nu={nu2/2:g}: irreps {c}, wrong {w}, largest n {mx}; other entries with l1+l2+l3=nu: {len(o)}; entries violating nu>=<Lam,xi>: {len(above)}",flush=True)
print("total",tot,"wrong",bad,f"{time.time()-t0:.0f}s")
