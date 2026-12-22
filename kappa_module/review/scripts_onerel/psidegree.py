"""referee: sec. 2 parenthesis: with the filtration by the number of odd fields only, the allowed space at weight h (all Q-terms lowering that number, plus Diff_+) against T1"""
from reduced import *
for w in ((1,1,1,1,1),(1,1,1,3,-1),(2,2,0,2,0)):
    F=T1(w); r=[]
    for lev in range(1,max(F)+2):
        bas=monomials(RED,w,sum(w),lev); rr=defaultdict(dict)
        if not bas: continue
        for D_ in RPAR:
            for j in range(lev):
                f=rvar(D_,j,0)
                for m in bas:
                    for k,v in derive({m:1},f,True).items(): rr[(D_,j,k)][m]=v
        for j in range(1,lev):
            for m in bas:
                for k,v in derive({m:1},diff(j),False).items(): rr[('L',j,k)][m]=v
        r.append((lev,len(nullspace(list(rr.values()),bas)),F.get(lev,0)))
    print(tuple(x/2 for x in w),"(level, allowed by psi-degree filtration, T1)",r)
