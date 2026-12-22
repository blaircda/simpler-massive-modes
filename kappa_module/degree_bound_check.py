"""Test of the degree bound used in SYM.md sec. 2 ("nothing appears after n=25 for nu<=6").
Term k of the refined pole formula, at fixed lam and fixed total p = p'+k-1, is claimed to be (polynomial)/(q;q)_p with
  deg <= dl(k,p') = 8 sum_{1<=m<k/2}(k/2-m) + max_u [U(u) + k(p'-2u)] - k(k-1)/2     (before the common shift (k-1)(N+1)+floor(k/2)),
U(u) = largest sum of u distinct numbers in {2..k}.  So (q;q)_p * term must vanish beyond dl + p(p+1)/2.
Reports the largest exponent seen minus the bound (must be <= 0).  Reads no data.   Usage: degree_bound_check.py k PMAX DMAX"""
import sys
k,PM,DM=map(int,sys.argv[1:4]); sys.argv=['x','6','20']
import sym_match as sm
from collections import defaultdict
from pole_sum_core import irreps
def bound(k,pp):
    b=sum(8*(k/2-m) for m in range(1,k) if m<k/2)-k*(k-1)/2; best=-10**9
    for u in range(0,min(pp//2,k-1)+1): best=max(best,sum(sorted(range(2,k+1),reverse=True)[:u])+k*(pp-2*u))
    return b+best
T=sm.term(k,2*DM,PM-k+1); ser=defaultdict(dict)
for d,f in enumerate(T):
    for pp,h in f.items():
        for l,v in irreps(h).items():
            if v: ser[(pp,l)][d]=v
tested=bad=skip=0; gap=None
for (pp,l),a in sorted(ser.items()):
    p=pp+k-1; top=bound(k,pp)+p*(p+1)/2
    if top+3>DM: skip+=1; continue                       # window beyond the bound too short to test
    for i in range(1,p+1): a={d:a.get(d,0)-a.get(d-2*i,0) for d in range(0,2*DM+1)}
    last=max((d for d,v in a.items() if v),default=None); tested+=1
    if last is None: continue
    g=last/2-top; bad+=g>0; gap=g if gap is None else max(gap,g)
print(f"k={k} p<={PM} D<={DM}: series tested {tested}, too long to test {skip}, above the bound {bad}, largest (exponent - bound) {gap}")
