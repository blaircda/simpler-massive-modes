"""Spin(8) dominant-weight arithmetic used by refined_poles.py (same routines as in pole_sum_target.py)."""
import itertools, functools
from collections import defaultdict
V=[tuple(2*s if i==a else 0 for i in range(4)) for a in range(4) for s in (1,-1)]
SP=list(itertools.product((1,-1),repeat=4)); S8=[w for w in SP if w.count(-1)%2==0]; C8=[w for w in SP if w.count(-1)%2==1]
def dom(w):
    a=sorted((abs(x) for x in w),reverse=True); sg=1
    for x in w:
        if x<0: sg=-sg
    if 0 in w: sg=1
    a[3]*=sg; return tuple(a)
def isdom(w): return w[0]>=w[1]>=w[2]>=abs(w[3])
def ext(ws):
    out={}
    for i in range(1,9):
        d=defaultdict(int)
        for c in itertools.combinations(ws,i): d[tuple(map(sum,zip(*c)))]+=1
        out[i]=dict(d)
    return out
E={'v':ext(V),'s':ext(S8),'c':ext(C8)}
# store F[d] = {dominant weight: mult}; product with a W-invariant small character
RAD={}
def candidates(f,chi):
    c=set()
    for w in f:
        for m in chi:
            c.add(dom(tuple(a+b for a,b in zip(w,m))))
    return c
def orbit(w):
    out=set()
    for p in set(itertools.permutations(w)):
        for s in itertools.product((1,-1),repeat=4):
            if s.count(-1)%2==0: out.add(tuple(a*b for a,b in zip(p,s)))
    return out
orb=functools.lru_cache(None)(orbit)
def mul(f,chi):
    if not f: return {}
    out={}
    # dominant targets: from dominant w' = w+m for w in orbit; use candidates via full dominant reps
    T=set()
    for w in f:
        for m in chi: T.add(dom(tuple(a+b for a,b in zip(w,m))))
    for t in T:
        s=0
        for m,c in chi.items(): s+=c*f.get(dom(tuple(a-b for a,b in zip(t,m))),0)
        if s: out[t]=s
    return out
def add(a,b,c=1):
    for k,v in b.items():
        a[k]=a.get(k,0)+c*v
        if a[k]==0: del a[k]
rho=(6,4,2,0)
W=[]
for p in itertools.permutations(range(4)):
    inv=sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))
    for s in itertools.product((1,-1),repeat=4):
        if s.count(-1)%2==0: W.append((p,s,(-1)**inv))
SH=[(tuple(s[i]*rho[p[i]]-rho[i] for i in range(4)),sg) for p,s,sg in W]
def irreps(f):
    """irrep mult = sum_w sgn(w) weightmult(lam + rho - w rho)"""
    out={}
    for l in f:
        s=sum(sg*f.get(dom(tuple(l[i]-sh[i] for i in range(4))),0) for sh,sg in SH)
        if s: out[l]=s
    return out
