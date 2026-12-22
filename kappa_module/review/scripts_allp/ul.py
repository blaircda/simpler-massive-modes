"""U(L) built from generators and relations, weight by weight, mod prime.  words in nabla_a (weight +-e_i, deg 2) and chi_s (even # minus, deg 3).
Compare weight multiplicities with the series 1/(1-Vy-S'y^3/2+Sy^5/2+Vy^3-y^4).  Own code."""
import sys, itertools, time
from collections import defaultdict
P=2147483629
E5=[tuple((2*s if i==j else 0) for j in range(5)) for i in range(5) for s in (1,-1)]
spin=list(itertools.product((1,-1),repeat=5)); Sp=[s for s in spin if s.count(-1)%2==0]; Sm=[s for s in spin if s.count(-1)%2==1]
def cl(v,s):
    """Clifford action of e_v (v=+-e_i) on |s>: raises/lowers s_i with sign"""
    i=[k for k in range(5) if v[k]][0]; up=v[i]>0
    if up and s[i]==1 or (not up and s[i]==-1): return None
    sg=(-1)**sum(1 for k in range(i) if s[k]==1); t=list(s); t[i]=-s[i]; return tuple(t),sg
neg=lambda v:tuple(-x for x in v)
def wsign(u,v):
    """top form of rev(u)^v, u,v subsets given by + entries"""
    a=[i for i in range(5) if u[i]==1]; b=[i for i in range(5) if v[i]==1]
    if set(a)&set(b) or len(a)+len(b)!=5: return 0
    l=a[::-1]+b; inv=sum(l[i]>l[j] for i in range(5) for j in range(i+1,5)); return (-1)**inv
def comm(x,y,odd=False):
    o=defaultdict(int)
    for a,u in x.items():
        for b,v in y.items():
            o[a+b]+=u*v; o[b+a]+=(1 if odd else -1)*u*v
    return {k:v for k,v in o.items() if v}
def g(a): return {(a,):1}
KAP=int(sys.argv[2]) if len(sys.argv)>2 else 5
Dirac=[]
for t in Sm:
    o=defaultdict(int)
    for v in E5:
        r=cl(neg(v),t)
        if r:
            for k,c in comm(g(('n',v)),g(('c',r[0]))).items(): o[k]+=c*r[1]
    Dirac.append((t,{k:c for k,c in o.items() if c}))
YM=[]
for c in E5:
    o=defaultdict(int)
    for v in E5:
        for k,x in comm(g(('n',v)),comm(g(('n',neg(v))),g(('n',c)))).items(): o[k]+=x
    for t in Sm:
        r=cl(c,t); d=neg(t); w=wsign(t,d)      # dual of t under beta is +-|-t>
        if r: o[(('c',r[0]),('c',d))]+=KAP*r[1]*w
    YM.append((c,{k:x for k,x in o.items() if x}))
# symmetry check of the chi chi part
for c,o in YM:
    for k,x in o.items():
        if k[0][0]=='c': assert o.get((k[1],k[0]))==x, "not symmetric"
GEN=[(('n',v),2,v) for v in E5]+[(('c',s),3,s) for s in Sp]
from functools import lru_cache
@lru_cache(None)
def words(d):
    if d==0: return {(0,)*5:[()]}
    o=defaultdict(list)
    for G,dg,w in GEN:
        if d>=dg:
            for w0,l in words(d-dg).items():
                w1=tuple(a+b for a,b in zip(w0,w)); o[w1].extend((G,)+x for x in l)
    return o
def rank(rows):
    piv={}
    for r in rows:
        r={k:v%P for k,v in r.items() if v%P}
        while r:
            c=min(r)
            if c not in piv:
                iv=pow(r[c],P-2,P); piv[c]={k:v*iv%P for k,v in r.items()}; break
            f=r[c]
            for k,v in piv[c].items():
                x=(r.get(k,0)-f*v)%P
                if x: r[k]=x
                else: r.pop(k,None)
    return len(piv)
def pred(N):
    U={0:{(0,)*5:1}}
    for n in range(1,N+1):
        o=defaultdict(int)
        for dg,W,c in ((2,E5,1),(3,Sp,1),(5,Sm,-1),(6,E5,-1),(8,[(0,)*5],1)):
            for w0,m in U.get(n-dg,{}).items():
                for w in W: o[tuple(a+b for a,b in zip(w0,w))]+=c*m
        U[n]={k:v for k,v in o.items() if v}
    return U
dom=lambda w: all(w[i]>=w[i+1] for i in range(4)) and w[3]>=-w[4]
def orb(w): return len({tuple(x*y for x,y in zip(p,s)) for p in set(itertools.permutations(w)) for s in itertools.product((1,-1),repeat=5) if s.count(-1)%2==0})
N=int(sys.argv[1]); U=pred(N); T=time.time()
print("series dims",[sum(U[n].values()) for n in range(N+1)])
for d in range(5,N+1):
    tot=0; bad=0; nrel=nrk=0
    Wd=words(d)
    for w in [x for x in Wd if dom(x)]:
        ix={x:i for i,x in enumerate(Wd[w])}; rows=[]
        for dg,R in ((5,Dirac),(6,YM)):
            if d<dg: continue
            for wr,rel in R:
                for dl in range(d-dg+1):
                    for w1,L in words(dl).items():
                        w2=tuple(a-b-c for a,b,c in zip(w,wr,w1))
                        for rr in words(d-dg-dl).get(w2,[]):
                            for ll in L: rows.append({ix[ll+k+rr]:c for k,c in rel.items()})
        rk=rank(rows); m=len(ix)-rk; tot+=m*orb(w); nrel+=len(rows)*orb(w); nrk+=rk*orb(w); bad+=(m!=U[d].get(w,0))
    print(f"degree {d/2}: dim from generators and relations {tot}, relations {nrel} rank {nrk}, dominant weights wrong {bad}  {time.time()-T:.0f}s",flush=True)
