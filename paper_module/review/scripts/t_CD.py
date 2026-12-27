"""Theorems C and D as displayed (eqs. thmC, thmD), coded by the referee, against the referee's pole sum (file from t_poles16.py), all n<=NMAX."""
import json,sys,itertools
from functools import lru_cache
A={(tuple(L),nu,(e+nu)//2+1):c for e,nu,L,c in json.load(open(sys.argv[1]))}; NM=int(sys.argv[2]); Q=NM-1
def mul(a,b):
    o=[0]*(Q+1)
    for i,x in enumerate(a):
        if x:
            for j in range(Q+1-i): o[i+j]+=x*b[j]
    return o
one=[1]+[0]*Q
def sh(a,e): return ([0]*e+a)[:Q+1]
@lru_cache(None)
def poch(m):
    r=one
    for i in range(1,m+1): r=[x-(r[k-i] if k>=i else 0) for k,x in enumerate(r)]
    return r
@lru_cache(None)
def ip(m):
    r=list(one)
    for i in range(1,m+1):
        for k in range(i,Q+1): r[k]+=r[k-i]
    return r
def qmult(n,parts):
    r=poch(n)
    for p in parts: r=mul(r,ip(p))
    return r
@lru_cache(None)
def fmu(mu):                      # q-hook formula  q^{n(mu)} [n]!/prod[h]   (independent of the tableau enumeration)
    mu=[x for x in mu if x]; n=sum(mu); r=sh(poch(n),sum(i*x for i,x in enumerate(mu)))
    cj=[sum(1 for x in mu if x>j) for j in range(mu[0])] if mu else []
    for i,x in enumerate(mu):
        for j in range(x):
            h=x-j-1+cj[j]-i-1+1; r=list(r)
            for k in range(h,Q+1): r[k]+=r[k-h]
    return r
def conj(m): return tuple(sum(1 for x in m if x>j) for j in range(max(m))) if m and max(m) else ()
def core(l,m2):
    """yield (b,r,q^{r+b}[r,b]f^a f^b) for doubled l, doubled m"""
    for b in range(m2,l[2]+1,2):
        al=[(x-b)//2 for x in l]; a=sum(al); r=a+b
        yield b,r,sh(mul(mul(qmult(r,(a,b)),fmu(tuple(al))),fmu(conj(((b+m2)//2,(b-m2)//2)))),r+b)
def words(v):                      # words in nabla_A, chi^A of (doubled) weight v: direct product formula (majwords)
    tot=[0]*(Q+1); S=sum(v)
    for B in range(S//3+1):
        if (S-3*B)%2: continue
        for b in itertools.product(range(B+1),repeat=5):
            if sum(b)!=B: continue
            m=[v[i]-B+2*b[i] for i in range(5)]
            if min(m)<0 or any(x%2 for x in m): continue
            m=[x//2 for x in m]; e=sum(m)+2*B+sum(x*(x-1)//2 for x in b)
            if e<=Q: tot=[x+y for x,y in zip(tot,sh(qmult(sum(m)+B,m+list(b)),e))]
    return tot
words=lru_cache(None)(words); D=(8,6,4,2,0)
def Cser(l,m2):
    t=[0]*(Q+1)
    for b,r,s in core(l,m2): t=[x+y for x,y in zip(t,s)]
    return t
def Dser(l,m2):
    w=tuple(l)+(m2+2,-m2); t=[0]*(Q+1)
    for p in itertools.permutations(range(5)):
        sg=(-1)**sum(p[i]>p[j] for i in range(5) for j in range(i+1,5))
        for k,x in enumerate(words(tuple(w[i]+D[i]-D[p[i]] for i in range(5)))): t[k]+=sg*x
    for b,r,s in core(tuple(x-1 for x in l),m2+1):
        rel=[0]*(Q+1)
        for i in range(r+2):
            if 3+i<=Q: rel[3+i]+=1
        if 2*r+5<=Q: rel[2*r+5]-=1
        t=[x-y for x,y in zip(t,mul(s,rel))]
    return t
res={'C':[0,0,0],'D':[0,0,0]}
for par in (0,1):
    for l in itertools.product(range(par,2*NM,2),repeat=3):
        if not l[0]>=l[1]>=l[2] or sum(l)>2*Q: continue
        for m2 in range(par,l[2]+1,2):
            if sum(l)==0: continue
            s=Cser(l,m2); r=res['C']; r[0]+=1
            for n in range(1,NM+1): a=A.get((l+(m2,m2),sum(l),n),0); r[1]+=a!=0; r[2]+=a!=s[n-1]
        for m2 in range(-par,l[2]-1,2):
            if sum(l)+2>2*Q: continue
            s=Dser(l,m2); r=res['D']; r[0]+=1
            for n in range(1,NM+1): a=A.get((l+(m2+2,m2),sum(l)+2,n),0); r[1]+=a!=0; r[2]+=a!=s[n-1]
print({k:dict(irreps=v[0],nonzero=v[1],mismatches=v[2]) for k,v in res.items()},"n<=",NM)
