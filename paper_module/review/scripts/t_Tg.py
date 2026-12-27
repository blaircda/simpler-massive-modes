"""Proposition 7.6 (eq. Tg), own code from the displayed formula, against my pole sum: every irrep of the extremal sector nu=l1+l2+l3+l4-l5, all n<=NMAX.
usage: t_Tg.py A16.json nmax"""
import json,sys,itertools,time
from functools import lru_cache
A={(tuple(L),nu,(e+nu)//2+1):c for e,nu,L,c in json.load(open(sys.argv[1]))}; NM=int(sys.argv[2]); Q=NM-1; t0=time.time()
def mul(a,b):
    o=[0]*(Q+1)
    for i,x in enumerate(a):
        if x:
            for j in range(Q+1-i): o[i+j]+=x*b[j]
    return o
one=[1]+[0]*Q
sh=lambda a,e:([0]*e+list(a))[:Q+1]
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
@lru_cache(None)
def pre(ms,js,p):
    r=ip(p); e=0
    for m in ms: r=mul(r,ip(m)); e+=m*(m+1)//2
    for j in js: r=mul(r,ip(j)); e+=j
    return [(-1)**p*x for x in sh(r,e)]
@lru_cache(None)
def M(ns,bs):
    r=sum(ns)+sum(bs); e=r+sum(bs)+sum(b*(b-1)//2 for b in bs)
    if e>Q: return None
    x=poch(r)
    for a in ns+bs: x=mul(x,ip(a))
    return sh(x,e)
def comps(g,k):
    if k==1: yield (g,); return
    for i in range(g+1):
        for r in comps(g-i,k-1): yield (i,)+r
@lru_cache(None)
def T(v):                                        # doubled weight, g=(v4+v5)/2
    g=(v[3]+v[4])//2; o=[0]*(Q+1)
    if g<0: return o
    for c in comps(g,6):
        ms,js,p=c[:3],c[3:5],c[5]
        for bt in range(0,Q+g+2):                # b4+j4+b5+j5
            d=(v[3]-v[4])//2
            if (bt-d)%2: continue
            x4,x5=(bt-d)//2,(bt+d)//2
            bs=(x4-js[0],x5-js[1])
            if min(bs)<0: continue
            ns=[]
            for i in range(3):
                y=v[i]+g-bt-2*ms[i]
                if y%2 or y<0: ns=None; break
                ns.append(y//2)
            if ns is None: continue
            m=M(tuple(sorted(ns)),tuple(sorted(bs)))
            if m: o=[a+b for a,b in zip(o,mul(pre(ms,js,p),m))]
    return o
D=(8,6,4,2,0); PER=[(p,(-1)**sum(p[i]>p[j] for i in range(5) for j in range(i+1,5))) for p in itertools.permutations(range(5))]
st={}
for par in (0,1):
    for l in itertools.product(range(par,2*Q+1,2),repeat=4):
        if not l[0]>=l[1]>=l[2]>=l[3]: continue
        for m in range(-l[3],l[3]+1,2):
            nu=sum(l)-m
            if nu>2*Q or nu==0: continue
            w=l+(-m,); g=(l[3]-m)//2; s=[0]*(Q+1)
            for p,sg in PER:
                for k,x in enumerate(T(tuple(w[i]+D[i]-D[p[i]] for i in range(5)))): s[k]+=sg*x
            r=st.setdefault(g,[0,0,0]); r[0]+=1
            for n in range(1,NM+1): a=A.get((l+(m,),nu,n),0); r[1]+=a!=0; r[2]+=a!=s[n-1]
print("g: [irreps, non-zero entries, mismatches], n<=",NM,st,"%.0fs"%(time.time()-t0))
