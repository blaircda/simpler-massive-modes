"""A_n from its DEFINITION (S_k pole terms, chiralities scs, Regge induction), signed classes. Independent of kappa_module.py; reads no data.
Usage: pole_sum_target.py NMAX out.json"""
import itertools, json, sys
from collections import defaultdict
NMAX=int(sys.argv[1])
V=[tuple(2*s if i==a else 0 for i in range(4)) for a in range(4) for s in (1,-1)]
SP=list(itertools.product((1,-1),repeat=4)); S8=[w for w in SP if w.count(-1)%2==0]; C8=[w for w in SP if w.count(-1)%2==1]
G=2*NMAX            # doubled grade cap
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
import functools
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
def boson(F,a,g):
    for d in range(a,g+1):
        for i,chi in E['v'].items():
            if a*i>d: break
            add(F[d],mul(F[d-a*i],chi),1 if i%2 else -1)
def ferm(F,a,kind,g):
    for d in range(g,a-1,-1):
        for i,chi in E[kind].items():
            if a*i>d: break
            add(F[d],mul(F[d-a*i],chi))
def Sk(k,g):
    F=[{} for _ in range(g+1)]; F[0]={(0,0,0,0):1}
    for j in range(1,g//2+1):
        if j!=k: boson(F,2*j,g)
    m=1
    while 2*m<k: ferm(F,k-2*m,'c',g); m+=1
    a=k+2
    while a<=g: ferm(F,a,'s',g); a+=2
    for d in range(g,2*k-1,-1): add(F[d],F[d-2*k],-1)
    for d in range(g,2*(k-1)-1,-1): add(F[d],F[d-2*(k-1)],-1)
    for d in range(2,g+1): add(F[d],F[d-2])
    if k%2==0:
        gs={w:1 for w in V+S8}; F=[mul(f,gs) for f in F]
    return F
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
S={}
for k in range(2,2*NMAX):
    e=k//2+1; g=2*NMAX-2*e          # N>=0
    if g<0: break
    F=Sk(k,g); S[k]={d+2*e:irreps(f) for d,f in enumerate(F)}
A={}
An={}
for n in range(1,NMAX+1):
    new={}
    for (N,l),v in A.items(): new[(N+2,l)]=v
    if True: new[(0,(0,0,0,0))]=new.get((0,(0,0,0,0)),0)+1
    for k,ser in S.items():
        for D,cl in ser.items():
            r=2*n-D
            if r<0 or r%k: continue
            N2=r//k
            for l,v in cl.items():
                if l[0]<=N2 and (N2-l[0])%2==0: new[(N2,l)]=new.get((N2,l),0)+(-1)**k*v
    A={k:v for k,v in new.items() if v}; An[n]=A
    print(n,len(A),min(A.values()),"singlet",A.get((0,(0,0,0,0)),0),"spinor",A.get((1,(1,1,1,1)),0),A.get((1,(1,1,1,-1)),0),flush=True)
json.dump({n:[[N,list(l),v] for (N,l),v in a.items()] for n,a in An.items()},open(sys.argv[2],'w'))
