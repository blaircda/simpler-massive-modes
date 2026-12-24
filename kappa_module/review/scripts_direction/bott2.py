"""H_{n,nu} = H^0(Q^8, V_{n,nu}): on x_1 != 0 the arcs mod kappa, Diff are a homogeneous bundle over the 8-dim quadric Q^8=SO(10)/P with fibre phi^N x (Z_8 Fock space).
At fixed (n,nu) the fibre is finite dimensional: excess E=n-1-nu = sum(level-1) over variables, p<=2E.  Euler characteristic chi by Bott, term by term.
Printed: A - chi  (= -H^1+..., the alternating sum of higher cohomology, if Conjecture K_nu holds).   Usage: bott.py r.json EMAX"""
import sys,json
from collections import defaultdict
from pole_sum_core import E as EX,mul,add,irreps
EM=int(sys.argv[2])*2              # doubled excess
F=[dict() for _ in range(EM+1)]; F[0]={0:{(0,0,0,0):1}}
def pmul(A,c): return {p:mul(f,c) for p,f in A.items()}
def padd(A,B,c,dp):
    for p,f in B.items(): add(A.setdefault(p+dp,{}),f,c)
j=2
while 2*(j-1)<=EM:                 # boson x_j, excess j-1
    s=2*(j-1)
    for d in range(s,EM+1):
        for i,chi in EX['v'].items():
            if s*i>d: break
            padd(F[d],pmul(F[d-s*i],chi),1 if i%2 else -1,i)
    j+=1
i0=1
while 2*i0-1<=EM:                  # fermion level i+1/2, excess i-1/2
    s=2*i0-1
    for d in range(EM,s-1,-1):
        for i,chi in EX['s'].items():
            if s*i>d: break
            padd(F[d],pmul(F[d-s*i],chi),1,i)
    i0+=1
Z=[{p:irreps(f) for p,f in A.items() if f} for A in F]
R=(8,6,4,2,0)
def bott(L):
    a=[x+r for x,r in zip(L,R)]; b=[abs(x) for x in a]
    if len(set(b))<5: return None
    s=(-1)**sum(b[i]<b[k] for i in range(5) for k in range(i+1,5)); o=sorted(b,reverse=True)
    if sum(x<0 for x in a)%2: o[4]=-o[4]
    return tuple(x-r for x,r in zip(o,R)),s
A=defaultdict(dict); nm=0
for n,N,l,p,v in json.load(open(sys.argv[1])):
    nm=max(nm,n)
    if l[0]<=N: A[(n,N+2*p)][(N,)+tuple(l)]=v

nex=0; bad_hi=0; signs={}; cnt=0; thr=0; cont=0
for e in range(0,EM+1):
    for nu in range(1,2*nm-1-e):
        n2=e+nu
        if n2%2: continue
        n=n2//2+1
        if n>nm: continue
        chi=defaultdict(int)
        for p,ir in Z[e].items():
            N=nu-2*p
            for l,v in ir.items():
                if (l[0]-N)%2: continue
                r=bott((N,)+l)
                if r: chi[r[0]]+=r[1]*v
        a=A.get((n,nu),{}); cnt+=1
        d=[a.get(L,0)-chi.get(L,0) for L in set(a)|set(chi)]
        cont+=sum(1 for L in set(a)|set(chi) if a.get(L,0) or chi.get(L,0))
        hi = nu>e-12
        if hi and any(d): bad_hi+=1
        if not hi: thr+=1; signs['min']=min(signs.get('min',0),min(d+[0])); signs['max']=max(signs.get('max',0),max(d+[0]))
print("nu>0, n<=",nm,"excess<=",EM/2,": (n,nu) cells",cnt,"irrep entries compared",cont,"; cells with nu>E-6 where A!=chi:",bad_hi,"; cells with 0<nu<=E-6:",thr,"range of A-chi there",signs)
# coverage by nu>E-6 i.e. nu>(n-7)/2
C=defaultdict(lambda:[0,0]); Ed=defaultdict(lambda:[0,0])
for (n,nu),f in A.items():
    for L,v in f.items():
        c=nu>n-7
        C[n][1]+=v; C[n][0]+=v*c
        if L[0]<=1: Ed[(L,n)][1]+=v; Ed[(L,n)][0]+=v*c
print("share of multiplicity of A_n with nu>(n-7)/2:",{n:round(C[n][0]/C[n][1],4) for n in sorted(C)})
for k in ((0,0,0,0,0),(1,1,1,1,1),(1,1,1,1,-1)): print("edge",tuple(x/2 for x in k),{n:tuple(Ed[(k,n)]) for (L,n) in sorted(Ed) if L==k and n>=9})
