"""nu-refined pole sum (prediction of the strata picture); reads no data, independent of kappa_module.py.
A(N;lam;q,nu) = (nu q)^N sum_{k>=1} (-1)^(k-1) (nu q^(N+1))^(k-1) q^(e_k-1) prod_{n=2..k}(1-nu^2 q^n)/(q;q)_(k-1)
     * mult_lam[ prod_{j!=k} 1/det_8v(1-nu q^j g) * prod_{m<k/2} det_8c(1+q^(k/2-m) g) * [8v+8s]_(k even) * prod_{i>=1} det_8s(1+nu q^(k/2+i) g) ]
coefficient of q^(n-1) nu^(N+p).  Usage: refined_poles.py NMAX out.json [numerator: 1 (default) or 0 = use (1-q^n) instead of (1-nu^2 q^n)]"""
import itertools, json, sys
from pole_sum_core import E, V, S8, mul, add, irreps
NMAX=int(sys.argv[1]); REF=int(sys.argv[3]) if len(sys.argv)>3 else 1
G=2*NMAX-2                       # doubled q-degree cap
def padd(A,B,c=1,dp=0):
    for p,f in B.items():
        add(A.setdefault(p+dp,{}),f,c)
def pmul(A,chi): return {p:mul(f,chi) for p,f in A.items()}
def term(k,g):
    F=[{} for _ in range(g+1)]; F[0]={0:{(0,0,0,0):1}}
    for j in range(1,g//2+1):
        if j==k: continue
        for d in range(2*j,g+1):
            for i,chi in E['v'].items():
                if 2*j*i>d: break
                padd(F[d],pmul(F[d-2*j*i],chi),1 if i%2 else -1,i)
    def ferm(a,kind,nu):
        for d in range(g,a-1,-1):
            for i,chi in E[kind].items():
                if a*i>d: break
                padd(F[d],pmul(F[d-a*i],chi),1,i if nu else 0)
    m=1
    while 2*m<k: ferm(k-2*m,'c',0); m+=1
    a=k+2
    while a<=g: ferm(a,'s',1); a+=2
    for n in range(2,k+1):
        for d in range(g,2*n-1,-1): padd(F[d],F[d-2*n],-1,2 if REF else 0)
    for n in range(1,k):
        for d in range(2*n,g+1): padd(F[d],F[d-2*n],1,0)
    if k%2==0: F=[pmul(f,{w:1 for w in V+S8}) for f in F]
    return F
out={}
for k in range(1,2*NMAX):
    e=2*(k//2)                                   # doubled e_k-1
    g=G-e-2*(k-1)
    if g<0: break
    F=term(k,g)
    for d,f in enumerate(F):
        for p,h in f.items():
            for l,v in irreps(h).items():
                for N2 in range(l[0],G+1,2):
                    D=d+e+N2+(k-1)*(N2+2)
                    if D>G: break
                    assert D%2==0
                    key=(D//2+1,N2,l,p+k-1); out[key]=out.get(key,0)+(-1)**(k-1)*v
json.dump([[n,N,list(l),p,v] for (n,N,l,p),v in sorted(out.items()) if v],open(sys.argv[2],'w'))
print("nonzero refined entries",sum(1 for v in out.values() if v),"min",min(out.values()))
