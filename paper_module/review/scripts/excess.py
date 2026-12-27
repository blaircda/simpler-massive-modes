"""Referee's own code: refined pole sum A_{n,nu}(N;lam) and the Bott sum chi_{E,nu}(Lam), organised by the excess E=n-1-nu.
Weights are doubled; q-, u-exponents are kept as (excess, u-degree).  Reads no data, imports nothing from the repository.
A is coded from eqs. (Fk), (refined) of sec. 2; chi from sec. 8.1 (c_i = mult of w_i.Lam in the fibre, p_i = nu-N_i variables)."""
import itertools, sys
from collections import defaultdict
VEC=[tuple(2*s if i==a else 0 for i in range(4)) for a in range(4) for s in (1,-1)]
SP=[w for w in itertools.product((1,-1),repeat=4)]
S8=[w for w in SP if w.count(-1)%2==0]; C8=[w for w in SP if w.count(-1)%2==1]
def addw(a,b): return tuple(x+y for x,y in zip(a,b))
class Fock:
    """F[e2] = {(p, weight): mult}, e2 = doubled excess, p = u-degree"""
    def __init__(s,E2,pmax=10**9): s.E2=E2; s.pm=pmax; s.F=[defaultdict(int) for _ in range(E2+1)]; s.F[0][(0,(0,0,0,0))]=1
    def boson(s,e,wts):                       # 1/prod(1-u X^e e^w), e>0 (doubled excess)
        for w in wts:
            for d in range(e,s.E2+1):
                src=s.F[d-e]; dst=s.F[d]
                for (p,x),c in list(src.items()):
                    if p+1<=s.pm: dst[(p+1,addw(x,w))]+=c
    def fermion(s,e,wts,du):                  # prod(1+u^du X^e e^w)
        for w in wts:
            for d in range(s.E2,e-1,-1):
                src=s.F[d-e]; dst=s.F[d]
                for (p,x),c in list(src.items()):
                    if p+du<=s.pm: dst[(p+du,addw(x,w))]+=c
    def poly(s,terms):                        # multiply by sum c u^a X^e
        G=[defaultdict(int) for _ in range(s.E2+1)]
        for (a,e,c0) in terms:
            for d in range(s.E2+1-e):
                for (p,x),c in s.F[d].items():
                    if p+a<=s.pm: G[d+e][(p+a,x)]+=c0*c
        s.F=G
    def geom(s,e):                            # 1/(1-X^e)
        for d in range(e,s.E2+1):
            for k,c in list(s.F[d-e].items()): s.F[d][k]+=c
RHO=(6,4,2,0)
def strip(f):                                  # multiply a weight function by prod_{alpha>0}(1-e^{-alpha})
    for a in range(4):
        for b in range(a+1,4):
            for sb in (1,-1):
                g=defaultdict(int,f)
                for x,c in f.items():
                    y=list(x); y[a]-=2; y[b]-=2*sb; g[tuple(y)]-=c
                f=g
    return f
def isdom(w): return w[0]>=w[1]>=w[2]>=abs(w[3])
def irreps(f): return {w:c for w,c in strip(f).items() if c and isdom(w)}
def reflect(w):                                # weight w -> (sign, dominant) for w+rho regular, Racah-Speiser
    y=[a+b for a,b in zip(w,RHO)]; sg=1
    ab=[abs(x) for x in y]
    if len(set(ab))<4: return 0,None
    neg=sum(x<0 for x in y)%2
    if 0 in ab: neg=0
    o=sorted(range(4),key=lambda i:-ab[i]); inv=sum(o[i]>o[j] for i in range(4) for j in range(i+1,4))
    z=[ab[i] for i in o]
    if neg: z[3]=-z[3]
    return (-1)**inv, tuple(a-b for a,b in zip(z,RHO))
def split(Fd):
    out=defaultdict(lambda:defaultdict(int))
    for (p,x),c in Fd.items():
        if c: out[p][x]+=c
    return out
def fibre(E2,pmax=10**9):
    F=Fock(E2,pmax); m=2
    while 2*(m-1)<=E2: F.boson(2*(m-1),VEC); m+=1
    l=1
    while 2*l-1<=E2: F.fermion(2*l-1,S8,1); l+=1
    return F
def pole_terms(E2,numax2,Nfull=None):
    """A[(e2,nu2,(N2,)+lam)] for all doubled excess e2<=E2 and doubled nu <= numax2 (dominant weights)"""
    A=defaultdict(int)
    F=fibre(E2,numax2//2+1)
    for e in range(E2+1):
        for p,f in split(F.F[e]).items():
            for lam,c in irreps(f).items():
                for N2 in range(lam[0],numax2-2*p+1,2): A[(e,N2+2*p,(N2,)+lam)]+=c
    k=2
    while 2*(k//2)<=E2:
        F=Fock(E2-2*(k//2),numax2//2+1)
        for j in range(2,E2//2+3):
            if j!=k: F.boson(2*(j-1),VEC)
        m=1
        while 2*m<k: F.fermion(k-2*m,C8,0); m+=1
        i=1
        while k+2*i-2<=F.E2: F.fermion(k+2*i-2,S8,1); i+=1
        for j in range(3,k+1): F.poly([(0,0,1),(2,2*(j-2),-1)] if 2*(j-2)<=F.E2 else [(0,0,1)])
        for j in range(1,k):
            if 2*j<=F.E2: F.geom(2*j)
        if k%2==0:
            G=[defaultdict(int) for _ in range(F.E2+1)]
            for d in range(F.E2+1):
                for (p,x),c in F.F[d].items():
                    for w in VEC+S8: G[d][(p,addw(x,w))]+=c
            F.F=G
        for e in range(F.E2+1):
            for p,f in split(F.F[e]).items():
                # factor sum_a u^a [a,0,0,0] (excess 0) times X: Racah-Speiser with [a]
                for x,c in f.items():
                    if not c: continue
                    for a in range(0,numax2//2+1):
                        if 2*(k-1+a+p)>numax2: break
                        sg,lam=reflect((2*a+x[0],x[1],x[2],x[3]))
                        if not sg: continue
                        N2=lam[0]
                        while True:
                            nu2=N2+2*(k-1+a+p); ex=e+2*(k//2)+(k-1)*N2
                            if nu2>numax2 or ex>E2: break
                            A[(ex,nu2,(N2,)+lam)]+=(-1)**(k-1)*sg*c
                            N2+=2
        k+=1
    return {q:c for q,c in A.items() if c}
def types(L):                                   # (length i, N_i, lam_i), doubled
    a=[x+r for x,r in zip(L,(8,6,4,2,0))]; T=[]
    for i in range(5):
        o=[a[j] for j in range(5) if j!=i]; T.append((i,a[i]-8,tuple(x-r for x,r in zip(o,RHO))))
    for i in range(4,-1,-1):                    # first entry -a_i, one more sign flip on the last remaining entry
        o=[a[j] for j in range(5) if j!=i]; o[3]=-o[3]
        T.append((8-i,-a[i]-8,tuple(x-r for x,r in zip(o,RHO))))
    return T
def fibre_irreps(E2):
    F=fibre(E2); R=[]
    for e in range(E2+1): R.append({p:irreps(f) for p,f in split(F.F[e]).items()})
    return R
def cvec(L,nu2,R):                              # c_0..c_8 for one excess, R=fibre_irreps[e]
    c=[0]*9
    for i,N2,lam in types(L):
        if (nu2-N2)%2==0:
            p=(nu2-N2)//2
            if p>=0: c[i]+=R.get(p,{}).get(lam,0)
    return c
