"""Library: Euler character of the second stratum irrep by irrep (STRATA.md sec. 3), from its fibre character, which is positive:
b2 = nu^-5 q^-4/(1-q) [8v+8s] sum_a (nu q)^-a [a,0,0,0] prod_{j>=3}1/det(1-nu q^j g) prod_{i>=1}det_8s(1+nu q^(1+i) g), times (nu q^2)^N."""
import sys,os
from collections import defaultdict
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from bundle_cells import irr,bott,VEC,SP
def fib2(DM):
    """F[D][p]: weight multiplicities of [8v+8s] prod x_j prod S_i /(1-q), without x1* and the ground state; D: x_j has j-2 (j>=3), S_i has i-1"""
    F=[defaultdict(lambda:defaultdict(int)) for _ in range(DM+1)]
    for v in VEC+SP: F[0][0][v]+=1
    for i in range(1,DM+2):
        s=i-1
        for v in SP:
            for e in range(DM,s-1,-1):
                for p,f in sorted(F[e-s].items(),key=lambda t:-t[0]):      # p descending: needed when s=0
                    g=F[e][p+1]
                    for w,c in list(f.items()): g[tuple(x+y for x,y in zip(w,v))]+=c
    for j in range(3,DM+3):
        s=j-2
        for v in VEC:
            for e in range(s,DM+1):
                for p,f in list(F[e-s].items()):
                    g=F[e][p+1]
                    for w,c in list(f.items()): g[tuple(x+y for x,y in zip(w,v))]+=c
    for e in range(1,DM+1):
        for p,f in list(F[e-1].items()):
            g=F[e][p]
            for w,c in list(f.items()): g[w]+=c
    return F
def harm(a):
    """weights of (a,0,0,0): Sym^a - Sym^(a-2)"""
    S=[defaultdict(int) for _ in range(a+1)]; S[0][(0,0,0,0)]=1
    for v in VEC:
        for e in range(1,a+1):
            for w,c in list(S[e-1].items()): S[e][tuple(x+y for x,y in zip(w,v))]+=c
    f=S[a]
    if a>1:
        for w,c in S[a-2].items(): f[w]-=c
    return {w:c for w,c in f.items() if c}
def tensor(f,h):
    o=defaultdict(int)
    for w,c in f.items():
        for u,d in h.items(): o[tuple(x+y for x,y in zip(w,u))]+=c*d
    return o
def chi2(DM,numin2,numax2):
    """dict (D,nu2,Lambda) -> number of irreducible pieces by Bott degree; D=q-2nu, D<=DM+6"""
    F=fib2(DM); H={}
    out=defaultdict(lambda:[0]*9)
    # ground nu^-5 q^-4: D=-4+10=6.  x1*: nu^-1 q^-1: D=+1 each
    for D in range(6,DM+7):
        for a in range(0,D-6+1):
            if a not in H: H[a]=harm(a)
            for p,f in F[D-6-a].items():
                I=irr(tensor(f,H[a]))
                for lam,c in I.items():
                    # nu = N-5-a+p
                    for nu2 in range(numin2,numax2+1):
                        N2=nu2+10+2*a-2*p
                        if (N2-lam[0])%2: continue
                        r=bott(N2,lam)
                        if r: out[(D,nu2,r[0])][r[1]]+=c
    return out
