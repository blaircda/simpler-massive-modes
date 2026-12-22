"""Pole sum at fixed nu, summed over all levels n, against the universal enveloping algebra of the 10D super-Yang-Mills algebra.
Left side:  sum_n A(N;lam;q,nu) at nu = N+p, from the refined pole formula (PROOF.md sec. 2), built here with a cap on p.
Right side: coefficient of y^nu in 1/(1 - V y - S' y^(3/2) + S y^(5/2) + V y^3 - y^4), V=10, S'=16 with highest weight (1/2)^5 (the dual of the generator chi: this is ch U(L)^*), S its conjugate,
            decomposed into Spin(10) irreps by  Lam x minuscule = sum of Lam+mu dominant.
Only dominant Spin(10) weights are compared: entries of the pole sum with lam_1 > N or the wrong parity are left out (there the multiplicity is 0, the pole sum need not be).
The two sides share no input.  Reads no data.   Usage: sym_match.py NU2MAX NMAX [control]
NU2MAX = 2*nu max; NMAX = largest n kept (reported: the largest n with a non-zero entry at each nu, to see that the sum is complete)
control: drop one relation on the right (S y^(5/2)) - must fail."""
import itertools,sys
from collections import defaultdict
from pole_sum_core import E,V,S8,mul,add,irreps
NU2,NMAX=int(sys.argv[1]),int(sys.argv[2]); CTRL=len(sys.argv)>3
G=2*NMAX-2; PM=NU2//2
def pmul(A,chi): return {p:mul(f,chi) for p,f in A.items()}
def padd(A,B,c,dp,cap):
    for p,f in B.items():
        if p+dp<=cap: add(A.setdefault(p+dp,{}),f,c)
def term(k,g,cap):
    F=[{} for _ in range(g+1)]; F[0]={0:{(0,0,0,0):1}}
    for j in range(1,g//2+1):
        if j==k: continue
        for d in range(2*j,g+1):
            for i,chi in E['v'].items():
                if 2*j*i>d or i>cap: break
                if i==0: continue
                B={p:f for p,f in F[d-2*j*i].items() if p+i<=cap}
                if B: padd(F[d],pmul(B,chi),1 if i%2 else -1,i,cap)
    def ferm(a,kind,nu):
        for d in range(g,a-1,-1):
            for i,chi in E[kind].items():
                if a*i>d or (nu and i>cap): break
                if i==0: continue
                B={p:f for p,f in F[d-a*i].items() if not nu or p+i<=cap}
                if B: padd(F[d],pmul(B,chi),1,i if nu else 0,cap)
    m=1
    while 2*m<k: ferm(k-2*m,'c',0); m+=1
    a=k+2
    while a<=g: ferm(a,'s',1); a+=2
    for n in range(2,k+1):
        for d in range(g,2*n-1,-1): padd(F[d],F[d-2*n],-1,2,cap)
    for n in range(1,k):
        for d in range(2*n,g+1): padd(F[d],F[d-2*n],1,0,cap)
    if k%2==0: F=[pmul(f,{w:1 for w in V+S8}) for f in F]
    return F
def pole_side():
    out=defaultdict(int)
    for k in range(1,PM+2):
        e=2*(k//2); g=G-e-2*(k-1)
        if g<0: break
        for d,f in enumerate(term(k,g,PM-k+1)):
            for p,h in f.items():
                for l,v in irreps(h).items():
                    for N2 in range(l[0],G+1,2):
                        D=d+e+N2+(k-1)*(N2+2)                     # doubled n-1
                        if D>G or N2+2*(p+k-1)>NU2: break
                        out[(N2+2*(p+k-1),(N2,)+l,D//2)]+=(-1)**(k-1)*v
    return {a:b for a,b in out.items() if b}
VW=[tuple(2*s if i==a else 0 for i in range(5)) for a in range(5) for s in (1,-1)]
SP=[w for w in itertools.product((1,-1),repeat=5) if w.count(-1)%2==0]; SC=[tuple(-x for x in w) for w in SP]
dom=lambda w: all(w[i]>=w[i+1] for i in range(4)) and w[3]>=-w[4]
def tens(M,W):
    o=defaultdict(int)
    for L,m in M.items():
        for w in W:
            x=tuple(a+b for a,b in zip(L,w))
            if dom(x): o[x]+=m
    return o
def sym_side():
    U={0:{(0,)*5:1}}
    for n2 in range(1,NU2+1):
        o=defaultdict(int)
        for dg,W,c in ((2,VW,1),(3,SP,1),(5,SC,0 if CTRL else -1),(6,VW,-1),(8,[(0,)*5],1)):
            if n2-dg in U:
                for L,m in tens(U[n2-dg],W).items(): o[L]+=c*m
        U[n2]={L:m for L,m in o.items() if m}
    return U
if __name__=="__main__":
    A=pole_side(); U=sym_side(); tot=bad=0
    for n2 in range(0,NU2+1):
        S=defaultdict(int); top=0; mn=0
        for (a,L,d),v in A.items():
            if a==n2: S[L]+=v; top=max(top,d+1); mn=min(mn,v)
        keys=set(S)|set(U[n2]); b=[(L,S.get(L,0),U[n2].get(L,0)) for L in keys if S.get(L,0)!=U[n2].get(L,0)]
        tot+=len(keys); bad+=len(b)
        print(f"nu={n2/2:g}: irreps {len(keys)}, total multiplicity {sum(U[n2].values())}, largest n with an entry {top} (cap {NMAX}), min coefficient of A {mn}, mismatches {len(b)}",b[:3],flush=True)
    print("irreps compared",tot,"mismatches",bad,"(control: relation dropped)" if CTRL else "")
