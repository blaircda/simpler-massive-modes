"""H itself (kappa_module, so(10)-finite vectors) against the refined pole formula at nu^(N+p), p=1,2.  Reads no data.
lowN : N=0,1/2,..,5/2, every depth D<=10 (integer N) or 10.5 (half-integer N), every so(8) type that occurs, exact rationals.
       By the injection phi:(N,D)->(N+1,D) and the theorem for N>=3 the multiplicity vanishes for larger D.
zero : the formula at N<=5/2 for all larger D up to 40 (must be 0)
high : N2 in the given list (N>=3), every so(8) type, D-2N <= hmax, mod p.
Usage: p2_module_check.py lowN out.txt procs | zero out.txt | high out.txt procs N2,N2,.. hmax"""
import sys,io,contextlib
from fractions import Fraction
from multiprocessing import Pool
import kappa_module as km
MODE,OUT=sys.argv[1:3]; REST=sys.argv[3:]
sys.argv=[sys.argv[0],'2','/dev/null']
with contextlib.redirect_stdout(io.StringIO()): import refined_poles as rp
G=21 if MODE!='high' else 2*max(int(x) for x in REST[1].split(','))+2*int(REST[2])
T={k:rp.term(k,G) for k in (1,2,3)}
P2=[(0,0,0,0),(2,2,0,0),(4,0,0,0),(1,1,1,-1),(3,1,1,1),(2,2,2,2)]; P1=[(2,0,0,0),(1,1,1,1)]
def formula(lam,N2,D2,p):
    t=0
    for k in (1,2,3):
        d=D2-(k-1)*(N2+2)-2*(k//2)
        if d>=0 and p-(k-1)>=0:
            x=T[k][d].get(p-(k-1)); t+=(-1)**(k-1)*(rp.irreps(x).get(lam,0) if x else 0)
    return t
class NoMod:
    def __rmod__(self,x): return x
def exact(a):
    lam,N2,D2,p0=a
    if not isinstance(km.P,NoMod): km.P=NoMod(); km.inv=lambda q:Fraction(1,q)
    from low_N_exact import rank
    B=km.monos(D2,p0,lam)
    if not B: return a,0,0
    R=[]
    for k in range(4): o=km.raise_ops(k); R+=km.build(B,[km.apply(m,*o) for m in B])
    p=(N2-lam[0])//2+1; dy,de=km.F_ops(1,p>1)
    if p==1: pl=[km.apply(m,dy,de) for m in B]          # single lowering: x_1 terms drop out (as in low_N_exact.py)
    else:
        pl=[{m:1} for m in B]
        for q in range(p): pl=[km.Fpoly(x,dy,de,N2-2*q) for x in pl]
    return a,len(B),len(B)-rank(R+km.build(B,pl))
def modp(a):
    lam,N2,D2,p0=a; r=km.block((lam,N2,D2,p0,777)); return a,r[1],r[3]
if __name__=="__main__":
    fh=open(OUT,'w'); say=lambda *x:(print(*x,file=fh,flush=True),print(*x,flush=True))
    if MODE=='zero':
        # generating functions: k-th term of nu^(N+p) for p=1,2 needs only the lowest nu-orders, built directly here
        from pole_sum_core import V,S8,C8,mul,add,irreps,dom
        D_=lambda f:{w:m for w,m in f.items() if dom(w)==w}      # pole_sum_core keeps dominant weights only
        one={(0,0,0,0):1}; v={w:1 for w in V}; s={w:1 for w in S8}; vs={w:1 for w in V+S8}; c8=C8
        # lam=(N;.) with N2 parity; E_1 at nu^1: 8v q^j (j>=2), 8s q^(i+1/2) (i>=1); nu^2: symmetric square (super)
        def wedge(ch):
            F={0:one}
            for w in ch:
                H={k:dict(x) for k,x in F.items()}
                for k,x in F.items():
                    y=H.setdefault(k+1,{})
                    for u,m in x.items(): t=tuple(a_+b_ for a_,b_ in zip(u,w)); y[t]=y.get(t,0)+m
                F=H
            return {k:D_(x) for k,x in F.items()}
        LC=wedge(c8); GM=80
        def E1(p):
            gens=[(2*j,v,0) for j in range(2,GM//2+1)]+[(2*i+1,s,1) for i in range(1,GM//2)]
            o={}
            if p==1:
                for d,ch,f in gens: add(o.setdefault(d,{}),D_(ch))
                return o
            for a,(d,ch,f) in enumerate(gens):
                for d2,ch2,f2 in gens[a+1:]:
                    if d+d2<=GM: add(o.setdefault(d+d2,{}),mul(D_(ch),ch2))
                if 2*d<=GM:
                    W=list(ch); sq={}
                    for i,w in enumerate(W):
                        for w2 in W[i+(1 if f else 0):]: x=tuple(a_+b_ for a_,b_ in zip(w,w2)); sq[x]=sq.get(x,0)+1
                    add(o.setdefault(2*d,{}),D_(sq))
            return o
        def E2(p):                                       # q-degree counted without the shift N+2 (doubled); 1/(1-q)
            base={0:D_(vs)} if p==1 else {}
            if p==2:
                for j in [1]+list(range(3,GM//2+1)): add(base.setdefault(2*j,{}),mul(D_(vs),v))
                for i in range(1,GM//2): add(base.setdefault(2*i+2,{}),mul(D_(vs),s))
            o={}
            for d in range(GM+1):
                x=dict(o.get(d-2,{})); add(x,base.get(d,{})); o[d]=x
            return o
        def E3():
            o={}
            for f,ch in LC.items():
                for a in range(0,GM,2):
                    for b in range(0,GM-a,4):
                        if f+a+b<=GM: add(o.setdefault(f+a+b,{}),ch)
            return o
        e1={p:{d:irreps(x) for d,x in E1(p).items()} for p in (1,2)}; e2={p:{d:irreps(x) for d,x in E2(p).items()} for p in (1,2)}; e3={d:irreps(x) for d,x in E3().items()}
        bad=tot=cb=ct=0
        for N2 in range(0,6):
            for p,LL in ((1,P1),(2,P2)):
                for lam in LL:
                    if (lam[0]+N2)%2 or lam[0]>N2: continue
                    for D2 in range(N2%2,GM+1,2):
                        t=e1[p].get(D2,{}).get(lam,0)-e2[p].get(D2-N2-4,{}).get(lam,0)+(e3.get(D2-2*N2-6,{}).get(lam,0) if p==2 else 0)
                        if D2>(21 if N2%2 else 20): tot+=1; bad+=(t!=0)
                        else: ct+=1; cb+=(t!=formula(lam,N2,D2,p))
        say("cross-check of these generating functions with refined_poles, D<=10.5: classes",ct,"mismatches",cb)
        say("formula at N<=5/2, D from 11 (11.5) to 40, p=1,2: classes",tot,"nonzero",bad)
    else:
        if MODE=='lowN':
            procs=int(REST[0]); J=[(lam,N2,D2,p) for N2 in range(6) for p,LL in ((1,P1),(2,P2)) for lam in LL if (lam[0]+N2)%2==0 and lam[0]<=N2 for D2 in range(N2%2,22,2)]; fn=exact
        else:
            procs=int(REST[0]); NN=[int(x) for x in REST[1].split(',')]; hm=int(REST[2]); fn=modp
            J=[(lam,N2,D2,p) for N2 in NN for p,LL in ((1,P1),(2,P2)) for lam in LL if (lam[0]+N2)%2==0 and lam[0]<=N2 for D2 in range(2*N2+2-N2%2,2*N2+2*hm+1,2)]
        J.sort(key=lambda a:-(a[2]*4+a[1]-6*a[0][0]))
        bad=tot=nz=0; tab={}
        with Pool(procs) as Po:
            for a,nb,m in Po.imap_unordered(fn,J):
                w=formula(*a); tot+=1; nz+=(m!=0); bad+=(m!=w); tab[a]=(m,w)
                if m!=w: say("MISMATCH",a,"module",m,"formula",w)
        for lam in P1+P2:
            for N2 in sorted({a[1] for a in tab if a[0]==lam}):
                c=sorted((a[2],v[0]) for a,v in tab.items() if a[0]==lam and a[1]==N2); say(f"lam={tuple(x/2 for x in lam)} N={N2/2:g}: (D-2N:mult)"," ".join(f"{(d-2*N2)/2:g}:{m}" for d,m in c if m or d>=2*N2))
        say(MODE,"classes",tot,"nonzero",nz,"mismatches",bad)
