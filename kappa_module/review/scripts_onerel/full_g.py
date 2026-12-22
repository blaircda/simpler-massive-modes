"""referee (a): Prop. 1 of PROOF_ONEREL.md as a map.
Full model: arc ring C[x^{+-A}_n, theta_S,n]/(x(t)^2), A=1..5, S in {+-1/2}^5 with an even number of minuses (basis w: fifth axis reflected), all 16 components of kappa, gamma matrices from oscillators.
Reduced model: OWN implementation of the formulas of the note (x^A, psi_AB without psi_45, kappa_4,kappa_5,lambda).
For a weight w with nu=sum w, w4+w5=1 and each level: H=kernel of all kappa modes in B;  res = drop negative-degree coordinates and psi_45;  A1k = invariants of the seven reduced symmetries.
Prints dim H, rank res, dim A1k, rank(res H + A1k), T1(w).    usage: full.py lev0 lev1 w1..w5 (doubled) [noconstraint|six]"""
import sys,time,itertools
from collections import defaultdict
from sp import *
from model import RED,RPAR,rvar,T1,tograde
def gam(i,s,k):
    if k[i]==s: return None
    sg=1
    for b in range(i):
        if k[b]==1: sg=-sg
    k=list(k); k[i]=s; return tuple(k),sg
neg=lambda s:tuple(-a for a in s); KET=list(itertools.product((1,-1),repeat=5))
b={KET[0]:1}; todo=[KET[0]]
while todo:                                   # beta(G a,b)=beta(a,G b), beta(|s>,|-s>)=b[s]
    s=todo.pop()
    for i in range(5):
        t=list(s); t[i]=-t[i]; t=tuple(t); g=gam(i,s[i],t); h=gam(i,s[i],neg(s)); v=b[s]*g[1]*h[1]   # G_v|t>=g|s>, G_v|-s>=h|-t>
        assert h[0]==neg(t)
        if t in b: assert b[t]==v
        else: b[t]=v; todo.append(t)
TH=[s for s in KET if s.count(-1)%2==0]; KA=[s for s in KET if s.count(-1)%2==1]; C0=5
DT=defaultdict(list)
for T in KA:
    for i in range(5):
        for s in (1,-1):
            g=gam(i,-s,neg(T))
            if g: DT[(T,neg(g[0]))].append((('x',i,s),g[1]))
VE=defaultdict(list)                          # Q x^(i,s) = -C0 beta(Q theta, G_{s i} d theta)
for i in range(5):
    for s in (1,-1):
        for S in TH:
            g=gam(i,s,neg(S))
            if g: VE[(i,s)].append((g[0],S,g[1]*b[neg(g[0])]))     # partner ket |-g0> = coordinate theta_{g0}
def symcheck():
    for i in range(5):
        for s in (1,-1):
            d={(a,c):v for a,c,v in VE[(i,s)]}
            assert all(d[(c,a)]==v for (a,c),v in d.items())
symcheck()
def var(T,j):
    @lru_cache(None)
    def f(g):
        t,n=g
        if t[0]=='t': return [(c,((x,n-j),),()) for x,c in DT.get((T,t[1]),()) if n-j>=1]
        o=[]
        for S1,S2,c in VE[(t[1],t[2])]:
            for x,c1 in DT.get((T,S1),()):
                for m in range(1,n-j): o.append((-C0*c*c1*m,((x,n-j-m),),((('t',S2),m),)))
        return o
    return f
TY=[(('x',i,s),tuple(2*s*(i==a) for a in range(5)),2,False,1) for i in range(5) for s in (1,-1)]+[(('t',S),S,1,True,1) for S in TH]
def constraint(n): return {((tuple(sorted(((('x',i,1),a),(('x',i,-1),n-a))))),()):1 for i in range(5) for a in range(1,n)}
def ideal(w,nu,lev):
    rows=[]
    if nu<4: return rows
    for n in range(2,lev+1):
        C=constraint(n)
        for ev,od in monomials(TY,w,nu-4,lev-n) if (lev-n>0 or nu==4) else []:
            rows.append({(tuple(sorted(ev+e2)),od):c for (e2,_),c in C.items()})
    return rows
class Ech:
    def __init__(s,rows):
        s.p={}
        for r in rows:
            r=s.red(r)
            if r: k=max(r); iv=pow(r[k],P-2,P); s.p[k]={a:v*iv%P for a,v in r.items()}
    def red(s,r):
        import heapq
        r={k:v%P for k,v in r.items() if v%P}
        for k in sorted(r,reverse=True): pass
        done=set()
        while True:
            c=[k for k in r if k in s.p]
            if not c: return r
            k=max(c); f=r[k]
            for a,v in s.p[k].items():
                x=(r.get(a,0)-f*v)%P
                if x: r[a]=x
                else: r.pop(a,None)
from poles import Ttor,setQ
def tg(w):
    setQ(25); return {i//2:int(c) for i,c in enumerate(Ttor(w)) if c}
if __name__=="__main__":
    l0,l1=int(sys.argv[1]),int(sys.argv[2]); w=tuple(map(int,sys.argv[3:8])); opt=sys.argv[8:]; nu=sum(w); t0=time.time(); F=tg(w)
    # check: constraint preserved
    for T in KA[:3]:
        assert not Ech(ideal(tuple(a for a in (0,)*5),4,5)).red({}) 
    for lev in range(l0,l1+1):
        PB=monomials(TY,w,nu,lev); I0=Ech(ideal(w,nu,lev)); free=[m for m in PB if m not in I0.p]
        K=None; tag=[(T,j) for T in KA for j in range(lev-1)]
        idc={}
        rows=defaultdict(dict)
        for T in KA:
            # weight of Q_T: weight(x)-weight(theta)
            (T_,S),L=next(((k,v) for k,v in DT.items() if k[0]==T)); x=L[0][0]; dw=[0]*5; dw[x[1]]=2*x[2]; tw=tuple(a+c-d for a,c,d in zip(w,dw,S))
            for j in range(lev-1):
                f=var(T,j); E=Ech(ideal(tw,nu+1,lev-j)) if 'noconstraint' not in opt else Ech([])
                for m in free:
                    o=derive({m:1},f,True)
                    if o:
                        for k,v in E.red(o).items(): rows[(T,j,k)][m]=v
        H=nullspace(list(rows.values()),free)
        # restriction and translation to psi_AB: theta_S with minuses at A,B -> sgn*psi_AB
        res=[r for r in (tograde(h) for h in H)]
        bas=monomials(RED,w,nu,lev); rr=defaultdict(dict)
        for D in RPAR:
            for j in range(lev-1):
                f=rvar(D,j)
                for m in bas:
                    for k,v in derive({m:1},f,True).items(): rr[(D,j,k)][m]=v
        A=nullspace(list(rr.values()),bas)
        r1=rank(res) if res else 0; r2=rank(res+A) if res or A else 0
        ok=len(H)==r1==len(A)==r2==F.get(lev,0)
        print(f"w {tuple(a/2 for a in w)} level {lev}: dim B {len(free)} H {len(H)} rank res {r1} A1k {len(A)} rank(res H + A1k) {r2} T_g {F.get(lev,0)} {'OK' if ok else 'DIFFERENT'} {time.time()-t0:.0f}s",flush=True)
