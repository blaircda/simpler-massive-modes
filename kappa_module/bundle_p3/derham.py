"""Is there an odd derivation D: (+ half) -> (- half), linear on generators, commuting with gl(5)?  Restricted to x_1 in the isotropic U_5 (components Q,z of x_1 vanish).
+ = {q,Z (x_n), sigma,s (S_l)}, - = {Q,z (x_n), t,O (S_l)}.  D lives on functions of total nu-weight 0 (hatted variables g*phi^{-nu}); D ghat = sum c * g' phi^{-1/2-nu(g')}.
Unknown c for every pair (g,g') with E(g')=E(g)+1/2; equations [F_k,D]=0 (k=4 lowering operators of gl(5)) and [raise,D]=0 (gl(4)).   usage derham.py NMODE [c]"""
import sys,itertools
import numpy as np
import kappa_module as km
from kappa_module import P,V,KETS,comp,neg,vec,canon,inv,B
from fractions import Fraction
NM=int(sys.argv[1]); cc=int(sys.argv[2]) if len(sys.argv)>2 else 1
def ty(g):
    if g[0]=='y':
        a=[i for i in range(4) if g[2][i]][0]; s=g[2][a]>0
        return ('q' if s else 'Q') if a<3 else ('z' if s else 'Z')
    return {3:'o',2:'s',1:'t',0:'O'}[sum(x>0 for x in neg(g[2])[:3])]
PLUS=set('qZos'); DEAD=lambda g:g[0]=='y' and g[1]==1 and ty(g) in 'Qz'
def Ffull(beta):
    a0=[i for i in range(4) if beta[i]][0]; g0=(a0,beta[a0]>0); bot=neg(beta); MBx={}; BIL={}
    for s in KETS:
        for a in range(4):
            for sg in (1,-1):
                r=comp([g0,(a,sg==-1)],s)
                if r: MBx.setdefault(r[0],[]).append((s,vec(a,sg),r[1]))
    for mu in V:
        a=[i for i in range(4) if mu[i]][0]
        for s in KETS:
            r=comp([g0,(a,mu[a]>0)],s)
            if r: BIL.setdefault(mu,[]).append((neg(r[0]),s,r[1]*B[neg(r[0])]))
    def F(g):
        out=[]; k,n,mu=g
        if k=='y':
            if mu==bot:
                for r in range(1,n+1):
                    for a in range(4): out.append(((('y',r,vec(a,1)),('y',n+1-r,vec(a,-1))),(),1))
            for m in range(1,n): out.append(((('y',n-m+1,beta),('y',m,mu)),(),-n*inv(n-m+1)))
            for l in range(1,n):
                for (s1,s2,x) in BIL.get(mu,[]): out.append(((),(('e',l,s1),('e',n-l,s2)),cc*(n-l)*x))
        else:
            for r in range(1,n+1):
                l=n+1-r
                for (s,m2,x) in MBx.get(mu,[]): out.append(((('y',r,m2),),(('e',l,s),),x))
                out.append(((('y',r,beta),),(('e',l,mu),),-1))
            for l in range(1,n): out.append(((('y',n-l+1,beta),),(('e',l,mu),),-l*inv(n-l+1)))
        p={}
        for ny,ne,x in out:
            if any(DEAD(z) for z in ny+ne): continue
            r=canon(ny,ne)
            if r: p[r[0]]=(p.get(r[0],0)+x*r[1])%P
        return p
    return F
half=inv(2); nu=lambda g:1 if g[0]=='y' else half
Ex=lambda g:2*(g[1]-1) if g[0]=='y' else 2*g[1]-1
gens=[('y',n,w) for n in range(1,NM+2) for w in V]+[('e',l,s) for l in range(1,NM+2) for s in KETS]
gens=[g for g in gens if not DEAD(g)]
pl=[g for g in gens if ty(g) in PLUS and Ex(g)<=2*NM-1]; mi=[g for g in gens if ty(g) not in PLUS]
wtg=lambda g:g[2] if g[0]=='y' else neg(g[2])
SH=(-1,-1,-1,1)                                        # weight of D: -(1/2)(1,1,1,-1), doubled
unk={}
for g in pl:
    for h in mi:
        if Ex(h)==Ex(g)+1 and tuple(a+b for a,b in zip(wtg(g),SH))==wtg(h): unk[(g,h)]=len(unk)
Dm={}
for (g,h),i in unk.items(): Dm.setdefault(g,[]).append((h,i))
def Dmono(m,x):       # derivation on a monomial of + generators -> {(mono,unknown):coef}
    ys,es=m; o={}
    for i,g in enumerate(ys):
        for h,u in Dm.get(g,[]):
            rest=ys[:i]+ys[i+1:]; r=canon(rest+((h,) if h[0]=='y' else ()),((h,) if h[0]=='e' else ())+es)
            if r: o[(r[0],u)]=(o.get((r[0],u),0)+x*r[1])%P
    for i,g in enumerate(es):
        for h,u in Dm.get(g,[]):
            r=canon(ys+((h,) if h[0]=='y' else ()),es[:i]+((h,) if h[0]=='e' else ())+es[i+1:])
            if r: o[(r[0],u)]=(o.get((r[0],u),0)+x*r[1]*(-1)**i)%P
    return o
mono=lambda g:((g,),()) if g[0]=='y' else ((),(g,))
eqs=[]
def addeq(o):
    rows={}
    for (m,u),x in o.items():
        if x%P: rows.setdefault(m,{})[u]=x%P
    eqs.extend(rows.values())
for beta in [vec(0,1),vec(1,1),vec(2,1),vec(3,-1)]:    # q1,q2,q3,Z directions
    F=Ffull(beta); y1=('y',1,beta)
    def Fw(g,w):                                       # F(g phi^w) at phi=1
        p=dict(F(g)); r=canon((y1,)+((g,) if g[0]=='y' else ()),(g,) if g[0]=='e' else ())[0]; p[r]=(p.get(r,0)+w)%P; return p
    for g in pl:
        o={}
        for m,x in Fw(g,-nu(g)).items():
            for k,v in Dmono(m,x).items(): o[k]=(o.get(k,0)+v)%P
        for h,u in Dm.get(g,[]):
            for m,x in Fw(h,-half-nu(h)).items(): o[(m,u)]=(o.get((m,u),0)-x)%P
        addeq(o)
for k in (0,1,3):
    dy,de=km.raise_ops(k); R=lambda g:{(canon(a,b)[0]):x for a,b,x in (dy if g[0]=='y' else de)(g)}
    for g in pl:
        o={}
        for m,x in R(g).items():
            for q,v in Dmono(m,x).items(): o[q]=(o.get(q,0)+v)%P
        for h,u in Dm.get(g,[]):
            for m,x in R(h).items(): o[(m,u)]=(o.get((m,u),0)-x)%P
        addeq(o)
n=len(unk); piv={}
for r in eqs:
    r=dict(r)
    while r:
        k=min(r)
        if k not in piv: iv=inv(r[k]); piv[k]={a:b*iv%P for a,b in r.items()}; break
        x=r[k]
        for a,b in piv[k].items(): r[a]=(r.get(a,0)-x*b)%P
        r={a:b for a,b in r.items() if b}
print(f"c={cc}: + generators {len(pl)} up to E={NM-0.5}, unknown coefficients {n}, equations {len(eqs)}, rank {len(piv)}, solutions: {n-len(piv)}-dimensional")
if n-len(piv)==1:
    free=[i for i in range(n) if i not in piv][0]; sol={free:1}
    for k in sorted(piv,reverse=True): sol[k]=-sum(b*sol.get(a,0) for a,b in piv[k].items() if a!=k)%P
    def rat(x):
        for d in range(1,400):
            y=x*d%P
            for z in (y,y-P):
                if abs(z)<400: return Fraction(z,d)
    nz=all(sol[i] for i in range(n)); ref=sol[[i for (g,h),i in unk.items() if g[0]=='y' and g[1]==1][0]]
    tab={}
    for (g,h),i in unk.items(): tab.setdefault((ty(g),g[1],ty(h),h[1]),set()).add(abs(rat(sol[i]*inv(ref)%P) or 0) or 'none')
    print("all coefficients non-zero:",nz); print({f"{a}{b}->{c}{d}":[str(x) for x in v] for (a,b,c,d),v in tab.items()})
