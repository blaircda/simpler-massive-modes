"""BGG complex for H^i(Q^8,W_E(nu))_Lambda, any Lambda.  C^i = so(8)-highest weight vectors of type w_i.Lambda in W_E(nu) (phi-charge N_i, p_i=nu-N_i variables);
d_i: z -> P f_v^d z,  v=+-eps_k the direction in which w_i.Lambda and w_{i+1}.Lambda differ, d the distance, P the extremal projector of so(8).
Ranks mod P; vanishing mod P implies vanishing over Q."""
import sys,time
from functools import lru_cache
import numpy as np
import kappa_module as km
from kappa_module import P,KETS,comp,vec,neg,apply,monos
from bundle_direct import FB,IX,setc
import bundle_direct as bcoh
RH=(3,2,1,0)
def rootop(a,sa,b,sb,sgn=1):
    ym={vec(b,-sb):[(vec(a,sa),sgn)],vec(a,-sa):[(vec(b,sb),-sgn)]}; em={}
    for s in KETS:
        r=comp([(b,sb==1),(a,sa==1)],s)
        if r: em.setdefault(r[0],[]).append((s,sgn*r[1]))
    return (lambda g:[((('y',g[1],w),),(),c) for w,c in ym.get(g[2],[])],lambda g:[((),(('e',g[1],s),),c) for s,c in em.get(g[2],[])])
def lin(op,v):
    o={}
    for m,c in v.items():
        for k,c2 in op(m): o[k]=(o.get(k,0)+c*c2)%P
    return {k:x for k,x in o.items() if x}
def cached(dyde): return lru_cache(None)(lambda m:tuple(apply(m,*dyde).items()))
POS=[(a,b,sb) for a in range(4) for b in range(a+1,4) for sb in (-1,1)]
# a normal (convex) order of the 12 positive roots: from a reduced word of w0
SIMPLE=[(1,-1,0,0),(0,1,-1,0),(0,0,1,-1),(0,0,1,1)]
def convex():
    word=[0,1,2,3]*3; out=[]
    def refl(i,v): k=sum(x*y for x,y in zip(SIMPLE[i],v)); return tuple(x-k*y for x,y in zip(v,SIMPLE[i]))
    for j,i in enumerate(word):
        v=SIMPLE[i]
        for i2 in reversed(word[:j]): v=refl(i2,v)
        out.append(v)
    assert len(set(out))==12 and all(next(x for x in v if x)>0 for v in out); return out
ORD=convex(); OPS={}
for v in ORD:
    a,b=[i for i in range(4) if v[i]]; sb=v[b]
    E_=cached(rootop(a,1,b,sb)); t=('y',2,vec(a,1))
    F0=cached(rootop(a,-1,b,-sb)); x={((t,),()):1}
    c=lin(E_,lin(F0,x)).get(((t,),()),0); assert c in (1,P-1)
    OPS[v]=(E_,cached(rootop(a,-1,b,-sb,1 if c==1 else -1)))
def proj(y,lam):            # extremal projector on a vector of so(8) weight lam (undoubled*2 = doubled lam)
    for v in ORD:           # leftmost factor acts last, any normal order gives the same P
        h=sum(l*x for l,x in zip(lam,v))//2+int(sum(r*x for r,x in zip(RH,v))); E_,F_=OPS[v]
        out=dict(y); u=y; c=1; k=0
        while True:
            u=lin(E_,u); k+=1
            if not u: break
            c=-c*pow(k*(h+k),P-2,P)%P; w=u
            for _ in range(k): w=lin(F_,w)
            for m,x in w.items(): out[m]=(out.get(m,0)+c*x)%P
        y={m:x for m,x in out.items() if x}
    return y
def nullspace(rows,nc):
    """rows: list of dict col->val; returns basis (list of dict)"""
    M=np.zeros((0,nc),dtype=np.int64); piv=[]; B=[]
    order=sorted(rows,key=len); red={}
    A=np.zeros((min(len(rows),10**9),nc),dtype=np.int64) if len(rows)*nc<6e7 else None
    if A is None: raise MemoryError
    for i,r in enumerate(order):
        for c,x in r.items(): A[i,c]=x
    r=0
    for c in range(nc):
        nz=np.nonzero(A[r:,c])[0]
        if len(nz)==0: continue
        j=r+nz[0]
        if j!=r: A[[r,j]]=A[[j,r]]
        A[r]=A[r]*pow(int(A[r,c]),P-2,P)%P
        k=np.nonzero(A[:,c])[0]; k=k[k!=r]
        if len(k): A[k]=(A[k]-A[k,c][:,None]*A[r][None,:])%P
        piv.append(c); r+=1
        if r==len(order): break
    free=[c for c in range(nc) if c not in set(piv)]
    return [dict([(f,1)]+[(p,int((-A[i,f])%P)) for i,p in enumerate(piv) if A[i,f]]) for f in free]
RAISE=[cached(km.raise_ops(k)) for k in range(4)]
@lru_cache(None)
def hw(D2,p,lam):
    B=monos(D2,p,lam) if p>=0 else []
    if not B: return ()
    rows=[]
    for k in range(4):
        d={}
        for j,m in enumerate(B):
            for q,x in RAISE[k](m): d.setdefault(q,{})[j]=x
        rows+=list(d.values())
    N=nullspace(rows,len(B)) if rows else [{j:1} for j in range(len(B))]
    return tuple({B[j]:x for j,x in v.items()} for v in N)
FO=[cached(f) for f in FB]
def types(L):               # doubled Lambda -> list of (i,N2,lam) and arrows
    a=[x+r for x,r in zip(L,(8,6,4,2,0))]; t=lambda n,l:(n-8,(l[0]-6,l[1]-4,l[2]-2,l[3]))
    T=[t(a[0],(a[1],a[2],a[3],a[4])),t(a[1],(a[0],a[2],a[3],a[4])),t(a[2],(a[0],a[1],a[3],a[4])),t(a[3],(a[0],a[1],a[2],a[4])),t(a[4],(a[0],a[1],a[2],a[3])),
       t(-a[4],(a[0],a[1],a[2],-a[3])),t(-a[3],(a[0],a[1],a[2],-a[4])),t(-a[2],(a[0],a[1],a[3],-a[4])),t(-a[1],(a[0],a[2],a[3],-a[4])),t(-a[0],(a[1],a[2],a[3],-a[4]))]
    return T
ARR=[(0,1),(1,2),(2,3),(3,4),(3,5),(4,6),(5,6),(6,7),(7,8),(8,9)]      # nodes 4,5 both in degree 4
def rank(vs):
    vs=[dict(v) for v in vs if v]; piv={}
    for v in vs:
        while v:
            k=min(v)
            if k not in piv: iv=pow(v[k],P-2,P); piv[k]={q:x*iv%P for q,x in v.items()}; break
            c=v[k]
            for q,x in piv[k].items(): v[q]=(v.get(q,0)-c*x)%P
            v={q:x for q,x in v.items() if x}
    return len(piv)
def arrow(L,E2,nu2,s,t,vecs):
    T=types(L); (N,l),(N1,l1)=T[s],T[t]; d=(N-N1)//2; k=[j for j in range(4) if l[j]!=l1[j]]
    assert len(k)==1 and abs(l1[k[0]]-l[k[0]])==2*d>0
    f=FO[IX[vec(k[0],1 if l1[k[0]]>l[k[0]] else -1)]]; out=[]
    for z in vecs:
        for _ in range(d): z=lin(f,z)
        out.append(proj(z,l1))
    return out
def space(L,E2,nu2,s):
    N,l=types(L)[s]
    if (nu2-N)%2: return ()
    p=(nu2-N)//2; return hw(E2+2*p,p,l) if p>=0 else ()
def ratio(L,E2,nu2):        # d(3->4->6)+c*d(3->5->6)=0
    for e,n in [(E2,nu2)]+[(e,n) for e in range(E2%2,E2+7,2) for n in range((L[0]%2),L[0]+9,2)]:
        V=space(L,e,n,3)
        if not V: continue
        a=arrow(L,e,n,4,6,arrow(L,e,n,3,4,V)); b=arrow(L,e,n,5,6,arrow(L,e,n,3,5,V))
        for x,y in zip(a,b):
            if x or y:
                k=min(x or y); c=-x.get(k,0)*pow(y.get(k,0),P-2,P)%P
                assert c and all((x.get(q,0)+c*y.get(q,0))%P==0 for q in set(x)|set(y)); return c
    return None
def coh(L,E2,nu2,upto=8):
    V=[space(L,E2,nu2,s) for s in range(10)]; c=[len(V[0]),len(V[1]),len(V[2]),len(V[3]),len(V[4])+len(V[5]),len(V[6]),len(V[7]),len(V[8]),len(V[9])]
    r=[0]*9; sq=True
    def comp0(img,s,t): return all(not x for x in arrow(L,E2,nu2,s,t,[y for y in img if y]))
    im={}
    for s,t in ARR[:3]+ARR[7:]:
        i=s if s<4 else s-1
        if i>upto: continue
        im[s]=arrow(L,E2,nu2,s,t,V[s]) if V[s] and V[t] else []; r[i]=rank(im[s])
    a34=arrow(L,E2,nu2,3,4,V[3]) if V[3] and V[4] else [{} for _ in V[3]]; a35=arrow(L,E2,nu2,3,5,V[3]) if V[3] and V[5] else [{} for _ in V[3]]
    r[3]=rank([dict([((0,)+k,x) for k,x in u.items()]+[((1,)+k,x) for k,x in w.items()]) for u,w in zip(a34,a35)])
    if c[4] and c[5]:
        A=arrow(L,E2,nu2,4,6,V[4]); Bb=arrow(L,E2,nu2,5,6,V[5]); q=1
        if V[4] and V[5]:
            q=ratio(L,E2,nu2)
            if q is None: return None
        r[4]=rank(A+[{k:x*q%P for k,x in y.items()} for y in Bb])
    if 0 in im and im[0] and V[2]: sq&=comp0(im[0],1,2)
    if 1 in im and im[1] and V[3]: sq&=comp0(im[1],2,3)
    H=[c[i]-r[i]-(r[i-1] if i else 0) for i in range(9)]
    return H,c,sq
if __name__=='__main__':
    import bundle_direct as bcoh
    ok=True; t0=time.time()
    # against the direct computation with V tensor Lambda u
    for name,L,VR in (('1',(0,)*5,bcoh.TRIV),('10',(2,0,0,0,0),bcoh.rep10()),('16a',(1,1,1,1,-1),bcoh.rep16('s')),('16b',(1,1,1,1,1),bcoh.rep16('c'))):
        for E2 in ((1,3) if L[0]==1 else (2,4,6)):
            for nu2 in range(-16,13):
                if (nu2-L[0])%2: continue
                r,_=bcoh.coh(VR,E2,nu2)
                if r and any(r[1]):
                    b=coh(L,E2,nu2)
                    if b is None: print("no ratio",name,E2/2,nu2/2); continue
                    good=b[0]==r[0] and b[2]; ok&=good
                    if not good: print("DIFF",name,"E",E2/2,"nu",nu2/2,"direct",r[0],"BGG",b)
    print("BGG complex against direct cochains: all equal",ok,f"{time.time()-t0:.0f}s")
