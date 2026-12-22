# so(10) relations of the explicit vector fields, on random monomials. Checks: [e_top, F] = h-type, and F vs so(8): [E_{(e2..)} , F] ; plus F's 'square' consistency via [F, F'] = 0 with F'=[lower,F]
import random
from kappa_module import *
def lowering(k):
    ym,em=RM[k]   # transpose-like: build lowering root -(e_a+sb e_b)
    (a,b,sb)=[(0,1,-1),(1,2,-1),(2,3,-1),(2,3,1)][k]
    y={vec(a,1):[(vec(b,-sb),1)], vec(b,sb):[(vec(a,-1),-1)]}
    e={}
    for s in KETS:
        r=comp([(a,False),(b,sb==-1)],s)
        if r: e.setdefault(r[0],[]).append((s,r[1]))
    return y,e
def lin(ym,em):
    return (lambda g:[((('y',g[1],w),),(),c) for w,c in ym.get(g[2],[])], lambda g:[((),(('e',g[1],s),),c) for s,c in em.get(g[2],[])])
def act(poly,op):
    out={}
    for m,v in poly.items():
        for k,c in apply(m,*op).items(): out[k]=(out.get(k,0)+v*c)%P
    return {k:v for k,v in out.items() if v}
def sub(a,b):
    o=dict(a)
    for k,v in b.items(): o[k]=(o.get(k,0)-v)%P
    return {k:v for k,v in o.items() if v}
random.seed(1)
def rnd(b,f):
    ys=tuple(('y',random.randint(1,4),random.choice(V)) for _ in range(b)); es=set()
    while len(es)<f: es.add(('e',random.randint(1,4),random.choice(KETS)))
    return canon(ys,tuple(es))[0]
for c in (0,777):
    dy,de=F_ops(c,True); bad=0; bad2=0; bad3=0; nz=0
    L0=lin(*lowering(0))
    for t in range(60):
        b,f=random.choice([(1,0),(0,1),(1,1),(2,1),(1,2),(0,2)]); m=rnd(b,f); N2=random.choice([0,2,4,6])+f%2
        v={m:1}
        # so(8) raising must commute with F (b = highest weight)
        for k in range(4):
            R=raise_ops(k)
            if sub(act(Fpoly(v,dy,de,N2),R),Fpoly(act(v,R),dy,de,N2)): bad+=1
        # G=[L0,F] = +-f_{b'}, must commute with F
        G=lambda w,N: sub(act(Fpoly(w,dy,de,N),L0),Fpoly(act(w,L0),dy,de,N))
        r=sub(Fpoly(G(v,N2),dy,de,N2-2),G(Fpoly(v,dy,de,N2),N2-2))
        if r: bad2+=1
        # e_top = d/dx_1^(top) * phi : [e,F] v = (N' - l2) v up to sign for weight vectors
        def e(w):
            out={}
            for (ys,es),v0 in w.items():
                g=('y',1,TOP); n=ys.count(g)
                if n:
                    i=ys.index(g); k=(ys[:i]+ys[i+1:],es); out[k]=(out.get(k,0)+v0*n)%P
            return {k:x for k,x in out.items() if x}
        lhs=sub(e(Fpoly(v,dy,de,N2)),Fpoly(e(v),dy,de,N2+2))
        wt=sum(g[2][0] for g in m[0])-sum(g[2][0] for g in m[1])
        h=(N2-wt)//2 if (N2-wt)%2==0 else None
        rhs={m:h%P} if h%P else {}
        if sub(lhs,rhs): bad3+=1
        nz+=1
    print("c=",c,"tests",nz,"so8-raise commutator failures",bad,"[f,f'] failures",bad2,"[e,f]=h failures",bad3)
