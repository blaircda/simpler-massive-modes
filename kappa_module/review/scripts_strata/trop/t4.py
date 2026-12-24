"""Monomial degenerations of f_k on the isotropic P^3: weights r(type,mode) with every term of f_k of degree >=0; keep degree-0 terms.  Extreme choices by random LP.  Which keep H^1_*(P^3)=0 for E>=3/2?"""
import sys,random,time
import numpy as np
from scipy.optimize import linprog
import p3lib as L
from p3lib import *
from kappa_module import KETS,neg
def ty(g):
    if g[0]=='y':
        a=[i for i in range(4) if g[2][i]][0]; s=g[2][a]>0
        return ('q' if s else 'Q') if a<3 else ('z' if s else 'Z')
    w=neg(g[2]); n=sum(x>0 for x in w[:3]); return {3:'o',2:'s',1:'t',0:'O'}[n]      # o=sigma(+++), s=(++-), t=(+--), O=(---)
KILL={sys.argv[4][i:i+2] for i in range(0,len(sys.argv[4]),2)} if len(sys.argv)>4 else set()
EM=int(sys.argv[1]); TB=float(sys.argv[2]); random.seed(int(sys.argv[3])); EMIN=int(sys.argv[5]) if len(sys.argv)>5 else 3
gens=[('y',n,w) for n in range(2,EM//2+2) for w in km.V]+[('e',l,s) for l in range(1,(EM+1)//2+1) for s in KETS]
gens=[g for g in gens if ty(g)+str(g[1]) not in KILL]
m0=L.monos; L.monos=lambda D,p,w:[m for m in m0(D,p,w) if not any(ty(x)+str(x[1]) in KILL for x in m[0]+m[1])]
var={}
def v(g): return var.setdefault((ty(g),g[1]),len(var))
terms=set()
for g in gens: v(g)
for k in range(3):
    dy,de=bd.FB[bd.IX[vec(k,1)]]
    for g in gens:
        for ny,ne,c in (dy if g[0]=='y' else de)(g):
            if c%P and not(len(ne)==2 and ne[0]==ne[1]) and not any(ty(x)+str(x[1]) in KILL for x in ny+ne): terms.add((v(g),tuple(sorted((v(ny[0]) if len(ny)>0 else -1,)+tuple(v(x) for x in ny[1:])+tuple(v(x) for x in ne)))) if False else (v(g),tuple(sorted(v(x) for x in ny+ne))))
terms=sorted(terms); nv=len(var); names=[None]*nv
for (t,n),i in var.items(): names[i]=f"{t}{n}"
A=np.zeros((len(terms),nv))
for j,(a,bs) in enumerate(terms):
    A[j,a]-=1
    for x in bs: A[j,x]+=1
OR=[tuple(bd.FB[bd.IX[vec(k,1)]]) for k in range(2)]
def filt(r):
    def wrap(fn):
        @lru_cache(None)
        def g2(g):
            return [(ny,ne,c) for ny,ne,c in fn(g) if not any(ty(x)+str(x[1]) in KILL for x in ny+ne) and abs(sum(r[v(x)] for x in ny+ne)-r[v(g)])<1e-7]
        return g2
    return [(wrap(dy),wrap(de)) for dy,de in OR]
def show(r):
    d=A@r; kept=[names[a]+"->"+names[b[0]]+names[b[1]] for (a,b),x in zip(terms,d) if abs(x)<1e-7]; return kept
print("variables",nv,"terms",len(terms))

t0=time.time()
def test(name,r):
    d=A@r; print(name,"min degree of a term",d.min(),"dropped",int((abs(d)>1e-7).sum()),"of",len(terms),"terms:",[names[a]+"->"+names[b[0]]+names[b[1]] for (a,b),x in zip(terms,d) if abs(x)>1e-7][:8],flush=True)
    setF(*filt(r)); 
    for e in range(EMIN,EM+1):
        setE(e); b=h1(); print("   E",e/2,"H1 fails:",b if not isinstance(b,(list,tuple)) else len(b),f"{time.time()-t0:.0f}s",flush=True)
        if b: break
r=np.zeros(nv); test("no degeneration",r)
r=np.zeros(nv); r[names.index("O1")]=1; test("O1 weight 1",r)
