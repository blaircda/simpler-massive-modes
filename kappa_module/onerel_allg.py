"""PROOF_ONEREL.md sec. 5: closed formula for the pole sum in the whole sector nu=<Lambda,(1,1,1,1,-1)>, any g=w4+w5 (pole side only).
 T_g(w) = sum (-1)^p  prod_i q^(m_i(m_i+1)/2)/(q)_{m_i}  prod_B q^(j_B)/(q)_{j_B}  1/(q)_p  M(c),   sum m_i + sum j_B + p = g,   w = g S + weight(c) + sum m_i e_i + sum j_B (h-e_B)
 i.e. M(c) (g=0 invariants) times the modes of the tangent fields P^i (odd, >=1), X^B (even, >=1) minus the modes >=0 of the parameter lambda.  Multiplicities by the Weyl numerator of gl_5.
Usage: onerel_allg.py NU2 Q : against onerel_pole.mults"""
import sys,itertools
from collections import defaultdict
from functools import lru_cache
from onerel_formula import M,PERM
from onerel_pole import mults
NU2,Q=int(sys.argv[1]),int(sys.argv[2])
import numpy as np
@lru_cache(None)
def inv(j):
    s=np.zeros(Q+1,dtype=np.int64); s[0]=1
    for n in range(1,j+1):
        for d in range(n,Q+1): s[d]+=s[d-n]
    return s
def mul(a,b): return np.convolve(a,b)[:Q+1]          # entries stay far below 2^63 in the range used; checked below
@lru_cache(None)
def Mser(c):
    s=np.zeros(Q+1,dtype=np.int64)
    for k,x in M(c).items():
        if k<=Q: s[k]=x
    return s
@lru_cache(None)
def pref(m,j,p):
    s=np.zeros(Q+1,dtype=np.int64); e=sum(x*(x+1)//2 for x in m)+sum(j)
    if e<=Q: s[e]=(-1)**p
    for x in m+j+(p,): s=mul(s,inv(x))
    return s
@lru_cache(None)
def T(w):
    g=(w[3]+w[4])//2; o=np.zeros(Q+1,dtype=np.int64)
    if g<0: return o
    for t in itertools.product(range(g+1),repeat=5):
        if sum(t)>g: continue
        m,j=t[:3],t[3:]; p=g-sum(t)
        v=[w[i]+g-2*m[i]-sum(j) for i in range(3)]+[w[3]-g-sum(j)+2*j[0],w[4]-g-sum(j)+2*j[1]]
        assert v[3]+v[4]==0
        d=v[4]
        for b in range(abs(d),max(v[:3])+1):
            if (b-d)%2 or any((v[i]-b)%2 or v[i]<b for i in range(3)): continue
            c=tuple((v[i]-b)//2 for i in range(3))+((b+d)//2,(b-d)//2); o=o+mul(Mser(c),pref(m,j,p))
    assert abs(o).max()<2**50
    return o
R=mults(NU2,Q); RHO=(8,6,4,2,0); n=defaultdict(int); bad=defaultdict(int); pos=defaultdict(int)
for w in R:
    o=np.zeros(Q+1,dtype=np.int64)
    for s,p in PERM:
        v=tuple(w[i]+RHO[i]-RHO[p[i]] for i in range(5))
        if v[3]+v[4]>=0: o=o+s*T(v)
    g=(w[3]+w[4])//2; n[g]+=1; bad[g]+={i:int(x) for i,x in enumerate(o) if x}!=R[w]
print(f"nu<={NU2/2:g}, n-1<={Q}: irreps per g {dict(sorted(n.items()))}, formula wrong {dict(sorted(bad.items()))}")
