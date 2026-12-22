"""PROOF_HOOK.md sec. 4, exact checks (rational arithmetic).
 1. The free Lie superalgebra on nabla_i (even), chi^B (odd) has odd derivations D^{iB} with
      D^{jB} nabla_i = -delta_i^j chi^B,  D^{iB} chi^C = k eps^{BC} eps^{ijl}[nabla_j,nabla_l],  {D^{iB},D^{jC}} = ad( 2k eps^{BC} eps^{ijl} nabla_l )
    on generators, and the DDD Jacobi identity.  Control: opposite sign of k in the last formula fails.
(The leading-term construction itself is tested in hook_holonomy.py.)
Usage: hook_algebra.py"""
from fractions import Fraction as F
from collections import defaultdict
import itertools
E3={(0,1,2):1,(1,2,0):1,(2,0,1):1,(0,2,1):-1,(2,1,0):-1,(1,0,2):-1}; e3=lambda i,j,k:E3.get((i,j,k),0); e2=lambda B,C:0 if B==C else (1 if B==0 else -1)
k=F(1)
# free associative superalgebra: words in letters 0,1,2 (nabla), 3,4 (chi)
par=lambda w:sum(1 for a in w if a>2)%2
def add(o,p,c=1):
    for w,v in p.items():
        o[w]=o.get(w,0)+c*v
        if o[w]==0: del o[w]
    return o
def mul(p,q):
    o={}
    for a,x in p.items():
        for b,y in q.items(): add(o,{a+b:x*y})
    return o
g=lambda a:{(a,):F(1)}
def comm(p,q,sg): return add(mul(p,q),mul(q,p),-sg)          # pq - sg qp
def Dgen(i,B,a):
    if a<3: return {(3+B,):F(-1)} if a==i else {}
    o={}
    for j in range(3):
        for l in range(3):
            c=k*e2(B,a-3)*e3(i,j,l)
            if c: add(o,comm(g(j),g(l),1),c)
    return o
def D(i,B,p):
    o={}
    for w,v in p.items():
        s=1
        for t,a in enumerate(w):
            add(o,mul(mul({w[:t]:F(1)},Dgen(i,B,a)),{w[t+1:]:F(1)}),v*s)
            if a>2: s=-s
    return o
def test(sign):
    bad=0
    for i,B,j,C,a in itertools.product(range(3),range(2),range(3),range(2),range(5)):
        l=add(D(i,B,D(j,C,g(a))),D(j,C,D(i,B,g(a)))); r={}
        for m in range(3):
            c=sign*2*k*e2(B,C)*e3(i,j,m)
            if c: add(r,comm(g(m),g(a),1),c)
        bad+=l!=r
    return bad
jac=0
for t in itertools.product(range(3),range(2),repeat=3):
    i,B,j,C,l,H=t; v=[0,0]                      # [ {D^iB,D^jC}, D^lH ] + cyc;  [nabla_m,D^lH]=delta_m^l chi^H
    for (a,b,c,d,e,f) in ((i,B,j,C,l,H),(j,C,l,H,i,B),(l,H,i,B,j,C)): v[f]+=e2(b,d)*e3(a,c,e)
    jac+=v!=[0,0]
print("derivation identities wrong:",test(1),"of 180; control with the wrong sign:",test(-1),"; DDD Jacobi violations:",jac,"of 216")
