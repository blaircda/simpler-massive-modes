"""PROOF_HOOK.md sec. 4, exact checks (rational arithmetic).
 1. The free Lie superalgebra on nabla_i (even), chi^B (odd) has odd derivations D^{iB} with
      D^{jB} nabla_i = -delta_i^j chi^B,  D^{iB} chi^C = k eps^{BC} eps^{ijl}[nabla_j,nabla_l],  {D^{iB},D^{jC}} = ad( 2k eps^{BC} eps^{ijl} nabla_l )
    on generators, and the DDD Jacobi identity.  Control: opposite sign of k in the last formula fails.
 2. Closure of the six reduced kappas (sec. 1): Q^2 = c*(diffeomorphism xi) + (kappa'' transformation), at random integer points with dpsi, d^2 psi as Grassmann generators.
    Control: Q^2 x without the kappa'' term.   (The leading-term construction is tested in hook_holonomy.py.)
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
def closure():
    import random
    random.seed(3)
    EE={(0,1,2):1,(1,2,0):1,(2,0,1):1,(0,2,1):-1,(2,1,0):-1,(1,0,2):-1}; e2=((0,1),(-1,0))
    def add(*ts):
        o=defaultdict(int)
        for c,t in ts:
            for k,v in t.items(): o[k]+=c*v
        return {k:v for k,v in o.items() if v}
    def mul(a,b):
        o=defaultdict(int)
        for x,u in a.items():
            for y,v in b.items():
                if set(x)&set(y): continue
                z=x+y; s=(-1)**sum(z[j]>z[i] for i in range(len(z)) for j in range(i)); o[tuple(sorted(z))]+=s*u*v
        return {k:v for k,v in o.items() if v}
    K=lambda n:{():n} if n else {}
    def cross(a,b):
        r=[{} for _ in range(3)]
        for (i,j,l),s in EE.items(): r[l]=add((1,r[l]),(s,mul(a[i],b[j])))
        return r
    dot=lambda a,b:add(*[(1,mul(a[i],b[i])) for i in range(3)])
    R=lambda:[K(random.randint(-9,9)) for _ in range(3)]
    bad=ctl=0
    for trial in range(5):
        c=random.choice([1,2,-3]); x,dx=R(),R(); k=[R(),R()]; dk=[R(),R()]
        p=[[{((1,i,B),):1} for i in range(3)] for B in (0,1)]; pp=[[{((2,i,B),):1} for i in range(3)] for B in (0,1)]
        vec=lambda *ts:[add(*[(s,t[i]) for s,t in ts]) for i in range(3)]
        e=[cross(x,k[B]) for B in (0,1)]; de=[vec((1,cross(dx,k[B])),(1,cross(x,dk[B]))) for B in (0,1)]
        Qx=[{} for _ in range(3)]
        for B,C in ((0,1),(1,0)):
            t=cross(p[B],e[C]); Qx=vec((1,Qx),(c*e2[B][C],t))
        # Q^2 psi_D = Qx cross k_D
        Q2p=[cross(Qx,k[D]) for D in (0,1)]
        # Q^2 x : Q acts on dpsi -> de, passes dpsi with a sign on x
        Q2x=[{} for _ in range(3)]
        for B,C in ((0,1),(1,0)):
            Q2x=vec((1,Q2x),(c*e2[B][C],cross(de[B],e[C])),(-c*e2[B][C],cross(p[B],cross(Qx,k[C]))))
        kk=cross(k[0],k[1]); xi=dot(x,kk); dkk=vec((1,cross(dk[0],k[1])),(1,cross(k[0],dk[1]))); dxi=add((1,dot(dx,kk)),(1,dot(x,dkk)))
        S=add((1,dot(p[0],k[1])),(-1,dot(p[1],k[0])))
        k2=[vec((c,[mul(S,k[D][i]) for i in range(3)]),(-c,cross(p[D],kk))) for D in (0,1)]
        for D in (0,1): bad+=Q2p[D]!=vec((c,[mul(xi,p[D][i]) for i in range(3)]),(1,cross(x,k2[D])))
        var=[{} for _ in range(3)]
        for B,C in ((0,1),(1,0)): var=vec((1,var),(c*e2[B][C],[ {k_:v for k_,v in z.items()} for z in vec(*[(-1,t) for t in [cross(cross(x,k2[C]),p[B])]])]))
        L=vec((c,[mul(dxi,x[i]) for i in range(3)]),(c,[mul(xi,dx[i]) for i in range(3)]))
        good=[s for s in (1,-1) if Q2x==vec((1,L),(s,var))]; bad+=not good; ctl+=Q2x==L; sg=good
    return bad,ctl
b_,c_=closure(); print('closure: component identities wrong',b_,'of 15; control (kappa'+chr(39)*2+' term dropped) equal at',c_,'of 5 points')
