"""Checks of the slot-function lemma of sec. 3 (variable omega=1+2t, s=t+t^2, theta_s=s d/ds) and of the hand
computations for the three exceptional families.  Exact arithmetic (sympy / Fractions).  Reads no data."""
import sympy as sp, itertools, random
from fractions import Fraction as Fr
t,k=sp.symbols('t k'); w=1+2*t; s=t+t**2
th=lambda f: sp.together(s/w*sp.diff(f,t)*1)                     # s d/ds = t(1+t)/(1+2t) d/dt
z=lambda f: sp.simplify(sp.together(f))==0
bad=0
# (a) first corrections: closed forms in omega, and membership in span{omega^i}
for m in range(1,9):
    eta=1/w; dt=lambda f: t*sp.diff(f,t)
    X=-sp.Rational(1,2)*t*(dt(eta*t**m)+eta*t**m)*(1+t)/w                 # x slot, T..y_m T (c=1)
    bad+=not z(X+sp.Rational(1,2)*s*t**m*(m/w**2+1/w**3))
    G=eta*t*(sp.Rational(1,6)*dt(eta*t**m)+sp.Rational(1,3)*eta*t**m)     # S slot
    bad+=not z(G-sp.Rational(1,6)*t**(m+1)*((m+1)/w**2+1/w**3))
    W=sp.symbols('W')
    for N,d in ((((W-1)/2)**m*(m*W+1),m-1),(((W-1)/2)**(m+1)*((m+1)*W+1),m)):
        P=sp.Poly(sp.expand(N),W); bad+=P.coeff_monomial(W)!=0; bad+=P.degree()-2!=d
bad+=not z(th(s/w)-s*(1/w+1/w**3)/2); bad+=not z(th(1/w)+(1/w-1/w**3)/2)
print("(a) closed forms, no linear term in omega, theta identities: failures",bad)
# (b) ratios [s^k] s w^(2p-1) / [s^k] s w^(-1) = prod_b (b-1/2)/(b+1/2-k)
def co(a,i):                      # [s^i](1+4s)^a
    r=Fr(1)
    for j in range(i): r*=(a-j)*Fr(4)/(j+1)
    return r
bad=0
for p in range(1,8):
    for kk in range(2,30):
        r=co(Fr(2*p-1,2),kk-1)/co(Fr(-1,2),kk-1); e=Fr(1)
        for b in range(1,p+1): e*=Fr(2*b-1,2)/(b+Fr(1,2)-kk)
        bad+=r!=e
print("(b) ratio formula: failures",bad)
# (c) so(8) characters: sum over families Gamma_{f,b}, b fixed = (8v+8s) x [b-1,0,0,0]   (dimensions and highest weights)
rho=(3,2,1,0)
def dim(l):
    a=[Fr(x)+r for x,r in zip(l,rho)]; n=d=Fr(1)
    for i in range(4):
        for j in range(i+1,4): n*=(a[i]**2-a[j]**2); d*=(rho[i]**2-rho[j]**2)
    return n/d
h=Fr(1,2); L4={0:(0,0,0),1:(h,h,h),2:(1,0,0),3:(h,h,-h),4:(0,0,0)}
def dom(l): return l[0]>=l[1]>=l[2]>=abs(l[3])
bad=0
for b in range(0,12):
    fam=[(b-Fr(f,2),)+L4[f] for f in range(5)]; fam=[l for l in fam if dom(l)]
    lhs=sum(dim(l) for l in fam); rhs=16*dim((b-1,0,0,0)) if b else 0
    if b==0: print("(c) b=0 families:",fam)
    else: bad+=lhs!=rhs
print("(c) dimension identity b=1..11: failures",bad)
# (d) exceptional contractions with explicit gamma matrices, T anticommuting
import numpy as np
I=np.eye(2,dtype=int); sx=np.array([[0,1],[1,0]]); sz=np.array([[1,0],[0,-1]]); ep=np.array([[0,1],[-1,0]])
K=lambda *a: __import__('functools').reduce(np.kron,a)
g=[K(ep,ep,ep),K(I,sx,ep),K(I,sz,ep),K(sx,ep,I),K(sz,ep,I),K(ep,I,sx),K(ep,I,sz),K(I,I,I)]      # 8x8 real, g_i g_j^T+g_j g_i^T=2 delta
ok=all((g[i]@g[j].T+g[j]@g[i].T==2*(i==j)*np.eye(8)).all() for i in range(8) for j in range(8)); print("(d) gamma algebra",ok)
from collections import defaultdict
def mul(a,b):
    o=defaultdict(int)
    for x,c in a.items():
        for y,e in b.items():
            if x&y: continue
            sg=0; yy=y
            for i in range(8):
                if y>>i&1: sg+=bin(x>>(i+1)).count('1')
            o[x|y]+=c*e*(-1)**sg
    return {a_:c for a_,c in o.items() if c}
def add(a,b,c=1):
    o=defaultdict(int,a)
    for x,e in b.items(): o[x]+=c*e
    return {x:e for x,e in o.items() if e}
def lin(M,v):                      # matrix (numbers) times vector of Grassmann elements
    return [__import__('functools').reduce(lambda A,j: add(A,{x:int(M[i][j])*e for x,e in v[j].items()} if M[i][j] else {}),range(len(v)),{}) for i in range(len(M))]
def dot(a,b):
    o={}
    for x,y in zip(a,b): o=add(o,mul(x,y))
    return o
T=[{1<<i:1} for i in range(8)]                                          # T in 8_c; g_i : 8_c -> 8_s  (index: s,c)
v=[3,4,0,0,5,0,0,0]; vi=[0,0,5,0,0,0,0,0]                                # v = Re + i Im, null: use Gaussian pair by hand
class C(complex): pass
# exact complex arithmetic: v=(3,4,5i,0,...)
v=[3,4,5j,0,0,0,0,0]
def linc(M,x): return lin(M,x) if False else [__import__('functools').reduce(lambda A,j: add(A,{q:M[i][j]*e for q,e in x[j].items()} if M[i][j]!=0 else {}),range(len(x)),{}) for i in range(len(M))]
sl=lambda u: sum(u[i]*g[i] for i in range(8))                            # number vector -> 8_c->8_s
def slG(U,x,tr=False):                                                    # Grassmann-even vector U^i acting on spinor x
    out=[{} for _ in range(8)]
    for i in range(8):
        M=g[i].T if tr else g[i]
        y=linc(M,x)
        for a in range(8): out[a]=add(out[a],mul(U[i],y[a]))
    return out
vT=linc(sl(v),T); P=[]                                                    # (Pv)^i = T gamma^i vslash T
Pv=[dot(linc(g[i],T),vT) for i in range(8)]
PvT=slG(Pv,T)                                                             # (Pv)slash T
z0=lambda a: all(abs(e)<1e-9 for e in a.values())
prop=lambda A,B,r: all(z0(add(x,y,-r)) for x,y in zip(A,B))
print("    v^2=0",sum(x*x for x in v)==0,"; leads cancel (8c,1):",all(z0(x) for x in linc(sl(v).T,vT)),z0(dot(vT,vT)))
I1=[{x:e/2 for x,e in y.items()} for y in slG(Pv,vT,True)]; I2=[{x:e/6 for x,e in y.items()} for y in linc(sl(v).T,PvT)]
print("    8c: I1=-3 I2",prop(I1,I2,-3),"nonzero",any(not z0(x) for x in I2))
J1=dot(PvT,vT); J2=dot(vT,PvT); print("    1: I1=-I2",z0(add(J1,J2)),"nonzero",not z0(J1))
def g2(i,j): return (g[i]@g[j].T-g[j]@g[i].T)/2                           # gamma^{ij} on 8_s
def vec(U,a,b):                                                           # U_i a gamma^{ij} b
    out=[]
    for j in range(8):
        o={}
        for i in range(8):
            if i!=j: o=add(o,mul(U[i],dot(a,linc(g2(i,j),b))))
        out.append(o)
    return out
Vv=[{0:x} if x else {} for x in v]
lead=vec(Vv,vT,vT); A1=[{x:e/2 for x,e in y.items()} for y in vec(Pv,vT,vT)]; A2=[{x:e/6 for x,e in y.items()} for y in vec(Vv,PvT,vT)]; A3=[{x:e/6 for x,e in y.items()} for y in vec(Vv,vT,PvT)]
print("    8v: lead cancels",all(z0(x) for x in lead),"I1=-6 I2",prop(A1,A2,-6),"I3=I2",prop(A3,A2,1),"nonzero",any(not z0(x) for x in A2))
