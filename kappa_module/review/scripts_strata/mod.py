"""own construction of so(10) on M (light-cone slice), from the formulas in STATUS.md sec.1 only.  Own Clifford matrices, own pairing."""
import itertools,ctypes,sys,random
import numpy as np
from functools import lru_cache
P=998244353
inv=lambda a:pow(a%P,P-2,P)
half=inv(2)
# --- Clifford algebra on 16 dims, {g(u),g(v)}=2<u,v>, basis vectors E_{a,s}, <E_{a,+},E_{a,-}>=1.  Jordan-Wigner
sz=np.array([[1,0],[0,-1]]); up=np.array([[0,1],[0,0]]); dn=up.T; I2=np.eye(2,dtype=int)
def kron(l):
    r=np.array([[1]])
    for m in l: r=np.kron(r,m)
    return r
G={}
for a in range(4):
    G[(a,1)]=2*kron([sz]*a+[up]+[I2]*(3-a)); G[(a,-1)]=kron([sz]*a+[dn]+[I2]*(3-a))
VV=[(a,s) for a in range(4) for s in (1,-1)]; mi=lambda v:(v[0],-v[1])
for u in VV:
    for v in VV: assert (G[u]@G[v]+G[v]@G[u]==2*(u==mi(v))*np.eye(16,dtype=int)).all()
SW=[tuple(1-2*((i>>(3-a))&1) for a in range(4)) for i in range(16)]    # doubled spin weights of ket i
Sidx=[i for i in range(16) if sum(x<0 for x in SW[i])%2==0]
# so(8) generator for u^v : M_{uv} acts on vectors w-> u<v,w>-v<u,w>, on spinors (1/4)[g(u),g(v)]
def spin(u,v): return (G[u]@G[v]-G[v]@G[u])    # 4 x generator
# invariant pairing on S: B(XS,S')+B(S,XS')=0
import sympy
B=np.zeros((16,16),dtype=object); un=[(i,j) for i in Sidx for j in Sidx if all(x+y==0 for x,y in zip(SW[i],SW[j]))]
rows=[]
for u in VV:
    for v in VV:
        if u<v and u!=mi(v):
            X=spin(u,v)
            for i in Sidx:
                for j in Sidx:
                    r=[0]*len(un)
                    for t,(a,b) in enumerate(un):   # B[a,b]: sum X[a,i]B[a,b] d(b,j) + B[a,b] d(a,i) X[b,j]
                        r[t]=int(X[a,i]*(b==j)+(a==i)*X[b,j])
                    if any(r): rows.append(r)
ns=sympy.Matrix(rows).nullspace(); assert len(ns)==1
nsv=ns[0]; den=sympy.ilcm(*[x.q for x in nsv])
for t,(a,b) in enumerate(un): B[a,b]=int(nsv[t]*den)
assert (B==B.T).all()
# generators: ('x',n,v) coefficient of E_v in x_n ; ('S',l,i). monomial: (N2, xs sorted tuple, Ss sorted tuple). phi^N with N2=2N as bookkeeping
def norm(xs,ss):
    ss=list(ss); sg=1
    for i in range(1,len(ss)):
        j=i
        while j>0 and ss[j-1]>ss[j]: ss[j-1],ss[j]=ss[j],ss[j-1]; sg=-sg; j-=1
        if j>0 and ss[j-1]==ss[j]: return None
    for i in range(len(ss)-1):
        if ss[i]==ss[i+1]: return None
    return sg,tuple(sorted(xs)),tuple(ss)
CC=7   # the constant c
MX=30
@lru_cache(None)
def f_on(b,g,lo,c):
    """f_b on generator g; list of (coef, dN(phi power), xs, ss).  lo=1: with x_1; lo=2: x_1=0"""
    out=[]; k,n,t=g; mb=mi(b)          # b.x = x^{-b}
    if k=='x':
        if t==b:                       # b (x.x)/(2 phi t): [t^{n+1}] sum_a x^{a+}x^{a-}
            for r in range(lo,n+2-lo):
                for a in range(4): out.append((1,-1,((r,(a,1)),(n+1-r,(a,-1))),()))
        for j in range(1,n):           # d(xi x), xi_j=-(b.x_{j+1})/(j+1)
            if n-j>=lo: out.append((-n*inv(j+1),-1,((j+1,mb),(n-j,t)),()))
        if c:
            K=G[b]@G[mi(t)]
            for l in range(1,n):
                for i in Sidx:
                    for q in Sidx:
                        # B(S, K dS)= sum B[i,m]K[m,q] S_l^i (n-l) S_{n-l}^q
                        co=sum(int(B[i,m])*int(K[m,q]) for m in Sidx if B[i,m] and K[m,q])
                        if co: out.append((c*co*(n-l),0,(),((l,i),(n-l,q))))
    else:
        Kb=G[b]
        for r in range(lo,n+1):        # -(xslash bslash S)/(2 phi t)
            l=n+1-r
            if l<1: continue
            for v in VV:
                K=G[v]@Kb
                for q in Sidx:
                    if K[t,q]: out.append((-half*int(K[t,q]),-1,((r,v),),((l,q),)))
        for j in range(1,n): out.append((-(n-j)*inv(j+1),-1,((j+1,mb),),((n-j,t),)))
    return tuple((co%P,d,xs,ss) for co,d,xs,ss in out)
def deriv(poly,on,phi=None):
    """poly: dict (N,xs,ss)->c (N: power of phi, integer or half-integer doubled? use N2)"""
    o={}
    for (N2,xs,ss),c in poly.items():
        if phi and N2:                 # f phi = sum x_1: phi^M, M = N2/2
            for co,xsn in phi: 
                r=(N2-2,tuple(sorted(xs+xsn)),ss); o[r]=(o.get(r,0)+c*co*N2%P*half)%P
        seen=set()
        for i,(n,v) in enumerate(xs):
            if (n,v) in seen: continue
            seen.add((n,v)); m=xs.count((n,v)); rest=xs[:i]+xs[i+1:]
            for co,d,xn,sn in on(('x',n,v)):
                r=norm(rest+xn,sn+ss)
                if r: key=(N2+2*d,r[1],r[2]); o[key]=(o.get(key,0)+c*co*m*r[0])%P
        for i,(l,q) in enumerate(ss):
            for co,d,xn,sn in on(('S',l,q)):
                r=norm(xs+xn,ss[:i]+sn+ss[i+1:])
                if r: key=(N2+2*d,r[1],r[2]); o[key]=(o.get(key,0)+c*co*r[0])%P
    return {k:v for k,v in o.items() if v}
def fop(b,lo=1,c=CC): return lambda p: deriv(p,lambda g:f_on(b,g,lo,c),[(1,((1,mi(b)),))] if lo==1 else None)
@lru_cache(None)
def rot_on(u,v,g):
    k,n,t=g; out=[]
    if k=='x':    # delta x = u<v,x>-v<u,x> : component t
        if t==u: out.append((1,0,((n,mi(v)),),()))
        if t==v: out.append((P-1,0,((n,mi(u)),),()))
    else:
        X=spin(u,v)
        for q in Sidx:
            if X[t,q]: out.append((int(X[t,q])*inv(4)%P,0,(),((n,q),)))
    return tuple(out)
def rot(u,v): return lambda p: deriv(p,lambda g:rot_on(u,v,g))
def eop(a):     # phi d/dx_1^a : on functions x_1^t -> phi delta
    return lambda p: deriv(p,lambda g:((1,1,(),()),) if g==('x',1,a) else ())
def add(p,q,s=1):
    o=dict(p)
    for k,v in q.items(): o[k]=(o.get(k,0)+s*v)%P
    return {k:v for k,v in o.items() if v}
if __name__=='__main__':
    random.seed(11); bad=[0]*4; cnt=0
    for t in range(120):
        nx=random.randrange(0,3); nsn=random.randrange(0,4); xs=[(random.randrange(1,5),random.choice(VV)) for _ in range(nx)]; ss=[(random.randrange(1,5),random.choice(Sidx)) for _ in range(nsn)]
        r=norm(tuple(xs),tuple(ss))
        if not r: continue
        # phi power: total phi-exponent M=N'+f/2..., M must satisfy: charge; here any integer M is allowed
        x={(2*random.randrange(-2,4),r[1],r[2]):1}; b1,b2=random.sample(VV,2); cnt+=1
        F1,F2=fop(b1),fop(b2); bad[0]+=bool(add(F1(F2(x)),F2(F1(x)),-1))
        # [e_a,f_b] = rotation + phi-charge
        a=random.choice(VV); E=eop(a); y=add(E(F1(x)),F1(E(x)),-1)
        bad[1]+=0
        R=rot(*random.sample([v for v in VV],2)) 
        for k,v in y.items(): pass
        # test: [ [e_a,f_b], e_c ] is in span of e's : apply to x and compare with -(...) handled below
        bad[2]+=bool(add(E(eop(b2)(x)),eop(b2)(E(x)),-1))
    print("random monomials",cnt,"[f,f]!=0:",bad[0],"[e,e]!=0:",bad[2])
    # c scan : [f,f] on generators
    for c in (0,1,7,CC):
        ok=True
        for n in range(1,6):
            for b1,b2 in itertools.combinations(VV,2):
                for g in [('x',n,v) for v in VV]+[('S',n,i) for i in Sidx]:
                    x={(0,((n,g[2]),),()):1} if g[0]=='x' else {(0,(),((n,g[2]),)):1}
                    A,Bb=fop(b1,1,c),fop(b2,1,c)
                    if add(A(Bb(x)),Bb(A(x)),-1): ok=False;break
        print("c",c,"[f_b,f_b']=0 on all generators to mode 5:",ok,flush=True)
    # full so(10): [e_a,f_b] acts as a rotation + b.a * N ; check [[e_a,f_b],e_c] and [[e_a,f_b],f_c] stay in span(e), span(f), and N-charge = phi power - f/2
    rng=random.Random(5); bad=0; tot=0
    def rm():
        while True:
            xs=tuple((rng.randrange(1,5),rng.choice(VV)) for _ in range(rng.randrange(0,3))); ss=tuple((rng.randrange(1,4),rng.choice(Sidx)) for _ in range(rng.randrange(0,3)))
            r=norm(xs,ss)
            if r: return {(2*rng.randrange(-2,3),r[1],r[2]):1}
    def scal(p,c): return {k:v*c%P for k,v in p.items() if v*c%P}
    for t in range(60):
        a,b=rng.choice(VV),rng.choice(VV); x=rm(); E,F=eop(a),fop(b); y=add(E(F(x)),F(E(x)),-1)
        # expected: E_{a}: phi d/dx_1^a (coefficient of E_a) , i.e. translation x_1 -> x_1+phi E_a. f_b: rotation b. expect <E_a,b> N + rot(E_a? ,b)
        N=lambda p:{k:v*((k[0]-len(k[2]))*half)%P for k,v in p.items() if (k[0]-len(k[2]))%P}
        best=None
        for s1 in (1,-1):
            for s2 in (1,-1,0):
                z=scal(rot(a,b)(x),s1) if a!=b else {}
                w=add(z,scal(N(x),s2)) if a==mi(b) else z
                if add(y,w,-1)=={}: best=(s1,s2)
        tot+=1; bad+=best is None
    print("[e_a,f_b] = +-rot(a,b) +- <a,b>N on",tot,"random monomials, failures",bad)
