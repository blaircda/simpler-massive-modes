"""Lemma 6.1 on the reduced model, from the printed formulas (Qred1),(Qred2) and the printed kappa'', mu''.  Fields are power series in t with
coefficients in (polynomials in even modes) x (Grassmann in odd modes); kappa, mu: random numbers mod P.  Q^2 is compared on every field, modes<=4.
Also: which kappa-components preserve the ideal I (weights/g bookkeeping of sec. 6.1)."""
import random
P=(1<<31)-1; T=5; rnd=random.Random(5)
def norm(o):
    o=list(o); sg=1
    for i in range(1,len(o)):
        j=i
        while j and o[j-1]>o[j]: o[j-1],o[j]=o[j],o[j-1]; sg=-sg; j-=1
    if any(o[i]==o[i+1] for i in range(len(o)-1)): return 0,None
    return sg,tuple(o)
def add(a,b,c=1):
    r=dict(a)
    for k,v in b.items():
        r[k]=(r.get(k,0)+c*v)%P
        if not r[k]: del r[k]
    return r
def mul(a,b):
    r={}
    for (e1,o1),c1 in a.items():
        for (e2,o2),c2 in b.items():
            s,o=norm(o1+o2)
            if s: k=(tuple(sorted(e1+e2)),o); r[k]=(r.get(k,0)+s*c1*c2)%P
    return {k:v for k,v in r.items() if v}
class Ser(list): pass
Z=lambda:Ser({} for _ in range(T+1))
def sadd(a,b,c=1): return Ser(add(x,y,c) for x,y in zip(a,b))
def smul(a,b):
    r=Z()
    for i in range(T+1):
        for j in range(T+1-i): r[i+j]=add(r[i+j],mul(a[i],b[j]))
    return r
def d(a): return Ser({k:v*n%P for k,v in x.items()} for n,x in enumerate(a))
def scal(a,c): return Ser({k:v*c%P for k,v in x.items() if v*c%P} for x in a)
def fld(name,odd): return Ser([{}]+[{(((),((name,n),)) if odd else (((name,n),),())):1} for n in range(1,T+1)])
def num(): return Ser({((),()):rnd.randrange(1,P)} for _ in range(T+1))
x=[fld(('x',i),0) for i in range(3)]; X={4:fld(('x',3),0),5:fld(('x',4),0)}
psi={B:[fld(('p',i,B),1) for i in range(3)] for B in (4,5)}; rho=[fld(('r',i),1) for i in range(3)]
kap={B:[num() for _ in range(3)] for B in (4,5)}; mu=num()
eps={(4,5):1,(5,4):-1}
def cross(a,b): return [sadd(smul(a[(i+1)%3],b[(i+2)%3]),smul(a[(i+2)%3],b[(i+1)%3]),-1) for i in range(3)]
def dot(a,b):
    r=Z()
    for p,q in zip(a,b): r=sadd(r,smul(p,q))
    return r
def lc(i,j,l): return {(0,1,2):1,(1,2,0):1,(2,0,1):1,(0,2,1):-1,(2,1,0):-1,(1,0,2):-1}.get((i,j,l),0)
def Qimages(kap,mu,order=1):      # order=-1: odd parameters standing to the left of d psi, d rho in (Qred2)
    Q={}
    Qpsi={B:cross(x,kap[B]) for B in (4,5)}
    Qrho=[sadd(sadd(smul(mu,x[i]),smul(X[4],kap[4][i]),-1),smul(X[5],kap[5][i]),-1) for i in range(3)]
    for B in (4,5):
        for i in range(3): Q[('p',i,B)]=Qpsi[B][i]
    for i in range(3): Q[('r',i)]=Qrho[i]
    for l in range(3):
        r=Z()
        for (B,C),s in eps.items():
            for i in range(3):
                for j in range(3):
                    if lc(i,j,l): r=sadd(r,smul(d(psi[B][i]),Qpsi[C][j]),2*order*s*lc(i,j,l))
        Q[('x',l)]=r
    for B in (4,5):
        r=Z()
        for C in (4,5):
            if (B,C) in eps: r=sadd(r,sadd(dot([d(p) for p in psi[C]],Qrho),dot([d(p) for p in rho],Qpsi[C])),2*order*eps[(B,C)])
        Q[('x',B-1)]=r
    return Q
def apply(Q,poly):                       # odd derivation
    r={}
    for (e,o),c in poly.items():
        for i,g in enumerate(e):
            r=add(r,mul(mul(Q[g[0]][g[1]],{(e[:i]+e[i+1:],()):1}),{((),o):1}),c)
        for i,g in enumerate(o):
            r=add(r,mul({(e,o[:i]):1},mul(Q[g[0]][g[1]],{((),o[i+1:]):1})),c*(-1)**i)
    return r
Q=Qimages(kap,mu); xi=dot(x,cross(kap[4],kap[5]))
a=Z()
for (B,C),s in eps.items(): a=sadd(a,dot([d(p) for p in psi[B]],kap[C]),s)
k45=cross(kap[4],kap[5]); kpp={}
for D in (4,5):
    cr=cross([d(p) for p in psi[D]],k45); kpp[D]=[scal(sadd(smul(a,kap[D][i]),cr[i],-1),2) for i in range(3)]
mpp=scal(sadd(smul(a,mu),dot([d(p) for p in rho],k45),-1),2)
Q2=Qimages(kpp,mpp); Q3=Qimages(kpp,mpp,-1)
F={('x',i):x[i] for i in range(3)}; F[('x',3)]=X[4]; F[('x',4)]=X[5]
for B in (4,5):
    for i in range(3): F[('p',i,B)]=psi[B][i]
for i in range(3): F[('r',i)]=rho[i]
for lab,QQ in (("kappa'' to the right of d psi, as printed",Q2),("kappa'' to the left of d psi",Q3)):
    out=[]
    for name,f in F.items():
        bad=0
        for n in range(1,T):
            lie=d(smul(xi,f))[n] if name[0]=='x' else smul(xi,d(f))[n]
            bad+=add(apply(Q,Q[name][n]),add({k:2*v%P for k,v in lie.items()},QQ[name][n]),-1)!={}
        if bad: out.append(name)
    print("Q^2 = 2 L_xi + Q_{kappa''}, modes<=%d,"%(T-1),lab,": fails on",out or "nothing")
