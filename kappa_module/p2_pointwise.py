"""Explicit singlet invariant at h=D-2N=3,4: solution of the exact rows (p2_theorem.py conventions, closed form for F_xx) against
the kernel vector of the module (kappa_module, mod p).  Compared: coefficients of x_a.x_b relative to each other, of S_a.S_b relative
to each other, and the xx/SS ratio up to one constant that must not depend on N or h (normalisation of c and of the 8s pairing).
Reads no data.  Usage: p2_pointwise.py N2 h"""
import sys
from fractions import Fraction as Q
import kappa_module as km
from p2_theorem import F0,G0,X,W,f,g,ym,mono
P=km.P; N2,h=int(sys.argv[1]),int(sys.argv[2]); D2=2*N2+2*h; D=D2//2; R=D-N2//2-1; lam=(0,0,0,0)
red=lambda x:(x.numerator*pow(x.denominator%P,P-2,P))%P
# closed form F_xx: a_k = kappa^(h==3) prod_p (k-p-1/2)(D-k-p-1/2)/prod_{i!=k}(k-i), middle points only; F_xx=a_k/(f0 f0)
Px,Jx=(R-2)//2,(R-1)//2; I=range(Jx+1,D-Jx); a={}
for k in range(2,D-1):
    v=Q(0)
    if k in I:
        v=Q(1) if h==4 else k-Q(D,2)
        for p in range(1,Px+1): v*=(k-p-Q(1,2))*(D-k-p-Q(1,2))
        for i in I: v=v/(k-i) if i!=k else v
    a[k]=v
Fx={k:a[k]/(F0[k]*F0[D-k]) for k in a}                     # ordered-pair coefficient
print("F_xx kills all y rows:",all(sum(a[k]*X(ym(m),k)/F0[k] for k in a)==0 for m in range(3,R)))
# F_SS: solve the S rows and the T^4 row
ks=range(1,D-1); un=[k for k in ks if 2*k<D-1]; eq=[]
bk=lambda w:[G0[k]*G0[D-1-k]*(w(k)-w(D-1-k)) for k in un]   # antisymmetric F_SS, ordered sum of F_SS g0 g0 w(k1)
for l in range(1,R-1): eq.append((bk(lambda k:W(mono(l),k)/G0[k]), sum(a[k]*X(mono(l+1,l),k)/F0[k] for k in a)))
H=lambda k: X(f[1],k)*X(f[1],D-k)/(F0[k]*F0[D-k])-X(f[2],k)/F0[k]-X(f[2],D-k)/F0[D-k]
eq.append(([2*x for x in bk(lambda k:W(g[1],k)/G0[k])], -sum(a[k]*H(k) for k in a)))
M=[r+[c] for r,c in eq]; r=0; piv=[]
for c in range(len(un)):
    q=next((i for i in range(r,len(M)) if M[i][c]),None)
    if q is None: continue
    M[r],M[q]=M[q],M[r]; iv=1/M[r][c]; M[r]=[x*iv for x in M[r]]
    for i in range(len(M)):
        if i!=r and M[i][c]: t=M[i][c]; M[i]=[x-t*y for x,y in zip(M[i],M[r])]
    piv.append(c); r+=1
print("linear system for F_SS: equations",len(eq),"unknowns",len(un),"rank",r,"consistent:",all(m[-1]==0 for m in M[r:]))
FS={un[c]:M[i][-1] for i,c in enumerate(piv)}
# module kernel
B=km.monos(D2,2,lam); Rw=[]
for q in range(4): o=km.raise_ops(q); Rw+=km.build(B,[km.apply(m,*o) for m in B])
p=N2//2+1; dy,de=km.F_ops(777,p>1); pl=[{m:1} for m in B]
for q in range(p): pl=[km.Fpoly(x,dy,de,N2-2*q) for x in pl]
piv={}
for rw in Rw+km.build(B,pl):
    rw={k:v%P for k,v in rw.items() if v%P}
    while rw:
        c=min(rw)
        if c not in piv: iv=pow(rw[c],P-2,P); piv[c]={k:v*iv%P for k,v in rw.items()}; break
        t=rw[c]
        for k,v in piv[c].items():
            x=(rw.get(k,0)-t*v)%P
            if x: rw[k]=x
            else: rw.pop(k,None)
free=[c for c in range(len(B)) if c not in piv]; assert len(free)==1
v=[0]*len(B); v[free[0]]=1
for c in sorted(piv,reverse=True): v[c]=-sum(x*v[k] for k,x in piv[c].items() if k!=c)%P
# read off one fixed weight pattern: x_a^{(mu)} x_b^{(-mu)} with mu=+e1 on the smaller mode; S likewise with a fixed ket
mu=km.vec(0,1); mm=km.vec(0,-1); s0=km.KETS[0]; ms=km.neg(s0); mx={};mS={}
for c,(ys,es) in enumerate(B):
    if len(ys)==2 and ys[0][1]<=ys[1][1] and {ys[0][2],ys[1][2]}=={mu,mm}:
        if ys[0][1]==ys[1][1] or ys[0][2]==mu: mx[ys[0][1]]=v[c]
    if len(es)==2 and es[0][2]==s0 and es[1][2]==ms and es[0][1]<es[1][1]: mS[es[0][1]]=v[c]
# x_a.x_b -> for a<b both orders contribute 2F(a,b) x_a.x_b ; for a=b, F x_a.x_a contains the pattern twice: same factor 2
k0=next(k for k in sorted(mx) if Fx[k]); s=mx[k0]*pow(red(Fx[k0]),P-2,P)%P
okx=all(mx.get(k,0)==s*red(Fx[k])%P for k in Fx if 2*k<=D)
j0=next(k for k in sorted(FS) if FS[k]); c0=mS[j0]*pow(red(FS[j0])*s%P,P-2,P)%P
okS=all(mS.get(k,0)==c0*s*red(FS[k])%P for k in FS)
frac=next((f"{n}/{d}" for d in range(1,200) for n in range(-200,200) if n and (c0*777*d-n)%P==0),None); frac2=next((f"{n}/{d}" for d in range(1,60) for n in range(-60,60) if n and (c0*d-n*777)%P==0),None)
print(f"N={N2/2:g} h={h} D={D}: module F_xx = closed form (mod p): {okx} ({len([1 for k in Fx if Fx[k] and 2*k<=D])} nonzero) | F_SS agrees: {okS} ({len([1 for k in FS if FS[k]])} nonzero) | SS/xx constant: {frac} /c or {frac2} *c")
